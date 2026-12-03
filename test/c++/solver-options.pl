use strict;
use warnings;
use Cwd qw(getcwd);
use File::Copy qw(copy);
use File::Path qw(make_path);

my ($test, $root, $solver, $reference) = @ARGV;
my $work = getcwd();
my $base_param = read_text('param');
my $number = qr/[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?/;

sub read_text {
    my ($path) = @_;
    open my $in, '<', $path or die "$path: $!\n";
    local $/;
    return <$in>;
}

sub run_case {
    my ($name, $param) = @_;
    my $directory = "$work/$name";
    make_path($directory);
    copy("$work/data", "$directory/data") or die "Copy data: $!\n";
    chdir $directory or die "$directory: $!\n";
    open my $out, '>', 'param' or die "param: $!\n";
    print {$out} $param;
    close $out or die "param: $!\n";
    my $cleaner = "$root/test/clean-physical-output.pl";
    (system { $cleaner } $cleaner) == 0 or die "Cleanup failed in $directory\n";
    my $pid = fork // die "fork: $!\n";
    if ($pid == 0) {
        open STDOUT, '>', 'log' or die "log: $!\n";
        open STDERR, '>&', \*STDOUT or die "stderr: $!\n";
        exec { $solver } $solver or die "$solver: $!\n";
    }
    waitpid($pid, 0) == $pid && $? == 0 && -f 'DONE'
        or die "Solver failed in $directory\n" . read_text('log');
}

sub compare_outputs {
    system("$root/test/compare.pl", '--strict', @_) == 0 or die "Comparison failed in " . getcwd() . "\n";
}

sub read_shells {
    my ($path) = @_;
    my (@shells, $sector);
    for (split /\n/, read_text($path)) {
        if (/^===== Iteration number: (\d+)$/) {
            push @shells, {index => $1, sectors => {}};
        } elsif (/^Subspace: (.+)$/) {
            $sector = $1;
            die "$path: duplicate sector $sector\n" if exists $shells[-1]{sectors}{$sector};
            $shells[-1]{sectors}{$sector} = [];
        } elsif (s/^Energies \(rel\): // || /^\s*$number/) {
            my @energies = split;
            die "$path: invalid energy row\n" unless @energies && !grep { !/\A$number\z/ } @energies;
            $shells[-1]{sectors}{$sector} = \@energies;
        }
    }
    # calc0 dumps the seed with index zero, followed by solver steps 0 through 2.
    die "$path: missing shell output\n" unless join(',', map { $_->{index} } @shells) eq '0,0,1,2';
    return map { $_->{sectors} } @shells;
}

sub check_energy_scale {
    my ($name) = @_;
    my @scaled = read_shells("$work/scaled/$name");
    my @unscaled = read_shells("$work/unscaled/$name");
    for my $shell (0 .. $#scaled) {
        # Z discretization, Lambda=2, z=1, unit bandwidth. The seed has shell 0.
        my $scale = 0.5 / log(2) * 2 ** (-(($shell - 1) / 2));
        my ($from, $to) = ($scaled[$shell], $unscaled[$shell]);
        die "$name: sector count changed at shell $shell\n" unless keys(%$from) && keys(%$from) == keys(%$to);
        for my $sector (sort keys %$from) {
            my $energies = $from->{$sector};
            my $physical = $to->{$sector};
            die "$name: missing energies at shell $shell sector $sector\n"
                unless @$energies && $physical && @$physical == @$energies;
            for my $i (0 .. $#$energies) {
                my $expected = $scale * $energies->[$i];
                my $actual = $physical->[$i];
                # Both dumps round to six significant digits.
                die "$name: shell $shell sector $sector state $i expected $expected, found $actual\n"
                    if abs($actual - $expected) > 5e-6 * (abs($actual) + abs($expected));
            }
        }
    }
}

sub check_truncation {
    my ($parity, $limit) = @_;
    my @shells = read_shells('energies.nrg');
    shift @shells;
    my @reports = read_text('log') =~ /^Cmax=($number) nrkept=(\d+) nrkeptmult=\d+ nrall=(\d+)\b/mg;
    die "Expected one truncation report per shell\n" unless @reports == 3 * @shells;
    for my $step (0 .. $#shells) {
        my ($cutoff, $kept, $total) = splice @reports, 0, 3;
        my @energies = sort { $a <=> $b } map { @$_ } values %{$shells[$step]};
        die "Step $step: expected more than $limit states and a complete energy dump\n"
            unless $total > $limit && @energies == $total;
        my $all = $step % 2 == $parity;
        my $wanted = $all ? $total : $limit;
        my $expected_cutoff = $energies[$wanted - 1] - $energies[0];
        die "Step $step: expected $wanted of $total states at cutoff $expected_cutoff, found $kept at $cutoff\n"
            unless $kept == $wanted && abs($cutoff - $expected_cutoff) < 1e-5;
    }
}

sub h5dump {
    open my $dump, '-|', 'h5dump', @_, 'raw.h5' or die "h5dump: $!\n";
    local $/;
    my $output = <$dump>;
    close $dump or die "h5dump failed in " . getcwd() . "\n";
    return $output;
}

sub check_occupation_matrix {
    my $path = '/1/s/n_d/-2_2/-2_2/matrix';
    my $dump = h5dump('-y', '-w', '0', '-m', '%.17g', '-d', $path);
    my ($values) = $dump =~ /DATASPACE\s+SIMPLE\s+\{\s*\(\s*3,\s*3\s*\)[^\n]*\n\s*DATA\s*\{([^}]+)\}/;
    die "$path: expected a 3x3 matrix\n" unless defined $values;
    my @matrix = $values =~ /($number)/g;
    die "$path: expected 9 matrix elements\n" unless @matrix == 9;
    # Diagonalize the one-electron, three-site Hamiltonian with onsite
    # energies (-0.4, 0, 0) and hoppings sqrt(0.2/pi), 0.54528747084262258.
    # The squared impurity amplitudes give the diagonal of the occupation projector.
    my @diagonal = (0.3391234271054375, 0.6268693516577599, 0.03400722123680323);
    for my $i (0 .. 2) {
        for my $j (0 .. 2) {
            # Use the signs from the first row to allow independent eigenvector phases.
            my $expected = $i == $j ? $diagonal[$i]
                : sqrt($diagonal[$i] * $diagonal[$j]) * ($matrix[$i] * $matrix[$j] < 0 ? -1 : 1);
            die "$path: wrong element ($i, $j)\n" unless abs($matrix[3 * $i + $j] - $expected) < 2e-12;
        }
    }
}

if ($test eq 'dumpenergiesunscaled') {
    for my $variant (['scaled', 'false'], ['unscaled', 'true']) {
        run_case($variant->[0], "$base_param\ndumpenergies=true\ndumpstates=true\ndumpenergiesunscaled=$variant->[1]\n");
        compare_outputs('--exclude', 'energies.nrg', '--exclude', 'states.nrg', $reference);
    }
    check_energy_scale($_) for qw(energies.nrg states.nrg);
} elsif ($test =~ /^keepall_(even|odd)$/) {
    my $parity = $1;
    my $limit = 4;
    $base_param =~ s/^keep=100$/keep=$limit/m or die "Expected keep=100 in the base parameters\n";
    $base_param .= "\nlastall=false\nsafeguard=0\ndumpenergies=true\n";
    my $steps = $parity eq 'even' ? '0,2' : '1';
    run_case('explicit', "$base_param\nkeepall=$steps\n");
    make_path("$work/ref");
    copy($_, "$work/ref/$_") or die "Copy $_: $!\n" for qw(custom td);
    run_case($parity, "$base_param\nkeepall=$parity\n");
    compare_outputs('--exclude', 'energies.nrg', "$work/ref");
    check_truncation($parity eq 'odd' ? 1 : 0, $limit);
} elsif ($test eq 'h5ops') {
    $base_param .= "\nh5raw=true\nh5last=true\nh5all=false\n";
    run_case('with-ops', "$base_param\nh5ops=true\n");
    compare_outputs($reference);
    check_occupation_matrix();
    run_case('without-ops', "$base_param\nh5ops=false\n");
    compare_outputs($reference);
    my $objects = h5dump('-n');
    die "Control is missing final-shell eigenvalues\n" unless $objects =~ m{^\s*dataset\s+/1/eigen/-2_2/value_orig\s*$}m;
    die "Control contains final-shell occupation matrices\n" if $objects =~ m{^\s*group\s+/1/s/n_d(?:/|\s*$)}m;
} else {
    die "Unknown solver option test $test\n";
}
