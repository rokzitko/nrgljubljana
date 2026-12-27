#!/usr/bin/env perl
# customfloquet: averages over one period in the ensemble that counts each Floquet state once, with the Boltzmann weight of
# its period-averaged energy. The impurity is decoupled from the bath, so that its exact averages are known in every shell.
#
# 1. A driven interacting level. The occupation is conserved, the drive cancels in the period average of the energy, and the
#    averages are those of the static level for every amplitude of the drive.
# 2. Two noninteracting levels with hopping, one of them driven. Quasienergies and mode numbers are sums over the occupied
#    one-particle Floquet states k, so that <n_d> = 2 sum_k n_k f(Ebar_k). The one-particle states are calculated here.
# 3. A noninteracting level at zero energy, without drive, on a longer chain. The mode operator is shifted by 0.48, so that the
#    replicas with <m>=-0.52 and 0.48 have almost the same truncation cost. The lower one is discarded at a shell where Omega
#    is about 1700 times larger than the temperature. The averages are those of four degenerate states also in custom.
use strict;
use warnings;
use File::Spec;
use File::Temp qw(tempdir);
use Test::More;

my ($initializer, $nrg) = map { File::Spec->rel2abs($_) } @ARGV[0, 1];
my $workdir = tempdir(CLEANUP => 1);
chdir $workdir or die "$workdir: $!";

my ($Omega, $g, $cutoff) = (0.5, 0.04, 4);

sub write_file {
    my ($name, $text) = @_;
    open my $out, '>', $name or die "$name: $!";
    print {$out} $text;
    close $out or die "$name: $!";
}

# Rows of a file with expectation values: {name => value}
sub table {
    my ($name) = @_;
    open my $in, '<', $name or die "$name: $!";
    my @lines = <$in>;
    my @names = split ' ', $lines[1] =~ s/^#//r;
    return map { my %row; @row{@names} = split; \%row } @lines[2 .. $#lines];
}

sub solve {
    my ($title, $orbitals, $hamiltonian, $extra, $settings, $mode) = @_;
    $mode //= 'floquetnumber[ncut]';
    $settings //= "Lambda=2\nNmax=1\nbetabar=8\nkeep=100000";
    my $directory = $title =~ s/\W+/_/gr;
    mkdir $directory or die "$directory: $!";
    chdir $directory or die "$directory: $!";
    write_file('param', <<"PARAM");
[extra]
Omega=$Omega
$extra
[param]
symtype=SPU1
bcsgap=0
model=model.m
floquet=true
options=Ncut=$cutoff
discretization=Z
$settings
ops=m n_d n_d^2
data_has_rescaled_energies=false
prec_custom=14
width_custom=22
PARAM
    write_file('model.m', "def1ch[$orbitals];\nMAKEFLOQUET = 1;\nH = H0 + Omega floquetnumber[ncut] + $hamiltonian;\n");
    write_file('modeloperators.m', "mtSingletOp[\"m\", $mode];\n");
    for my $program ($initializer, $nrg) {
        is(system("'$program' > log 2>&1"), 0, "$title: $program") or do { diag(`tail -n 3 log`); BAIL_OUT('run failed'); };
    }
    my @period = table('customfloquet');
    my @all = table('custom');
    is(scalar @period, scalar @all, "$title: one row for each shell");
    chdir $workdir or die "$workdir: $!";
    return (\@period, \@all);
}

my $drive = "$g floquetlift[number[d[]], 1, ncut] + $g floquetlift[number[d[]], -1, ncut]";

{
    my ($level, $U) = (-0.3, 0.4);
    my ($period, $all) = solve('driven interacting level', 1, "eps number[d[]] + U0 hubbard[d[]] + $drive", "eps=$level\nU0=$U");
    for my $n (0 .. $#$period) {
        my $T = $period->[$n]{T};
        my ($one, $two) = (2 * exp(-$level / $T), exp(-(2 * $level + $U) / $T));
        my $Z = 1 + $one + $two;
        my %exact = ('n_d' => ($one + 2 * $two) / $Z, 'n_d^2' => ($one + 4 * $two) / $Z, m => 0);
        for my $name (sort keys %exact) {
            ok(abs($period->[$n]{$name} - $exact{$name}) < 1e-6, "$name of the static level, T=$T")
                or diag("$period->[$n]{$name} instead of $exact{$name}");
        }
        # The weights of custom prefer the lowest replicas of the mode window.
        ok($all->[$n]{m} < -1, "custom contains all replicas, T=$T");
    }
}

# Eigenvalues and eigenvectors (columns) of a real symmetric matrix, Jacobi rotations
sub eigen {
    my ($matrix) = @_;
    my @a = map { [@$_] } @$matrix;
    my $n = @a;
    my @v = map { my $i = $_; [map { $_ == $i ? 1 : 0 } 0 .. $n - 1] } 0 .. $n - 1;
    for my $sweep (1 .. 60) {
        my $off = 0;
        for my $p (0 .. $n - 2) {
            for my $q ($p + 1 .. $n - 1) {
                next if abs($a[$p][$q]) < 1e-17;
                $off = 1;
                my $theta = ($a[$q][$q] - $a[$p][$p]) / (2 * $a[$p][$q]);
                my $t = ($theta >= 0 ? 1 : -1) / (abs($theta) + sqrt($theta**2 + 1));
                my $c = 1 / sqrt($t**2 + 1);
                my $s = $t * $c;
                for my $k (0 .. $n - 1) { ($a[$k][$p], $a[$k][$q]) = ($c * $a[$k][$p] - $s * $a[$k][$q], $s * $a[$k][$p] + $c * $a[$k][$q]); }
                for my $k (0 .. $n - 1) { ($a[$p][$k], $a[$q][$k]) = ($c * $a[$p][$k] - $s * $a[$q][$k], $s * $a[$p][$k] + $c * $a[$q][$k]); }
                for my $k (0 .. $n - 1) { ($v[$k][$p], $v[$k][$q]) = ($c * $v[$k][$p] - $s * $v[$k][$q], $s * $v[$k][$p] + $c * $v[$k][$q]); }
            }
        }
        last if !$off;
    }
    return ([map { $a[$_][$_] } 0 .. $n - 1], \@v);
}

{
    my ($level, $other, $hopping) = (-0.05, 0.08, 0.1);
    my ($period) = solve('two noninteracting levels', 2, "epsd number[d[]] + epsa number[a[]] + t hop[d[], a[]] + $drive",
                         "epsd=$level\nepsa=$other\nt=$hopping");
    # One-particle Sambe matrix, states 2(m+M) (level d) and 2(m+M)+1 (level a), with a wider window of modes
    my $M = 8;
    my $size = 2 * (2 * $M + 1);
    my @h = map { [(0) x $size] } 1 .. $size;
    for my $m (0 .. 2 * $M) {
        my $i = 2 * $m;
        $h[$i][$i] = $level + ($m - $M) * $Omega;
        $h[$i + 1][$i + 1] = $other + ($m - $M) * $Omega;
        $h[$i][$i + 1] = $h[$i + 1][$i] = $hopping;
        $h[$i][$i + 2] = $h[$i + 2][$i] = $g if $m < 2 * $M;
    }
    my ($e, $v) = eigen(\@h);
    my @states;
    for my $k (0 .. $size - 1) {
        my ($mu, $n) = (0, 0);
        for my $m (0 .. 2 * $M) {
            my ($d, $a) = ($v->[2 * $m][$k]**2, $v->[2 * $m + 1][$k]**2);
            $mu += ($m - $M) * ($d + $a);
            $n += $d;
        }
        push @states, [$e->[$k] - $mu * $Omega, $n] if abs($mu) < 0.5; # one replica of each state
    }
    is(scalar @states, 2, 'two one-particle states in one period');
    ok(abs($states[0][1] + $states[1][1] - 1) < 1e-12, 'completeness');
    for my $row (@$period) {
        my $exact = 0;
        $exact += 2 * $_->[1] / (exp($_->[0] / $row->{T}) + 1) for @states;
        ok(abs($row->{n_d} - $exact) < 1e-6, "n_d of the noninteracting levels, T=$row->{T}") or diag("$row->{n_d} instead of $exact");
    }
}

{
    my ($period, $all) = solve('discarded replicas', 1, '0', 'eps=0', "Lambda=4\nNmax=10\nbetabar=8\nkeepenergy=8\nkeep=1000",
                               'floquetnumber[ncut] + 0.48');
    ok($Omega / $all->[9]{T} > 1000, 'the ratio of Omega to the temperature');
    ok(abs($all->[8]{m} + 0.52) < 1e-9 && abs($all->[9]{m} - 0.48) < 1e-9, 'the replica with the mean mode number -0.52 is discarded');
    for my $n (0 .. $#$all) {
        for my $row ($all->[$n], $period->[$n]) {
            ok(abs($row->{n_d} - 1) < 1e-9 && abs($row->{'n_d^2'} - 1.5) < 1e-9, "four degenerate states, N=$n")
                or diag("n_d=$row->{n_d}, n_d^2=$row->{'n_d^2'}");
        }
    }
    like(`cat discarded_replicas/log`,
         qr/Warning: the states with the lowest quasienergies were discarded at N=\d+(,\d+)*\./, 'warning about discarded replicas');
}
chdir File::Spec->rootdir();
done_testing();
