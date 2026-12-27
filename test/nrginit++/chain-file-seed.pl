#!/usr/bin/env perl
# A seed from chain_file (V 0, E 0 and D 0 of the chain, tri=none) against the seed with the same coefficients from
# manual tables (band=manual, tri=manual or manual_nambu_new): the seeds agree up to the tables, and nrg gives the same
# thermodynamics with the chain read from chain_file as with the tables. Then the settings and chains the seed from
# chain_file refuses.
use strict;
use warnings;
use File::Spec;
use File::Temp qw(tempdir);
use Test::More;

my ($initializer, $solver) = map { File::Spec->rel2abs($_) } @ARGV;
my $workdir = tempdir(CLEANUP => 1);

my ($lambda, $nmax) = (2.0, 8);

sub write_file {
    my ($name, $text) = @_;
    open my $out, '>', $name or die "$name: $!";
    print {$out} $text;
    close $out or die "$name: $!";
}

sub read_file {
    my ($name) = @_;
    open my $in, '<', $name or die "$name: $!";
    local $/;
    return <$in>;
}

# Coefficients of one block (channel and spin): coupling, onsite energies 0..Nmax and hoppings 0..Nmax-1.
sub block {
    my ($v, $e, $t) = @_;
    return {
        V => $v,
        E => [map { $e * cos(0.7 * $_ + 0.3) * $lambda**(-$_ / 2) } 0 .. $nmax],
        T => [map { $t * (1 + 0.1 * sin($_)) * $lambda**(-$_ / 2) } 0 .. $nmax - 1],
    };
}

# chain.dat with one row and column per mode, the modes in the given order, every block diagonal.
sub chain_file {
    my ($modes, %override) = @_;
    my $count = @$modes;
    my $band = $override{bandrescale} // 1;
    my $header = $override{header} // "channels=$count Nmax=$nmax z=1 Lambda=$lambda bandrescale=$band complex=0 gauge=polar";
    my $text = "# mixchain Wilson chain\n# $header\n# block n i j value\n";
    my $row = sub {
        my ($kind, $site, $value_of) = @_;
        for my $i (1 .. $count) {
            for my $j (1 .. $count) {
                my $value = $i == $j ? $value_of->($modes->[$i - 1]) : ($override{offdiagonal}{"$kind $site $i $j"} // 0);
                $text .= sprintf "%s %d %d %d %.17g\n", $kind, $site, $i, $j, $value;
            }
        }
    };
    $row->('V', 0, sub { $_[0]{V} }) unless $override{without_coupling};
    $row->('E', $_, sub { $_[0]{E}[$_] }) for 0 .. $nmax;
    $row->('T', $_, sub { $_[0]{T}[$_] }) for 0 .. $nmax - 1;
    return $text;
}

# chain.dat in version 2 for one spinful channel with pairing: E, T and V the same for both spins, the onsite pairing
# D(up, down) = delta and the anomalous hopping A(up, down) = kappa, both antisymmetric in the spins.
sub paired_chain_file {
    my ($b, $pairing, $band) = @_;
    my $text = "# mixchain Wilson chain\n# version=2 channels=2 Nmax=$nmax z=1 Lambda=$lambda bandrescale=$band complex=0\n";
    my $rows = sub {
        my ($kind, $site, $diagonal, $antisymmetric) = @_;
        $text .= sprintf "%s %d 1 1 %.17g\n%s %d 1 2 %.17g\n%s %d 2 1 %.17g\n%s %d 2 2 %.17g\n",
            $kind, $site, $diagonal, $kind, $site, $antisymmetric, $kind, $site, -$antisymmetric, $kind, $site, $diagonal;
    };
    $rows->('V', 0, $b->{V}, 0);
    for my $n (0 .. $nmax) {
        $rows->('E', $n, $b->{E}[$n], 0);
        $rows->('D', $n, 0, $pairing->{delta}[$n]);
    }
    for my $n (0 .. $nmax - 1) {
        $rows->('T', $n, $b->{T}[$n], 0);
        $rows->('A', $n, 0, $pairing->{kappa}[$n]);
    }
    return $text;
}

# Manual tables of the same coefficients, one set per coefficient channel (spin-up channels before spin-down). Like
# chain.dat they are in the units of the calculation and include bandrescale.
sub manual_tables {
    my ($blocks) = @_;
    for my $index (0 .. $#$blocks) {
        my $suffix = @$blocks == 1 ? '.dat' : ($index + 1) . '.dat';
        my $b = $blocks->[$index];
        write_file("theta$suffix", sprintf("%.17g\n", $b->{V}**2));
        write_file("zeta$suffix", join('', map { sprintf "%.17g\n", $_ } @{$b->{E}}));
        write_file("xi$suffix", join('', map { sprintf "%.17g\n", $_ } @{$b->{T}}, 0));
    }
}

# The hopping and onsite tables of a one-channel seed: the coupling for the flat band of width two with Gamma.
sub flat_band_block {
    my ($data, $gamma) = @_;
    my (undef, $tables) = split /^z\n/m, $data, 2;
    my @lines = split /\n/, $tables;
    my @xi = @lines[1 .. $lines[0] + 1];
    my @rest = @lines[$lines[0] + 2 .. $#lines];
    my @zeta = @rest[1 .. $rest[0] + 1];
    return {V => sqrt(2 * $gamma), E => [@zeta[0 .. $nmax]], T => [@xi[0 .. $nmax - 1]]};
}

# The settings of a case, then the common ones it does not set. The model parameters are in [extra].
sub common_param {
    my ($settings) = @_;
    my %given = map { (split /=/, $_, 2)[0] => 1 } split /\n/, $settings;
    my @defaults = ("discretization=Z", "Lambda=$lambda", "z=1", "Nmax=$nmax", "keep=200", "keepenergy=8", "T=1e-3");
    my @extra = grep { /^(?:U|delta|Gamma)=/ } split /\n/, $settings;
    my @param = grep { !/^(?:U|delta|Gamma)=/ } split /\n/, $settings;
    return join "\n", '[extra]', @extra, '', '[param]', @param, (grep { !$given{(split /=/, $_, 2)[0]} } @defaults), '';
}

sub run_in {
    my ($directory, $program) = @_;
    return system("cd '$directory' && '$program' > " . File::Spec->catfile($directory, 'log') . " 2>&1");
}

sub numbers_agree {
    my ($actual, $expected, $tolerance) = @_;
    my @a = split /\s+/, $actual;
    my @e = split /\s+/, $expected;
    return 0 if @a != @e;
    for my $i (0 .. $#a) {
        next if $a[$i] eq $e[$i];
        return 0 if $a[$i] !~ /^[-+.\d]/ || $e[$i] !~ /^[-+.\d]/;
        return 0 if abs($a[$i] - $e[$i]) > $tolerance * (1 + abs($e[$i]));
    }
    return 1;
}

sub without_comments {
    my ($text) = @_;
    return join "\n", grep { !/^#/ } split /\n/, $text;
}

# The seed from chain_file against a reference with the same coefficients: manual tables, or (reference => 'flat') the
# flat band with Gamma, whose tables are then written to chain.dat. Both seeds and the thermodynamics are compared.
sub pair {
    my ($name, %case) = @_;
    my $band = $case{bandrescale} // 1;
    my $directory = File::Spec->catdir($workdir, $name =~ s/\W+/_/gr);
    my ($chain, $reference) = map { File::Spec->catdir($directory, $_) } qw(chain reference);
    mkdir $directory or die "$directory: $!";
    for my $side ($chain, $reference) {
        mkdir $side or die "$side: $!";
        chdir $side or die "$side: $!";
        write_file('model.m', $case{model}) if defined $case{model};
    }
    my $settings = $case{settings} . ($band == 1 ? '' : "\nbandrescale=$band");
    chdir $reference or die "$reference: $!";
    my $modes = $case{modes};
    if (($case{reference} // 'manual') eq 'flat') {
        write_file('param', common_param("$settings\nGamma=$case{gamma}\ntri=old"));
        is(run_in($reference, $initializer), 0, "$name: reference seed") or diag(read_file("$reference/log"));
        $modes = [flat_band_block(read_file("$reference/data"), $case{gamma})];
    } elsif (my $pairing = $case{pairing}) {
        manual_tables($modes);
        write_file('scdelta.dat', join('', map { sprintf "%.17g\n", $_ } @{$pairing->{delta}}));
        write_file('sckappa.dat', join('', map { sprintf "%.17g\n", $_ } @{$pairing->{kappa}}, 0));
        write_file('param', common_param("$settings\nband=manual\ntri=manual_nambu_new\nGamma=-1"));
        is(run_in($reference, $initializer), 0, "$name: reference seed") or diag(read_file("$reference/log"));
    } else {
        manual_tables($modes);
        write_file('param', common_param("$settings\nband=manual\ntri=manual\nGamma=-1"));
        is(run_in($reference, $initializer), 0, "$name: reference seed") or diag(read_file("$reference/log"));
    }
    chdir $chain or die "$chain: $!";
    write_file('chain.dat', $case{pairing} ? paired_chain_file($modes->[0], $case{pairing}, $band)
                                           : chain_file($modes, bandrescale => $band));
    write_file('param', common_param("$settings\ntri=none\nchain_file=chain.dat"));
    is(run_in($chain, $initializer), 0, "$name: seed from chain_file") or diag(read_file("$chain/log"));

    my ($from_tables) = split /^z\n/m, read_file("$reference/data"), 2;
    ok(numbers_agree(read_file("$chain/data"), $from_tables, 1e-13), "$name: the seeds agree up to the tables");
    is(run_in($chain, $solver), 0, "$name: nrg with chain_file") or diag(read_file("$chain/log"));
    is(run_in($reference, $solver), 0, "$name: nrg with the tables") or diag(read_file("$reference/log"));
    ok(numbers_agree(without_comments(read_file("$chain/td")), without_comments(read_file("$reference/td")), 1e-9),
       "$name: the thermodynamics agree");
}

my $up = block(0.31, 0.07, 0.48);
my $down = block(0.27, -0.05, 0.52);
my $second = block(0.22, 0.04, 0.45);

my $siam = "model=SIAM\nU=0.5\ndelta=0.1";
my $two_channel = "def2ch[1];\nH = H0 + U hubbard[d[]] + delta number[d[]] + Hc;\n";
pair('QS', settings => "symtype=QS\n$siam", modes => [$up]);
pair('QS with bandrescale', settings => "symtype=QS\n$siam", modes => [$up], bandrescale => 2);
pair('QSZ polarized', settings => "symtype=QSZ\npolarized=true\n$siam", modes => [$up, $down]);
# Isospin symmetry requires the flat band.
pair('ISO', settings => "symtype=ISO\nmodel=SIAM\nU=0.5\ndelta=0", reference => 'flat', gamma => 0.05);
my $pairing = {delta => [map { 0.03 * (1 + 0.2 * cos($_)) * $lambda**(-$_ / 2) } 0 .. $nmax],
               kappa => [map { 0.01 * sin($_ + 1) * $lambda**(-$_ / 2) } 0 .. $nmax - 1]};
pair('SPSU2', settings => "symtype=SPSU2\n$siam", modes => [$up], pairing => $pairing);
pair('SPSU2 with bandrescale', settings => "symtype=SPSU2\n$siam", modes => [$up], pairing => $pairing, bandrescale => 2);
pair('CLEAN', settings => "symtype=QS\nmodel=CLEAN", modes => [$up]);
pair('two dots on one channel', settings => "symtype=QS\nmodel=model.m\nU=0.5\ndelta=0.1",
     model => "def1ch[2];\nH = H0 + U hubbard[d[]] + delta number[d[]] + U/2 hubbard[a[]] + 3/10 hop[d[], a[]] + Hc;\n",
     modes => [$up]);
pair('two-channel QS', settings => "symtype=QS\nmodel=model.m\nU=0.5\ndelta=0.1", model => $two_channel, modes => [$up, $second]);

# Refusals. Each starts from the accepted QS input and changes one thing.
my $per_channel_one = "def1ch[1];\nH = H0 + U hubbard[d[]] + delta number[d[]] + gammaPolCh[1] hop[f[0], d[]];\n";
my $per_channel_two = "def2ch[1];\nH = H0 + U hubbard[d[]] + delta number[d[]] + gammaPolCh[1] hop[f[0], d[]] + gammaPolCh[2] hop[f[1], d[]];\n";
my $refusals = File::Spec->catdir($workdir, 'refusals');
mkdir $refusals or die "$refusals: $!";
my $qs = "symtype=QS\nmodel=SIAM\nU=0.5\ndelta=0.1\ntri=none\nchain_file=chain.dat";
my $qsz = "symtype=QSZ\nmodel=SIAM\nU=0.5\ndelta=0.1\ntri=none\nchain_file=chain.dat";
my @refused = (
    ['tri other than none', "symtype=QS\nmodel=SIAM\ntri=old\nchain_file=chain.dat", chain_file([$up]), qr/chain_file requires tri=none/],
    ['a band setting', "$qs\nband=flat", chain_file([$up]), qr/chain_file requires no band setting/],
    ['a Gamma setting', "$qs\nGamma=0.1", chain_file([$up]), qr/chain_file requires no Gamma in \[extra\]/],
    ['Ninit other than zero', "$qs\nNinit=1", chain_file([$up]), qr/chain_file requires Ninit=0/],
    ['a bcsgap setting', "symtype=SPSU2\nmodel=SIAM\ntri=none\nchain_file=chain.dat\nbcsgap=0.1",
     paired_chain_file($up, $pairing, 1), qr/chain_file requires no bcsgap/],
    ['a z that does not match', "$qs\nz=0.5", chain_file([$up]), qr/z, Lambda and bandrescale must match param/],
    ['a chain without V 0', $qs, chain_file([$up], without_coupling => 1), qr/requires the coupling block V 0/],
    ['a spin-flip V 0 in QSZ', "$qsz\npolarized=true", chain_file([$up, $down], offdiagonal => {'V 0 1 2' => 1e-9}),
     qr/V 0 entry \(1,2\) violates symtype=QSZ/],
    ['gammaPolCh with an off-diagonal E 0', "symtype=QS\nmodel=model.m\nU=0.5\ndelta=0.1\ntri=none\nchain_file=chain.dat",
     chain_file([$up, $second], offdiagonal => {'E 0 1 2' => 1e-9, 'E 0 2 1' => 1e-9}), qr/gammaPolCh needs diagonal V 0 and E 0/,
     $per_channel_two],
    ['V 0 between channels with one impurity orbital', "symtype=QS\nmodel=model.m\nU=0.5\ndelta=0.1\ntri=none\nchain_file=chain.dat",
     chain_file([$up, $second], offdiagonal => {'V 0 1 2' => 1e-9, 'V 0 2 1' => 1e-9}),
     qr/V 0 entry \(\d,\d\) couples channels \d and \d, but one impurity orbital serves every channel/],
    ['gammaPolCh with spins that differ without polarized=true', "symtype=QSZ\nmodel=model.m\nU=0.5\ndelta=0.1\ntri=none\nchain_file=chain.dat",
     chain_file([$up, $down]), qr/gammaPolCh needs diagonal V 0 and E 0 with equal spins/, $per_channel_one],
);
for my $case (@refused) {
    my ($name, $settings, $chain, $message, $model) = @$case;
    my $directory = File::Spec->catdir($refusals, $name =~ s/\W+/_/gr);
    mkdir $directory or die "$directory: $!";
    chdir $directory or die "$directory: $!";
    write_file('chain.dat', $chain);
    write_file('param', common_param($settings));
    write_file('model.m', $model // $two_channel);
    isnt(run_in($directory, $initializer), 0, "refuses $name");
    like(read_file("$directory/log"), $message, "names the reason for $name");
    ok(!-e "$directory/data", "writes no data for $name");
}

# Accepted with the full blocks: the model's Hc and H0 carry them.
my $accepted = File::Spec->catdir($workdir, 'accepted');
mkdir $accepted or die "$accepted: $!";
my %seed;
for my $case (
    ['off-diagonal E 0 between channels', "symtype=QS\nmodel=model.m\nU=0.5\ndelta=0.1\ntri=none\nchain_file=chain.dat",
     chain_file([$up, $second], offdiagonal => {'E 0 1 2' => 1e-9, 'E 0 2 1' => 1e-9})],
    ['spins that differ', $qsz, chain_file([$up, $down])],
    ['spins that differ, polarized', "$qsz\npolarized=true", chain_file([$up, $down])],
) {
    my ($name, $settings, $chain) = @$case;
    my $directory = File::Spec->catdir($accepted, $name =~ s/\W+/_/gr);
    mkdir $directory or die "$directory: $!";
    chdir $directory or die "$directory: $!";
    write_file('chain.dat', $chain);
    write_file('param', common_param($settings));
    write_file('model.m', $two_channel);
    is(run_in($directory, $initializer), 0, "accepts $name") or diag(read_file("$directory/log"));
    $seed{$name} = -e "$directory/data" ? read_file("$directory/data") : '';
}
ok(length $seed{'spins that differ'} && $seed{'spins that differ'} eq $seed{'spins that differ, polarized'},
   'the matrix seed does not depend on polarized');

chdir File::Spec->rootdir;
done_testing();
