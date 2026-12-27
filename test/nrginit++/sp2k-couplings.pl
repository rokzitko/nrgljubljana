#!/usr/bin/env perl
# The coupling constants have the same meaning in the symplectic seeds of instantiate and in the models of nrginit++:
# both multiply the exchange by A_Lambda and the hopping by sqrt(A_Lambda) for discretization=Y.
#
# 1. Compare the ground-state energy of the seed and the Wilson chain of equivalent models with one channel.
# 2. Each coupling of the symplectic initializers: the seed for discretization=Y is the seed for discretization=Z with
#    the exchange multiplied by A_Lambda and the hopping by sqrt(A_Lambda). Energies of the isolated impurity stay as they are.
use strict;
use warnings;
use File::Spec;
use File::Temp qw(tempdir);
use Test::More;

my ($initializer, $instantiate) = map { File::Spec->rel2abs($_) } @ARGV[0, 1];
my $workdir = tempdir(CLEANUP => 1);
my $pi = 4 * atan2(1, 1);
my $lambda = 3;
my %correction = (Y => (0.5 + 1 / ($lambda - 1)) * log($lambda), Z => 1);

sub seed {
    my ($name, $param, @command) = @_;
    my $directory = File::Spec->catdir($workdir, $name =~ s/\W+/_/gr);
    mkdir $directory or die "$directory: $!";
    chdir $directory or die "$directory: $!";
    open my $out, '>', 'param' or die "param: $!";
    print {$out} "[param]\nLambda=$lambda\nNmax=4\nmMAX=80\nbandrescale=0.7\n$param";
    close $out or die "param: $!";
    is(system("'" . join("' '", @command) . "' > log 2>&1"), 0, $name) or return ();
    open my $in, '<', 'data' or die "data: $!";
    my $data = do { local $/; <$in> };
    my ($ground, $xi) = $data =~ /^e\n(\S+)\nz\n4\n((?:\S+\n){5})/m or die "$name: unexpected data layout";
    return ($ground, split ' ', $xi);
}

for my $scheme ('Y', 'Z') {
    my ($exchange, $gamma) = (0.2, 0.03);
    for my $case (
        ['spin-1/2 Kondo model', -0.75 * $exchange * $correction{$scheme},
         "model=KONDO\n[extra]\nspin=1/2\nB=0\nJkondo=$exchange\n",
         ['--sp2k-kondo'], "[extra]\nchannels=1\nspin=1/2\njz=$exchange\n"],
        ['resonant level', -2 * sqrt(2 * 0.7 * $gamma * $correction{$scheme} / $pi),
         "model=SIAM\n[extra]\nU=0\ndelta=0\nGamma=$gamma\n",
         ['--sp2k-anderson-hund'], "[extra]\nchannels=1\nJH=0\nV=" . sqrt(2 * 0.7 * $gamma / $pi) . "\n"],
    ) {
        my ($name, $exact, $native, $options, $symplectic) = @$case;
        my @a = seed("$name, nrginit++, $scheme", "discretization=$scheme\nsymtype=QS\n$native", $initializer);
        my @b = seed("$name, instantiate, $scheme", "discretization=$scheme\nsymtype=SP2KSU2\n$symplectic", $instantiate, @$options);
        ok(@a && abs($a[0] - $exact) < 1e-13, "$name: ground-state energy of nrginit++, $scheme") or diag("$a[0] $exact");
        ok(@b && abs($b[0] - $exact) < 1e-13, "$name: ground-state energy of instantiate, $scheme") or diag("$b[0] $exact");
        ok(@a == @b && !(grep { abs($a[$_] - $b[$_]) > 1e-13 } 1 .. $#a), "$name: hoppings, $scheme") or diag("@a | @b");
    }
}

# The factor for the density of states omega^r of band=powerlaw. The interval [Lambda^(-x-1), Lambda^-x] has the weight
# W Lambda^(-(1+r)x) and is represented by one level at E = E0 Lambda^-x. The average over x (the twist z) has the
# density of states W Lambda^(-(1+r)x) / |dE/dx| = omega^r W / (E0^(1+r) ln Lambda).
sub powerlaw_correction {
    my ($r) = @_;
    my $weight = (1 - $lambda**-(1 + $r)) / (1 + $r);
    my $energy = (1 - $lambda**-(2 + $r)) / (2 + $r) / $weight;
    return log($lambda) * $energy**(1 + $r) / $weight;
}

# The seed written by instantiate: the part of data before the coefficients of the chain, without comments and with the
# energies, given in units of SCALE, converted to physical units. SCALE depends on the discretization scheme.
sub impurity_seed {
    my ($name, $files, $param, @options) = @_;
    my $directory = File::Spec->catdir($workdir, $name =~ s/\W+/_/gr);
    mkdir $directory or die "$directory: $!";
    chdir $directory or die "$directory: $!";
    for my $file (['param', "[param]\nLambda=$lambda\nNmax=2\nmMAX=80\n$param"], @$files) {
        open my $out, '>', $file->[0] or die "$file->[0]: $!";
        print {$out} $file->[1];
        close $out or die "$file->[0]: $!";
    }
    is(system("'" . join("' '", $instantiate, @options) . "' > log 2>&1"), 0, $name) or return ();
    open my $in, '<', 'data' or die "data: $!";
    my $data = do { local $/; <$in> };
    my ($seed) = $data =~ /\A(.*?)^z$/ms or die "$name: unexpected data layout";
    my ($scale) = $seed =~ /^# SCALE (\S+)$/m or die "$name: no SCALE";
    my @lines = split /\n/, $seed =~ s/^#.*\n//mgr;
    my $sectors = (split ' ', $lines[0])[2];
    $lines[3 * $_] = join ' ', map { $_ * $scale } split ' ', $lines[3 * $_] for 1 .. $sectors;
    return grep { length } split /[\s(),]+/, join ' ', @lines;
}

# The first difference between two seeds, or an empty string. The signs of the eigenvectors are arbitrary: matrix elements
# are compared by magnitude, the ground-state energy (after e) with its sign.
sub difference {
    my ($x, $y) = @_;
    return 'no data' if !@$x || !@$y;
    return 'different length: ' . @$x . ' and ' . @$y if @$x != @$y;
    for my $i (0 .. $#$x) {
        next if $x->[$i] eq $y->[$i];
        my ($u, $v) = ($x->[$i], $y->[$i]);
        return "$u and $v at $i" if $u !~ /^[-+.\d]/ || $v !~ /^[-+.\d]/;
        ($u, $v) = (abs $u, abs $v) if $x->[$i - 1] ne 'e';
        return "$x->[$i] and $y->[$i] at $i" if abs($u - $v) > 1e-12 * (1 + abs $v);
    }
    return '';
}

# Name, symmetry type and options, contents of [extra] or of the model file as a function of the factors e of the exchange
# and h of the hopping, requested operators
my @kondo = ('--sp2k-kondo');
my $spins = "sector s 0 1 0 1 0.18\nsector t 2 1 0 1 -0.06\ntensor S1 2 1 0\n"
    . "block S1 t t 0 0.7071067811865476\nblock S1 t s 0 0.5\nblock S1 s t 0 -0.8660254037844386\n";
my @models = (
    ['spin-1 Kondo, two channels', 'SP2KSU2', \@kondo, sub { "channels=2\njz=" . 0.3 * $_[0] }, 'S_imp f0 T_imp'],
    ['anisotropic Kondo', 'SP2KSZ', \@kondo, sub { "channels=2\njz=" . 0.3 * $_[0] . "\njperp=" . 0.17 * $_[0] . "\nanisotropy=0.05\nB=0.02" }, 'Sz_imp'],
    ['rhombic Kondo', 'SP2K', \@kondo,
     sub { "channels=2\njz=" . 0.3 * $_[0] . "\njperp=" . 0.17 * $_[0] . "\nanisotropy=0.05\nB=0.02\nE=0.03\nBx=0.01" }, 'Sz_imp'],
    ['grouped Kondo', 'SP2KGSU2', \@kondo, sub { "channels=3\ngroups=2 1\nexchange=" . 0.3 * $_[0] . ' ' . 0.2 * $_[0] }, 'S_imp'],
    ['grouped anisotropic Kondo', 'SP2KGSZ', \@kondo,
     sub { "channels=3\ngroups=2 1\nanisotropy=0.05\nexchange=" . 0.3 * $_[0] . ' ' . 0.2 * $_[0] }, 'Sz_imp'],
    ['fundamental Kondo', 'SP2KSU2', ['--sp2k-fundamental-kondo'], sub { "channels=2\njsp=" . 0.4 * $_[0] }, 'G_imp C_imp f0 T_imp'],
    ['Anderson-Hund', 'SP2KSU2', ['--sp2k-anderson-hund'], sub { "channels=2\nJH=0.2\nV=" . 0.16 * $_[1] }, 'S2_imp d Orb_imp f0 T_imp'],
    ['record spin_exchange', 'SP2KSU2', undef, sub { "sp2k 1 1\n${spins}spin_exchange S1 " . 0.2 * $_[0] }, 'S1'],
    ['record spin_exchange, anisotropic', 'SP2KSZ', undef,
     sub { "sp2k 1 1\n${spins}spin_exchange S1 " . 0.2 * $_[0] . ' ' . 0.13 * $_[0] . "\naxial 0.01 0.02 0" }, 'S1'],
    ['record sp_exchange', 'SP2KSU2', undef, sub { "sp2k 1 2\nsector F 0 1 1 0 1 0\nsp_exchange " . 0.2 * $_[0]
        . "\ntensor G 0 1 2 0\nblock G F F 0 1.118033988749895" }, 'G'],
    ['records hybridize and contract', 'SP2KSU2', undef, sub { my ($e, $h) = @_; "sp2k 1 1\nsector spin 1 -1 0 1 -0.1\nsector charge 0 1 1 1 0.1\n"
        . "tensor d 1 -1 1\nblock d charge spin 0 -1.4142135623730951\nblock d spin charge 0 1.4142135623730951\nhybridize d " . 0.1 * $h
        . "\ncontract d f0 " . 0.03 * $h }, 'd f0 T_imp'],
);
for my $case (@models) {
    my ($name, $symtype, $options, $model, $ops) = @$case;
    for my $band (['flat', '', $correction{Y}], ['powerlaw', "band=powerlaw\nexponent=0.3\n", powerlaw_correction(0.3)]) {
        my ($bath, $settings, $factor) = @$band;
        my $generate = sub {
            my ($scheme, $title, @factors) = @_;
            my $contents = $model->(@factors) . "\n";
            my $param = "discretization=$scheme\nsymtype=$symtype\nops=$ops\n$settings";
            return $options ? impurity_seed("$name, $bath, $title", [], "$param\[extra]\n$contents" =~ s/\\\[/[/r, @$options)
                : impurity_seed("$name, $bath, $title", [['model.sp', $contents]], $param, '--sp2k-impurity', 'model.sp');
        };
        my @y = $generate->('Y', 'Y', 1, 1);
        my @z = $generate->('Z', 'Z with corrected couplings', $factor, sqrt $factor);
        my @bare = $generate->('Z', 'Z', 1, 1);
        is(difference(\@y, \@z), '', "$name, $bath: seed with the correction A_Lambda");
        isnt(difference(\@y, \@bare), '', "$name, $bath: the correction changes the seed");
    }
}

# A misspelled coupling is an error, since the seed would be that of another model.
for my $name (qw(Jz Jperp D Gamma)) {
    open my $out, '>', 'param' or die "param: $!";
    print {$out} "[param]\nLambda=2\nNmax=3\nsymtype=SP2KSU2\n[extra]\nchannels=2\njz=0.3\n$name=0.1\n";
    close $out or die "param: $!";
    my $log = `'$instantiate' --sp2k-kondo 2>&1`;
    isnt($?, 0, "unknown setting $name is refused");
    like($log, qr/Unknown Kondo parameter: $name/, "reports $name");
}
chdir File::Spec->rootdir();
done_testing();
