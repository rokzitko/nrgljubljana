#!/usr/bin/env perl
# Definitions of the built-in models: the Schrieffer-Wolff exchange, the Yoshida correction of the Dzyaloshinskii-Moriya
# coupling, and Himp and Hhyb. Input tables: the parameters in the first line of FSOL.dat and an index column in xi.dat.
# @ARGV = initializer command
use strict;
use warnings;
use File::Temp qw(tempdir);
use Test::More;

my @initializer = @ARGV;
my $workdir = tempdir(CLEANUP => 1);
chdir $workdir or die "$workdir: $!";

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

sub run {
    my ($title, $param, $expected) = @_;
    unlink 'data';
    write_file('param', $param);
    my $command = join ' ', map { "'$_'" } @initializer;
    my $status = system("$command > log 2>&1");
    my $log = read_file('log');
    if ($expected) {
        isnt($status, 0, "$title: refused");
        like($log, $expected, "$title: message");
        ok(!-e 'data', "$title: no data");
        return;
    }
    is($status, 0, "$title: accepted") or diag(substr($log, -2000));
    return $status == 0 ? read_file('data') : '';
}

# The matrix elements of one operator: the text after its name up to the next name (a letter in the first column).
sub largest_element {
    my ($data, $name) = @_;
    $data =~ /^s\Q$name\E\n(.*?)(?=^[a-zA-Z#])/ms or return -1;
    my $max = 0;
    for (grep { /\./ || /e/ } split ' ', $1) { $max = abs($_) if abs($_) > $max; }
    return $max;
}

# Equality of all numbers up to rounding. The signs of the eigenvectors are not fixed.
sub same_seed {
    my ($title, $first, $second) = @_;
    my @a = split ' ', $first =~ s/^#.*\n//mgr;
    my @b = split ' ', $second =~ s/^#.*\n//mgr;
    my @different = grep { my ($x, $y) = ($a[$_], $b[$_]); $x ne $y && ($x !~ /^[-+\d.]/ || abs(abs($x) - abs($y)) > 1e-10) } 0 .. $#a;
    ok(@a > 20 && @a == @b && !@different, $title) or diag("$a[$different[0]] $b[$different[0]]");
}

# J = 2 V^2 (1/|U/2-delta| + 1/|U/2+delta|) with V^2 = 2 D Gamma/pi. With discretization=Y V^2 contains A_Lambda, as does
# the exchange of the variant KONDO.
my $pi = 4 * atan2(1, 1);
my ($D, $Gamma, $U, $delta) = (2, 0.1, 1.0, 0.1);
my $J = 2 * (2 * $D * $Gamma / $pi) * (1 / ($U / 2 - $delta) + 1 / ($U / 2 + $delta));
for my $discretization (qw(Z Y)) {
    my $param = "[param]\nsymtype=QS\nmodel=SIAM\nvariant=VARIANT\nLambda=2\nNmax=2\ndiscretization=$discretization\nbandrescale=$D\nops=SdSf\n[extra]\n";
    my $sw = run("SW, $discretization", ($param =~ s/VARIANT/SW/r) . "U=$U\ndelta=$delta\nGamma=$Gamma\n");
    my $kondo = run("KONDO, $discretization", ($param =~ s/VARIANT/KONDO/r) . sprintf("Jkondo=%.16g\n", $J));
    same_seed("SW is KONDO with the exchange of the Schrieffer-Wolff transformation, $discretization", $sw, $kondo);
}

# Himp and Hhyb add up to H without the band.
my %models = (
    KONDO => ['QSZ', "spin=1\nJkondo=0.3\nB=0.2\n"],
    TWOKONDO => ['QSZ', "spin1=1\nspin2=1/2\nJkondo1=0.3\nJkondo2=0.2\nB=0.1\n"],
    SIDE => ['QS', "U=1\ndelta=0.1\nt=0.3\nGamma=0.1\n"],
    SIAM => ['QS', "U=1\ndelta=0.1\nGamma=0.1\n"],
);
write_file('modeloperators.m', "mtSingletOp[\"rest\", Expand[(H - H0 - Himp - Hhyb) /. params]]\n");
for my $model (sort keys %models) {
    my ($symtype, $extra) = @{$models{$model}};
    my $data = run($model, "[param]\nsymtype=$symtype\nmodel=$model\nLambda=2\nNmax=1\ndiscretization=Y\nz=0.8\nops=Himp Hhyb rest\n[extra]\n$extra");
    ok(largest_element($data, 'Himp') > 0.01 && largest_element($data, 'Hhyb') > 0.01, "$model: Himp and Hhyb are not zero");
    ok(abs(largest_element($data, 'rest')) < 1e-12, "$model: H = H0 + Himp + Hhyb");
}
unlink 'modeloperators.m';

# The tables of representative energies belong to one value of Lambda.
my $asymode = "[param]\nsymtype=QS\nmodel=SIAM\nLambda=2\nNmax=2\nband=asymode\nsolpath=.\nops=n_d\n[extra]\nU=1\ndelta=0\nGamma=1\n";
write_file('Delta.dat', "-1 0.1\n-0.5 0.1\n0.5 0.1\n1 0.1\n");
my $table = "1 1\n" . join('', map { "$_ 0.7213475204444817\n" } 2 .. 30);
for my $header ('', "# Lambda=2 bandrescale=1 adapt=false boundary=0\n") {
    write_file($_, $header . $table) for qw(FSOL.dat FSOLNEG.dat);
    run('tables ' . ($header ? 'with' : 'without') . ' their parameters', $asymode);
}
write_file('FSOL.dat', "# Lambda=3 bandrescale=1 adapt=false boundary=0\n$table");
run('tables for another Lambda', $asymode, qr/FSOL\.dat was calculated with Lambda=3/);

# The energies at x=1+m+z with m=0..mMAX must be positive.
for my $file (qw(FSOL.dat FSOLNEG.dat)) {
    for my $value ('-0.76', '0') {
        write_file($_, $table) for qw(FSOL.dat FSOLNEG.dat);
        write_file($file, $table =~ s/^6 .*$/6 $value/mr);
        run("$file: value $value", $asymode, qr/Representative energies must be positive and finite: \Q$file\E gives E=[-\d.e]+ at x=6\. Calculate the tables with adapt --integral/);
    }
}

# Tables of coefficients have one number per line.
my $manual = "[param]\nsymtype=QS\nmodel=SIAM\nLambda=2\nNmax=2\nband=manual\ntri=manual\nops=n_d\n[extra]\nU=1\ndelta=0\nGamma=1\n";
write_file('theta.dat', "0.1\n");
write_file('zeta.dat', "0\n0\n0\n");
write_file('xi.dat', "0.5\n0.4\n0.3\n");
run('coefficients', $manual);
run('coefficients without Gamma', $manual =~ s/^Gamma=1\n//mr, qr/band=manual requires Gamma/);
write_file('model.m', "def1ch[1];\nH = H0 + H1 + hop[f[0], d[]]/5;\n");
run('own coupling without Gamma', $manual =~ s/^Gamma=1\n//mr =~ s/^model=SIAM$/model=model.m/mr);
write_file('xi.dat', "0 0.5\n1 0.4\n2 0.3\n");
run('coefficients with an index', $manual, qr/xi\.dat has two numbers per line/);

chdir '/';
done_testing();
