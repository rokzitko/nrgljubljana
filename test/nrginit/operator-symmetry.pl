#!/usr/bin/env perl
# Operators and the symmetry type: singlets that do not commute with the SU(2) generators are refused, and operators
# whose matrix elements are all zero give a warning.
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

# Return the status and the messages. Mathematica breaks long lines with a backslash.
sub run {
    my ($symtype, $model, $ops) = @_;
    write_file('param', "[param]\nsymtype=$symtype\nmodel=$model\nLambda=2\nNmax=1\nops=$ops\n[extra]\nU=1\nGamma=0.1\ndelta=0\nspin=1\nJkondo=0.2\nB=0\n");
    my $command = join ' ', map { "'$_'" } @initializer;
    my $status = system("$command > log 2>&1");
    return ($status, read_file('log') =~ s/\\\n\s*//gr);
}

sub accepted {
    my ($symtype, $model, $ops) = @_;
    my ($status, $log) = run($symtype, $model, $ops);
    is($status, 0, "$symtype, $model: $ops") or diag(substr($log, -2000));
    my $data = $status == 0 ? read_file('data') : '';
    ok($data =~ /^[a-z]\Q$_\E$/m, "$symtype, $model: data contains $_") for split ' ', $ops;
    unlike($log, qr/WARNING/, "$symtype, $model: no warning");
}

sub refused {
    my ($symtype, $model, $op, $hint) = @_;
    my ($status, $log) = run($symtype, $model, $op);
    isnt($status, 0, "$symtype, $model: $op is refused");
    like($log, qr/Operator \Q$op\E does not conserve the SU\(2\) quantum numbers for symtype=$symtype\.\s*$hint/, "$symtype, $model: message for $op");
    ok(!-e 'data', "$symtype, $model: no data");
}

sub warned {
    my ($symtype, $model, $op, $expected) = @_;
    my ($status, $log) = run($symtype, $model, $op);
    is($status, 0, "$symtype, $model: $op is accepted") or diag(substr($log, -2000));
    like($log, qr/WARNING: all matrix elements of operator $op are zero for symtype=$symtype, and so are its correlators\.\s+$expected/,
         "$symtype, $model: warning for $op");
}

my $isospin = qr/Charge operators are components of the isospin/;
my $orbital = qr/With these symmetries only sums over the three orbitals are scalars/;

# Isospin: the charge is a component of a vector, its square on one orbital is a scalar.
accepted('ISO', 'SIAM', 'I q_d^2 q_f^2 flm P1 SdSf hop0 Himp Hhyb A_d');
refused('ISO', 'SIAM', 'n_d', $isospin);
refused('ISOSZ', 'SIAM', 'hop0-n_d', $isospin);
# Impurity spin: the exchange coupling contains kets.
accepted('ISOSZ', 'KONDO', 'Himp Hhyb q_f^2 SZ SZf0');
refused('ISOSZ', 'KONDO', 'n_f', $isospin);
# One isospin for each channel
accepted('DBLSU2', 'ZERO', 'q_f^2 q_f1^2 q_f^2*q_f1^2 SZf0');
refused('DBLSU2', 'ZERO', 'n_f1', $isospin);
# The projection of the basis on single occupancy makes n_d a number.
write_file('modeloperators.m', "Join[mtSingletOp[\"n_f0\", number[f[0]]], mtSingletOp[\"n_d0\", number[d[]]], mtGlobalOp[\"Qtot\", number[f[0]]+number[d[]]-2]]\n");
write_file('sw.m', "def1ch[1];\nH = H0 + spinspin[f[0], d[]]/5;\nBASISRULE = \"projector[d[], 5]\";\n");
accepted('ISO', 'sw.m', 'SdSf n_d0');
refused('ISO', 'sw.m', 'n_f0', $isospin);
# Operators from modeloperators.m, singlets and global operators
refused('ISO', 'SIAM', 'Qtot', $isospin);
accepted('QS', 'SIAM', 'Qtot n_d n_f0 sigma_d');
# Total spin
refused('QS', 'SIAM', 'SZf0', qr/\s/);
accepted('QSZ', 'SIAM', 'SZf0 SZd n_d_up A_d');

# Total angular momentum: f[1], f[0] and f[-1] form a triplet.
write_file('three.m', "def3ch[0];\nH0 = H0 /. {f[t_, 0, s_] :> f[t, -1, s], f[t_, 1, s_] :> f[t, 0, s], f[t_, 2, s_] :> f[t, +1, s]};\nH = H0;\n");
write_file('modeloperators.m', "Join[mtSingletOp[\"n1\", number[f[1]]], mtSingletOp[\"nsum\", number[f[1]]+number[f[0]]+number[f[-1]]]]\n");
accepted('QJ', 'three.m', 'nsum');
refused('QJ', 'three.m', 'n1', $orbital);

# Operators without matrix elements
write_file('modeloperators.m', "mtTripletOp[\"Sloc\", d[]]\n");
accepted('QS', 'SIAM', 'Sloc');
warned($_, 'SIAM', 'Sloc', qr/Triplet operators are calculated only for symtype=QS, QSLR, SPSU2, QST and QSTZ\. The z component is a singlet here: use SZd, or mtSingletOp with spinz\./)
    for qw(QSZ ISOSZ);
unlink 'modeloperators.m';
warned('QSZ', 'SIAM', 'SPd', qr/It changes the quantum numbers, or the states on which it acts are not in the basis\./);

chdir '/';
done_testing();
