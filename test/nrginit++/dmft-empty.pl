#!/usr/bin/env perl
use strict;
use warnings;
use File::Spec;
use File::Temp qw(tempdir);
use FindBin qw($Bin);
use lib $Bin;
use NativeData qw(read_data tables);
use Test::More;

my ($initializer, $backend) = @ARGV;
$initializer = File::Spec->rel2abs($initializer);
my $workdir = tempdir(CLEANUP => 1);
chdir $workdir or die "$workdir: $!";
my ($full, $method, $nmax) = $backend eq 'legacy' ? ('old', 'lanczos', 1) : ('rkpw', 'rkpw', 3);
open my $model, '>', 'weight.m' or die "weight.m: $!";
print {$model} "def1ch[1]; H = gammaPolCh[1] hop[d[],f[0]];\n";
close $model or die "weight.m: $!";

sub generate {
    my ($mode, $scheme, $density, $last) = @_;
    open my $out, '>', 'param' or die "param: $!";
    print {$out} "[param]\nsymtype=QS\nmodel=weight.m\nNmax=$last\nLambda=2\nz=1\nband=dmft\nmMAX=5\n",
        "tri=$mode\ntridiag_method=$method\ndiscretization=$scheme\n[extra]\nGamma=1\n[dmft]\ngamma=$density\n";
    close $out or die "param: $!";
    return system($initializer);
}

sub near {
    my ($actual, $expected, $label) = @_;
    cmp_ok(abs($actual - $expected), '<', 2e-13, $label);
}

my $density = 'If[eps>1/2, 2 eps, If[eps>1/16 && eps<=1/8, 3 eps, '
    . 'If[eps>=-1/2 && eps< -1/4, -4 eps, If[eps>=-1/4 && eps< -1/8, -5 eps, 0]]]]';
my @mass = ([3/4, 0, 0, 9/512, 0, 0], [0, 3/8, 15/128, 0, 0, 0]);
my $theta = 645/512;
for my $scheme ('Y', 'C') {
    my $pole_factor = $scheme eq 'Y' ? 7/9 : 3/4;
    my $correction = $scheme eq 'Y' ? (3/2) * log(2) : 1;
    for my $scale (1, 1e-80) {
        my $label = "$scheme at density scale $scale";
        my $gamma = $scale == 1 ? $density : "10^-80 ($density)";
        is(generate('cpp', $scheme, $gamma, $nmax), 0, "$label generates stars") or BAIL_OUT('Star generation failed');
        my $data = read_data();
        my ($energy) = $data =~ /^e\n([^\n]+)/m;
        near($energy / sqrt($scale), -2 * sqrt($theta * $correction / (4 * atan2(1, 1))), "$label hybridization weight");
        my @stars = tables($data, 'T', 4);
        is_deeply([map { scalar @$_ } @stars], [6, 6, 6, 6], "$label star dimensions");
        my @moments = (0) x 8;
        for my $side (0 .. 1) {
            for my $shell (0 .. 5) {
                my $upper = 2 ** (-$shell);
                my $pole = $stars[$side][$shell];
                my $amplitude = $stars[$side + 2][$shell];
                my $weight = $mass[$side][$shell] / $theta;
                my $expected = $upper * ($weight == 0 ? 3/4 : $pole_factor);
                near($pole / $expected, 1, "$label branch $side shell $shell pole");
                if ($weight == 0) {
                    is(0 + $amplitude, 0, "$label branch $side shell $shell empty");
                } else {
                    near($amplitude**2 / $weight, 1, "$label branch $side shell $shell weight");
                }
                $moments[$_] += $weight * (($side ? -1 : 1) * $expected)**$_ for 0 .. 7;
            }
        }
        is(generate($full, $scheme, $gamma, $nmax), 0, "$label generates Wilson chain") or BAIL_OUT('Chain generation failed');
        my ($hopping, $onsite) = tables(read_data(), 'z', 2);
        is(scalar(@$onsite), $nmax + 1, "$label chain length");
        is(0 + $hopping->[-1], 0, "$label exact terminal hopping") if $backend eq 'rkpw';
        my @column = (1, (0) x $nmax);
        for my $order (0 .. 2 * $nmax + 1) {
            near($column[0], $moments[$order], "$label chain moment $order");
            @column = map {
                $onsite->[$_] * $column[$_] +
                    ($_ > 0 ? $hopping->[$_ - 1] * $column[$_ - 1] : 0) +
                    ($_ < $nmax ? $hopping->[$_] * $column[$_ + 1] : 0)
            } 0 .. $nmax;
        }
    }
}
my $previous = read_data();
for my $invalid ("-($density)", 'I', 'unknownDensity', '1') {
    isnt(generate($full, 'C', $invalid, $nmax), 0, "reject invalid or incomplete density $invalid");
    is(read_data(), $previous, 'rejecting input preserves data');
}
isnt(generate($full, 'C', $density, $nmax + 1), 0, 'reject length past exact support') if $backend eq 'rkpw';
done_testing();
