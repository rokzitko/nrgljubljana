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
mkdir 'solutions' or die "solutions: $!";
my ($full, $method) = $backend eq 'legacy' ? ('old', 'lanczos') : ('rkpw', 'rkpw');
my $gap = 0.25;
open my $model, '>', 'weight.m' or die "weight.m: $!";
print {$model} "def1ch[1]; H = gammaPolCh[1] hop[d[],f[0]];\n";
close $model or die "weight.m: $!";

sub write_density {
    my ($width) = @_;
    open my $out, '>', 'Delta.dat' or die "Delta.dat: $!";
    print {$out} $width * $_, ' ', 1 / (2 * $width), "\n" for (-1, -0.5, -0.25, 0.25, 0.5, 1);
    close $out or die "Delta.dat: $!";
}

sub energy {
    my ($x, $edge) = @_;
    my $flat = $x < 2 ? 2 - $x + (1 - 2**(1 - $x)) / log(2) : 2**(2 - $x) / (2 * log(2));
    return $edge + (1 - $edge) * $flat;
}

sub write_table {
    my ($name, $edge, @grid) = @_;
    open my $out, '>', "solutions/$name" or die "solutions/$name: $!";
    printf {$out} "%.17g %.17g\n", $_, energy($_, $edge) / 2**(2 - $_) for @grid;
    close $out or die "solutions/$name: $!";
}

sub generate {
    my (%overrides) = @_;
    my %params = (symtype => 'QS', model => 'weight.m', Nmax => 4, mMAX => 4,
                  band => 'asymode', solpath => 'solutions', xmax => 99, hardgap => 'true',
                  boundary => $gap, bandrescale => 1, Lambda => 2, z => 0.5,
                  tri => $full, tridiag_method => $method, %overrides);
    write_density($params{bandrescale});
    open my $out, '>', 'param' or die "param: $!";
    print {$out} "[param]\n", map { "$_=$params{$_}\n" } sort keys %params;
    close $out or die "param: $!";
    return system($initializer);
}

sub near {
    my ($actual, $expected, $label) = @_;
    cmp_ok(abs($actual - $expected), '<', 2e-13, $label);
}

my @grid = map { $_ / 8 } 8 .. 44;
for my $name ('FSOL.dat', 'FSOLNEG.dat') {
    write_table($name, $gap, @grid);
}
my $theta = (1 - $gap) * (1 - 2**(-4.5));
for my $width (1, 2) {
    is(generate(tri => 'cpp', bandrescale => $width), 0, "generate deferred star at width $width") or BAIL_OUT('Star generation failed');
    my ($ground) = read_data() =~ /^e\n([^\n]+)/m;
    near($ground, -2 * sqrt($theta / (4 * atan2(1, 1))), 'hybridization uses retained weight');
    my ($ep, $em, $up, $um) = tables(read_data(), 'T', 4);
    my $upper = 1;
    my $second_moment = 0;
    for my $shell (0 .. 4) {
        my $lower = $gap + (1 - $gap) * 2**(-0.5 - $shell);
        my $pole = energy(1.5 + $shell, $gap);
        my $weight = ($upper - $lower) / (2 * $theta);
        near($ep->[$shell], $pole, "positive pole at shell $shell");
        near($em->[$shell], $pole, "negative pole at shell $shell");
        near($up->[$shell]**2, $weight, "positive mass at shell $shell");
        near($um->[$shell]**2, $weight, "negative mass at shell $shell");
        $second_moment += 2 * $weight * $pole**2;
        $upper = $lower;
    }
    is(generate(bandrescale => $width), 0, "generate full chain at width $width") or BAIL_OUT('Chain generation failed');
    my ($hopping, $onsite) = tables(read_data(), 'z', 2);
    near($hopping->[0] / $width, sqrt($second_moment), 'physical first hopping');
    near($onsite->[0], 0, 'symmetric gap is centered');
}
is(generate(tri => 'cpp', z => 0.37), 0, 'generate an off-grid twist') or BAIL_OUT('Off-grid generation failed');
my ($ep) = tables(read_data(), 'T', 4);
my $fraction = (5.37 - 5.25) / 0.125;
near($ep->[4], (1 - $fraction) * energy(5.25, $gap) + $fraction * energy(5.375, $gap), 'interpolate the representative energy');
my $previous = read_data();
for my $name ('FSOL.dat', 'FSOLNEG.dat') {
    write_table($name, $gap, @grid[0 .. $#grid - 1]);
    isnt(generate(), 0, "reject incomplete $name even at large xmax");
    is(read_data(), $previous, 'coverage error preserves the previous seed');
    write_table($name, $gap, @grid);
}
write_table('FSOL.dat', $gap, reverse @grid);
isnt(generate(), 0, 'reject unordered abscissas');
write_table('FSOL.dat', 0, @grid);
isnt(generate(), 0, 'reject representatives outside the gap');
write_table('FSOL.dat', $gap, @grid);
isnt(generate(adapt => 'true'), 0, 'reject adaptive mesh with a hard gap');
isnt(generate(band => 'flat'), 0, 'reject a hard gap with the flat-band constructor');
for my $boundary (-0.1, 1, 'Infinity') {
    isnt(generate(boundary => $boundary), 0, "reject boundary $boundary");
}
is(read_data(), $previous, 'validation errors preserve the previous seed');
for my $name ('FSOL.dat', 'FSOLNEG.dat') {
    write_table($name, 0, @grid);
}
is(generate(boundary => 0), 0, 'zero boundary runs as an ungapped band');
my ($ground) = read_data() =~ /^e\n([^\n]+)/m;
near($ground, -2 / sqrt(4 * atan2(1, 1)), 'ungapped hybridization uses the full band weight');
done_testing();
