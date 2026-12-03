#!/usr/bin/env perl
use strict;
use warnings;
use File::Spec;
use File::Temp qw(tempdir);
use Test::More;

my ($initializer, $backend) = @ARGV;
$initializer = File::Spec->rel2abs($initializer);
my $tri = $backend eq 'legacy' ? 'old' : 'rkpw';
my $workdir = tempdir(CLEANUP => 1);
chdir $workdir or die "$workdir: $!";

sub write_file {
    my ($path, $contents) = @_;
    open my $out, '>', $path or die "$path: $!";
    print {$out} $contents or die "$path: $!";
    close $out or die "$path: $!";
}

sub read_data {
    open my $in, '<', 'data' or die "data: $!";
    local $/;
    return <$in>;
}

sub write_parameters {
    my ($options) = @_;
    write_file('param', <<"PARAM");
[extra]
Omega=0.7

[param]
tri=$tri
symtype=SPU1
model=model.m
floquet=true
options=$options
ops=m m^2
Nmax=1
data_has_rescaled_energies=false
PARAM
}

write_file('model.m', <<'MODEL');
def1ch[0];
MAKEFLOQUET = 1;
H = H0 + Omega floquetnumber[ncut] + 0.2 floquetcos[ncut] +
    floquetlift[1, 3, ncut] + floquetshift[-3, ncut] + 0.1 floquetid[ncut];
MODEL
write_file('modeloperators.m', <<'OPERATORS');
mtSingletOp["m", floquetnumber[ncut]];
mtSingletOp["m^2", pow[floquetnumber[ncut], 2]];
OPERATORS

for my $cutoff (0, 1) {
    write_parameters("Ncut=$cutoff");
    is(system($initializer), 0, "generate a Floquet seed at Ncut=$cutoff") or BAIL_OUT('Initialization failed');
    my @records = grep { /\S/ && !/^#/ } split /\n/, read_data();
    my (undef, undef, $sectors) = split ' ', shift @records;
    is($sectors, 3, 'mode extension preserves the SPU1 sectors');
    for (1 .. $sectors) {
        my $sector = shift @records;
        my $states = shift @records;
        my @energies = split ' ', shift @records;
        my $bath_size = $sector == 1 ? 2 : 1;
        my @expected = map { ($_) x $bath_size } map { 0.1 + $_ * sqrt(0.7**2 + 2 * 0.2**2) } -$cutoff .. $cutoff;
        is($states, scalar @expected, "sector $sector retains the expected number of modes");
        my $matches = @energies == @expected;
        $matches &&= abs($energies[$_] - $expected[$_]) < 1e-12 for 0 .. $#expected;
        ok($matches, "sector $sector matches the open-boundary analytic spectrum");
    }
}

my $seed = read_data();
for my $invalid ('', 'Ncut=-0', 'Ncut=1 Ncut=1') {
    write_parameters($invalid);
    isnt(system($initializer), 0, "reject malformed Floquet options [$invalid]");
    is(read_data(), $seed, 'rejected options preserve the published seed');
}
done_testing();
