#!/usr/bin/env perl
use strict;
use warnings;
use File::Spec;
use File::Temp qw(tempdir);
use Test::More;

my ($initializer, $backend) = @ARGV;
$initializer = File::Spec->rel2abs($initializer);
my $workdir = tempdir(CLEANUP => 1);
chdir $workdir or die "$workdir: $!";

sub generate {
    my ($selection) = @_;
    open my $out, '>', 'param' or die "param: $!";
    print {$out} "[extra]\nU=0.1\nGamma=0.1\ndelta=0\n[param]\nsymtype=QS\nmodel=SIAM\nNinit=1\nNmax=3\n$selection";
    close $out or die "param: $!";
    is(system($initializer), 0, "generate with [$selection]") or BAIL_OUT('Initialization failed');
    open my $in, '<', 'data' or die "data: $!";
    local $/;
    return <$in>;
}

my ($full, $method, $other) = $backend eq 'legacy' ? ('old', 'lanczos', 'rkpw') : ('rkpw', 'rkpw', 'lanczos');
my $chain = generate("tri=$full\ntridiag_method=$other\n");
is(generate("tri=$full\ntridiag_method=$method\n"), $chain, 'full-chain selection takes precedence over runtime method');
if ($backend eq 'rkpw') {
    is(generate(''), $chain, 'omitted selectors use the RKPW full chain');
}
my ($head, $coefficients) = split /^z\n/m, $chain;
like($coefficients, qr/\A3\n/, 'full-chain tables end at Nmax');
my ($deferred_head, $prefix) = split /^z\n/m, generate("tri=cpp\ntridiag_method=$method\n");
is($deferred_head, $head, 'deferred mode uses the same seed');
like($prefix, qr/\A1\n(?:[^\n]*\n){2}1\n(?:[^\n]*\n){2}T\n/, 'deferred mode writes the two site-one tables and the star');
is(generate("tri=none\ntridiag_method=$method\n"), $head, 'seed-only mode emits the same operators and energies');
done_testing();
