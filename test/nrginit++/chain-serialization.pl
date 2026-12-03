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
my ($full, $method) = $backend eq 'legacy' ? ('old', 'lanczos') : ('rkpw', 'rkpw');

sub generate {
    my ($mode, $width, $mmax, $extra) = @_;
    open my $out, '>', 'param' or die "param: $!";
    print {$out} "[param]\nsymtype=QSZ\nmodel=CLEAN\nNinit=1\nNmax=3\nLambda=2\ndiscretization=Y\n",
        "tri=$mode\ntridiag_method=$method\nbandrescale=$width\npolarized=true\nglobalB=0.25\nmMAX=$mmax\n$extra";
    close $out or die "param: $!";
    return system($initializer);
}

sub same_ratio {
    my ($actual, $reference, $scale, $label) = @_;
    ok(defined($actual) && ($reference == 0 ? $actual == 0 :
        $actual != 0 && abs(($actual / $scale) / $reference - 1) < 1e-12), $label);
}

for my $mmax (80, 998) {
    my $width = $mmax == 80 ? 1e-20 : 1e-305;
    for my $mode ($full, 'cpp', 'none') {
        my $label = "$mode at width $width";
        is(generate($mode, 1, $mmax, ''), 0, "$label generates unit-width reference") or BAIL_OUT('Reference generation failed');
        my $reference = read_data();
        is(generate($mode, $width, $mmax, ''), 0, "$label generates a tiny seed") or BAIL_OUT('Tiny seed generation failed');
        my $data = read_data();
        my ($energy) = $data =~ /^e\n([^\n]+)/m;
        my ($reference_energy) = $reference =~ /^e\n([^\n]+)/m;
        ok(defined($reference_energy) && $reference_energy != 0, "$label unit-width ground state is nonzero");
        same_ratio($energy, $reference_energy, $width, "$label preserves the physical ground-state energy");
        my @chain = tables($data, 'z', 4);
        if ($mode eq 'none') {
            is(scalar(@chain), 0, "$label omits chain tables");
        } else {
            my @reference_chain = tables($reference, 'z', 4);
            same_ratio($chain[2][0], 0.125, $width, "$label keeps the spin-up site-zero field");
            same_ratio($chain[3][0], -0.125, $width, "$label keeps the spin-down site-zero field");
            for my $index (0 .. 3) {
                is(scalar(@{$chain[$index]}), scalar(@{$reference_chain[$index]}), "$label preserves table length");
                for my $site (0 .. $#{$reference_chain[$index]}) {
                    same_ratio($chain[$index][$site], $reference_chain[$index][$site], $width, "$label table $index site $site");
                }
            }
        }
        if ($mode eq 'cpp') {
            my @star = tables($data, 'T', 8);
            my @reference_star = tables($reference, 'T', 8);
            is_deeply(\@star, \@reference_star, "$label preserves normalized star tables");
            ok($star[0][-1] > 0, "$label keeps the last star pole nonzero");
        }
    }
    my $previous = read_data();
    my $option = $mmax == 80 ? 'CHOP' : 'EPSCLIP';
    isnt(generate($full, $width, $mmax, "options=$option\n"), 0, "reject $option");
    is(read_data(), $previous, "rejecting $option preserves data");
}
done_testing();
