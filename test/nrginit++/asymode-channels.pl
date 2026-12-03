#!/usr/bin/env perl
use strict;
use warnings;
use File::Copy qw(copy);
use File::Spec;
use File::Temp qw(tempdir);
use FindBin qw($Bin);
use lib $Bin;
use NativeData qw(read_data tables);
use Test::More;

my ($initializer, $backend, $source) = @ARGV;
$initializer = File::Spec->rel2abs($initializer);
$source = File::Spec->rel2abs($source);
my $workdir = tempdir(CLEANUP => 1);
chdir $workdir or die "$workdir: $!";
mkdir 'solutions' or die "solutions: $!";
my ($full, $method) = $backend eq 'legacy' ? ('old', 'lanczos') : ('rkpw', 'rkpw');
my @bands = (
    {pos => 'FSOL.dat', neg => 'FSOLNEG.dat', sign => 1},
    {pos => 'FSOLNEG.dat', neg => 'FSOL.dat', sign => -1},
);

sub install_band {
    my ($band, $suffix) = @_;
    open my $in, '<', "$source/Delta.dat" or die "Delta.dat: $!";
    open my $out, '>', "density$suffix" or die "density$suffix: $!";
    for my $line (<$in>) {
        my ($energy, $weight) = split ' ', $line;
        print {$out} $band->{sign} * $energy, " $weight\n";
    }
    close $out or die "density$suffix: $!";
    copy("$source/$band->{pos}", "solutions/FSOL.dat$suffix") or die "FSOL.dat$suffix: $!";
    copy("$source/$band->{neg}", "solutions/FSOLNEG.dat$suffix") or die "FSOLNEG.dat$suffix: $!";
}

sub generate {
    my ($mode, $channels) = @_;
    open my $out, '>', 'param' or die "param: $!";
    print {$out} "[param]\nsymtype=QSZ\nmodel=bath.m\nband=asymode\ndos=density\nsolpath=solutions\n",
        "Nmax=4\nNinit=1\nz=0.37\ntri=$mode\ntridiag_method=$method\n";
    close $out or die "param: $!";
    open my $model, '>', 'bath.m' or die "bath.m: $!";
    print {$model} "def${channels}ch[0]; H = H0;\n";
    close $model or die "bath.m: $!";
    return system($initializer);
}

for my $mode ($full, 'cpp') {
    my (@reference, @ground);
    for my $channel (0 .. 1) {
        install_band($bands[$channel], '');
        is(generate($mode, 1), 0, "$mode single-channel reference $channel") or BAIL_OUT('Reference generation failed');
        my $data = read_data();
        $reference[$channel] = [tables($data, 'z', 2), tables($data, 'T', 4)];
        ($ground[$channel]) = $data =~ /^e\n([^\n]+)/m;
    }
    isnt($reference[0][1][0], $reference[1][1][0], 'the two reference onsite energies differ');
    isnt($reference[0][1][0], 0, 'the first bath is asymmetric');
    install_band($bands[0], '');
    install_band($bands[1], '2');
    is(generate($mode, 2), 0, "$mode two-channel initialization") or BAIL_OUT('Two-channel generation failed');
    my $data = read_data();
    my @actual = (tables($data, 'z', 4), tables($data, 'T', 8));
    my @expected = map { ($reference[0][$_], $reference[1][$_]) } 0 .. $#{$reference[0]};
    is_deeply(\@actual, \@expected, "$mode preserves independent onsite, hopping and star tables in channel order");
    my ($energy) = $data =~ /^e\n([^\n]+)/m;
    cmp_ok(abs($energy - $ground[0] - $ground[1]), '<', 1e-13, "$mode seed includes the distinct baths");
    unlink 'solutions/FSOLNEG.dat2' or die "FSOLNEG.dat2: $!";
    isnt(generate($mode, 2), 0, "$mode requires a second negative table");
    is(read_data(), $data, "$mode missing channel input preserves the previous seed");
}
done_testing();
