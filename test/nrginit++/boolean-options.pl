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

sub write_param {
    my ($value) = @_;
    open my $out, '>', 'param' or die "param: $!";
    print {$out} "[param]\nsymtype=QSZ\nmodel=CLEAN\ntri=$tri\nNmax=1\npolarized=$value\n";
    close $out or die "param: $!";
}

sub data {
    open my $in, '<', 'data' or die "data: $!";
    local $/;
    return <$in>;
}

my %reference;
for my $canonical (qw(true false)) {
    write_param($canonical);
    is(system($initializer), 0, "generate with polarized=$canonical") or BAIL_OUT('Initialization failed');
    $reference{$canonical} = data();
}
isnt($reference{true}, $reference{false}, 'polarization changes the coefficient layout');

for my $value ('yes', 'YES', 'tRuE', '  YeS  ', '1', 'no', 'NO', 'fAlSe', '  nO  ', '0') {
    my $canonical = $value =~ /yes|true|1/i ? 'true' : 'false';
    write_param($value);
    is(system($initializer), 0, "accept polarized=[$value]");
    is(data(), $reference{$canonical}, "polarized=[$value] selects the $canonical layout");
}

my $previous = data();
for my $value ('', 'maybe', '2') {
    write_param($value);
    isnt(system($initializer), 0, "reject polarized=[$value]");
    is(data(), $previous, 'rejected input preserves the seed');
}
done_testing();
