use strict;
use warnings;

my ($root, $build, $fixture, $kernel) = @ARGV;
if (-e 'data') {
    unlink 'data' or die "Cannot remove stale data: $!\n";
}
system("$root/test/nrginit/run", $kernel) == 0 && -s 'data' or die "SDS initialization failed\n";

open my $in, '<', 'data' or die "data: $!\n";
my @lines = <$in>;
close $in or die "data: $!\n";
my ($pairing) = grep { $lines[$_] =~ /^Z\s*$/ } 0 .. $#lines;
die "Missing SDS pairing tables\n" unless defined $pairing;
my ($last) = $lines[$pairing + 1] =~ /^(\d+)\s*$/;
die "Missing SDS pairing length\n" unless defined($last) && $last > 0;
my $first_gap = $pairing + 2;
my $second_gap = $first_gap + $last + 2;
die "Mismatched SDS pairing table lengths\n" unless $lines[$second_gap - 1] eq $lines[$first_gap - 1];

# The archived current calculation has the opposite gap on the second
# channel after site zero. The seed contains equal gaps on the two sites.
for my $site (0 .. $last) {
    die "Expected equal positive gaps at site $site\n"
        unless $lines[$first_gap + $site] eq $lines[$second_gap + $site] && 0 + $lines[$second_gap + $site] > 0;
    $lines[$second_gap + $site] = '-' . $lines[$second_gap + $site] if $site > 0;
}
open my $out, '>', 'data' or die "data: $!\n";
print {$out} @lines;
close $out or die "data: $!\n";

system($^X, "$root/test/nrginit/compare-degenerate-data.pl", '--sector-fields', '1', "$fixture/data", 'data') == 0
    or die "SDS seed comparison failed\n";
exec "$root/test/c++/runtest", $root, $build, $fixture or die "Could not start SDS solver regression: $!\n";
