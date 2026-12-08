#!/usr/bin/env perl
use strict;
use warnings;
use File::Spec;
use File::Temp qw(tempdir);
use Test::More;

my ($case, @command) = @ARGV;
@command && $case =~ /\A(?:polarized|unpolarized|polarized_mixing)\z/
    or die "Usage: $0 polarized|unpolarized|polarized_mixing INITIALIZER [KERNEL]\n";
@command = map { File::Spec->rel2abs($_) } @command;
my $polarized = $case ne 'unpolarized';
my $mixing = $case eq 'polarized_mixing';
my $cwd = File::Spec->rel2abs('.');
END { chdir $cwd if defined $cwd; }  # leave the temporary tree before File::Temp removes it
my $root = tempdir(CLEANUP => 1);
# The legacy initializer also searches the parent of the calculation directory.
mkdir "$root/seed" or die "mkdir: $!";
chdir "$root/seed" or die "chdir: $!";

sub write_file {
    my ($path, $contents) = @_;
    open my $out, '>', $path or die "$path: $!";
    print {$out} $contents;
    close $out or die "$path: $!";
}

my ($gamma, $borb) = (0.2, 0.375);
my $delta = $mixing ? 0 : 0.125;
my @up = (0.25, 1);
my @down = $polarized ? (2.25, 4) : @up;
my @tables = (@up, $polarized ? @down : ());
for my $i (1 .. @tables) {
    write_file("theta$i.dat", "$tables[$i-1]\n");
    write_file("xi$i.dat", "0.5\n0.25\n");
    write_file("zeta$i.dat", "0\n0\n");
}
write_file('param', "[param]\nsymtype=QSZ\nmodel=SU4\nband=manual\ntri=manual\ndiscretization=Z\n"
    . "Ninit=0\nNmax=1\ndata_has_rescaled_energies=false\nU=0\nGamma=$gamma\ndelta=$delta\n"
    . 'polarized=' . ($polarized ? 'true' : 'false') . "\n" . ($mixing ? "variant=MIXING\n" : '')
    . "[extra]\nB=0\nBorb=$borb\nphi=1\n" . ($mixing ? "beta=!Pi/4\n" : ''));
is(system({ $command[0] } @command), 0, "initialize SU4 $case") or BAIL_OUT('Initializer failed');

open my $in, '<', 'data' or die "data: $!";
my $data = do { local $/; <$in> };
my ($spectrum) = split /^f\h/m, $data, 2;  # sectors precede Wilson matrix elements
my ($ground) = $data =~ /^e\h*\n\h*(\S+)/m or die "Missing absolute ground energy";
my $expected_ground = 0;
my $pi = 4 * atan2(1, 1);
for my $ssz (2, 0) {  # Q = N - 4 = -3; the second QSZ label is 2 Sz + 1
    my @v2 = map { $gamma * $_ / $pi } ($ssz == 2 ? @up : @down);
    my @levels;
    if ($mixing) {
        # At beta=Pi/4 only the even dot couples, with squared hopping
        # sqrt(2) (V1^2 + V2^2). Borb couples even and odd dots. This
        # leaves a three-site chain with zero onsite energies and a free bath mode.
        my $e = sqrt($borb**2 + sqrt(2) * ($v2[0] + $v2[1]));
        @levels = (-$e, 0, 0, $e);
    } else {
        # Two independent dimers [[eps, V], [V, 0]] per spin.
        for my $ch (0, 1) {
            my $eps = $delta + ($ch ? $borb : -$borb);
            my $gap = sqrt($eps**2 + 4 * $v2[$ch]);
            push @levels, ($eps - $gap)/2, ($eps + $gap)/2;
        }
        @levels = sort { $a <=> $b } @levels;
    }
    $expected_ground += $_ for grep { $_ < 0 } @levels;
    my ($row) = $spectrum =~ /^-3\h+$ssz\h*\n4\h*\n([^\n]+)/m or die "Missing four levels in sector (-3,$ssz)";
    my @actual = map { $ground + $_ } split ' ', $row;
    is(scalar @actual, 4, "(-3,$ssz) level count") or BAIL_OUT('Incomplete spectrum');
    for my $i (0 .. 3) {
        cmp_ok(abs($actual[$i] - $levels[$i]), '<', 1e-11, "(-3,$ssz) level $i = $levels[$i]");
    }
}
cmp_ok(abs($ground - $expected_ground), '<', 1e-11, "absolute ground energy = $expected_ground");
done_testing();
