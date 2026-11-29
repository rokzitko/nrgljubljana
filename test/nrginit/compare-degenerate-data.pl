#!/usr/bin/env perl
use strict;
use warnings;
use File::Temp qw(tempdir);
use FindBin qw($RealBin);
use POSIX qw(hypot isfinite);

# The real QSTZ and QSZTZ fixtures label each sector with three integers.
my $sector = qr/-?\d+ -?\d+ -?\d+/;
my $real = qr/[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][+-]?\d+)?/;

sub project_data {
    my ($path, $destination) = @_;
    open my $input, '<', $path or die "$path: $!\n";
    my @records = grep { length && !/^#/ } map { join ' ', split ' ' } <$input>;
    close $input or die "$path: $!\n";

    my $record = 0;
    my $read = sub {
        my ($pattern, $description) = @_;
        my $line = $records[$record++];
        die "$path: expected $description at record $record\n"
            unless defined($line) && $line =~ /\A(?:$pattern)\z/;
        return $line;
    };
    my $read_values = sub {
        my ($size) = @_;
        my @fields = split ' ', $read->(qr/$real(?: $real)*/, 'real values');
        die "$path: expected $size real values at record $record\n" if @fields != $size;
        for my $field (@fields) {
            my ($mantissa) = split /[Ee]/, $field;
            my $value = 0 + $field;
            die "$path: unrepresentable value $field at record $record\n"
                if !isfinite($value) || ($value == 0 && $mantissa =~ /[1-9]/);
        }
        return @fields;
    };

    open my $out, '>', $destination or die "$destination: $!\n";
    my $header = $read->(qr/\d+ \d+ \d+/, 'channel, site and sector counts');
    print {$out} "$header\n";
    my (undef, undef, $nsectors) = split ' ', $header;
    my %groups;
    for (1 .. $nsectors) {
        my $key = $read->($sector, 'sector');
        die "$path: duplicate sector $key at record $record\n" if exists $groups{$key};
        my $count = $read->(qr/[1-9]\d*/, 'positive energy count');
        my @energies = $read_values->($count);
        my (@sizes, $first);
        for my $energy (@energies) {
            if (!defined($first) || abs($energy - $first) > 1e-12) {
                $first = $energy;
                push @sizes, 0;
            }
            ++$sizes[-1];
        }
        $groups{$key} = \@sizes;
        print {$out} "$key\n$count\n@energies\n@sizes\n";
    }

    while (1) {
        my $label = $read->(qr/f \d+ \d+|e|[ds]\S+|z/, 'Wilson, ground-state, singlet, doublet or coefficient block');
        print {$out} "$label\n";
        last if $label eq 'z';
        if ($label eq 'e') {
            my ($energy) = $read_values->(1);
            print {$out} "$energy\n";
            next;
        }

        my $count = $read->(qr/\d+/, 'matrix block count');
        print {$out} "$count\n";
        for (1 .. $count) {
            my $pair = $read->(qr/$sector $sector/, 'bra and ket sectors');
            my ($bra, $ket) = $pair =~ /\A($sector) ($sector)\z/;
            my $row_groups = $groups{$bra} // die "$path: unknown bra sector $bra at record $record\n";
            my $col_groups = $groups{$ket} // die "$path: unknown ket sector $ket at record $record\n";
            my $width = 0;
            $width += $_ for @$col_groups;
            print {$out} "$pair\n";
            # Frobenius norms preserve the summed squared matrix elements under
            # independent rotations within the bra and ket eigenspaces.
            for my $height (@$row_groups) {
                my @norms = (0) x @$col_groups;
                for (1 .. $height) {
                    my @row = $read_values->($width);
                    my $col = 0;
                    for my $g (0 .. $#$col_groups) {
                        for (1 .. $col_groups->[$g]) {
                            $norms[$g] = hypot($norms[$g], $row[$col++]);
                        }
                    }
                }
                print {$out} join(' ', map { sprintf '%.17g', $_ } @norms), "\n";
            }
        }
    }
    print {$out} "$records[$_]\n" for $record .. $#records;
    close $out or die "$destination: $!\n";
}

@ARGV == 2 or die "Usage: $0 EXPECTED ACTUAL\n";
my $work = tempdir(CLEANUP => 1);
my @projected = ("$work/expected", "$work/actual");
print "Comparing seed energies and degenerate block norms in $ARGV[0] and $ARGV[1].\n";
for my $i (0 .. $#ARGV) {
    project_data($ARGV[$i], $projected[$i]);
}
my $status = system($^X, "$RealBin/../mycomp.pl", @projected);
exit(($status == -1 || ($status & 127)) ? 2 : $status >> 8);
