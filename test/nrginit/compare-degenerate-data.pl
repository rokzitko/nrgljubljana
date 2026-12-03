#!/usr/bin/env perl
use strict;
use warnings;
use File::Temp qw(tempdir);
use FindBin qw($RealBin);
use Getopt::Long qw(GetOptions);
use POSIX qw(hypot isfinite);

my $sector_fields = 3;
my $eigenspace_width = 1e-12;
GetOptions('sector-fields=i' => \$sector_fields, 'eigenspace-width=f' => \$eigenspace_width)
    && @ARGV == 2 && $sector_fields >= 1 && $sector_fields <= 3 && isfinite($eigenspace_width) && $eigenspace_width >= 0
    or die "Usage: $0 [--sector-fields 1|2|3] [--eigenspace-width WIDTH] EXPECTED ACTUAL\n";
my $remaining_fields = $sector_fields - 1;
my $sector = qr/-?\d+(?: -?\d+){$remaining_fields}/;
my $real = qr/[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][+-]?\d+)?/;
my $zero = qr/[+-]?(?:0+(?:\.0*)?|\.0+)(?:[Ee][+-]?\d+)?/;
my $matrix_entry = qr/(?:$real|\($real,$real\))/;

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
        my ($size, $matrix) = @_;
        my $entry = $matrix ? $matrix_entry : $real;
        my @fields = split ' ', $read->(qr/$entry(?: $entry)*/, $matrix ? 'matrix entries' : 'real values');
        die "$path: expected $size values at record $record\n" if @fields != $size;
        for my $field (@fields) {
            my @parts = $field =~ /\A\(($real),($real)\)\z/ ? ($1, $2) : ($field);
            for my $part (@parts) {
                my ($mantissa) = split /[Ee]/, $part;
                my $value = 0 + $part;
                die "$path: unrepresentable value $field at record $record\n"
                    if !isfinite($value) || ($value == 0 && $mantissa =~ /[1-9]/);
            }
            $field = hypot($parts[0], $parts[1]) if @parts == 2;
        }
        return @fields;
    };

    open my $out, '>', $destination or die "$destination: $!\n";
    my $header = $read->(qr/\d+ \d+ \d+/, 'channel, site and sector counts');
    print {$out} "$header\n";
    my (undef, undef, $nsectors) = split ' ', $header;
    my (%groups, %energies_by_sector);
    for (1 .. $nsectors) {
        my $key = $read->($sector, 'sector');
        die "$path: duplicate sector $key at record $record\n" if exists $groups{$key};
        my $count = $read->(qr/[1-9]\d*/, 'positive energy count');
        my @energies = $read_values->($count);
        my (@sizes, $first);
        for my $energy (@energies) {
            if (!defined($first) || abs($energy - $first) > $eigenspace_width) {
                $first = $energy;
                push @sizes, 0;
            }
            ++$sizes[-1];
        }
        $groups{$key} = \@sizes;
        $energies_by_sector{$key} = "$key\n$count\n@energies\n@sizes\n";
    }
    print {$out} $energies_by_sector{$_} for sort keys %energies_by_sector;

    my %observables;
    while (1) {
        my $label = $read->(qr/f \d+ \d+|e|[dsgtoq]\S+|z/, 'Wilson, ground-state, observable or coefficient block');
        last if $label eq 'z';
        if ($label eq 'e') {
            my ($energy) = $read_values->(1);
            print {$out} "$label\n$energy\n";
            next;
        }

        my $count = $read->(qr/\d+/, 'matrix block count');
        my %matrices;
        for (1 .. $count) {
            my $pair = $read->(qr/$sector $sector/, 'bra and ket sectors');
            die "$path: duplicate sector pair $pair for $label at record $record\n" if exists $matrices{$pair};
            my ($bra, $ket) = $pair =~ /\A($sector) ($sector)\z/;
            my $row_groups = $groups{$bra} // die "$path: unknown bra sector $bra at record $record\n";
            my $col_groups = $groups{$ket} // die "$path: unknown ket sector $ket at record $record\n";
            my $width = 0;
            $width += $_ for @$col_groups;
            my $matrix = "$pair\n";
            # Frobenius norms preserve the summed squared matrix elements under
            # independent rotations within the bra and ket eigenspaces.
            for my $height (@$row_groups) {
                my @norms = (0) x @$col_groups;
                for (1 .. $height) {
                    my @row = $read_values->($width, 1);
                    my $col = 0;
                    for my $g (0 .. $#$col_groups) {
                        for (1 .. $col_groups->[$g]) {
                            $norms[$g] = hypot($norms[$g], $row[$col++]);
                        }
                    }
                }
                $matrix .= join(' ', map { sprintf '%.17g', $_ } @norms) . "\n";
            }
            $matrices{$pair} = $matrix;
        }
        my $block = "$label\n$count\n" . join('', @matrices{sort keys %matrices});
        if ($label =~ /^f /) {
            print {$out} $block;
        } else {
            die "$path: duplicate observable $label at record $record\n" if exists $observables{$label};
            $observables{$label} = $block;
        }
    }
    print {$out} $observables{$_} for sort keys %observables;
    print {$out} "z\n";
    my $pairing = 0;
    my $coefficients_left = 0;
    for (my $i = $record; $i <= $#records; ++$i) {
        my $line = $records[$i];
        if ($line =~ /\A[A-Z]\z/) {
            $pairing = $line eq 'Z';
            $coefficients_left = 0;
        } elsif ($pairing && $coefficients_left) {
            # A purely real pairing coefficient can be stored in either number format.
            $line =~ s/\A\(($real),$zero\)\z/$1/;
            --$coefficients_left;
        } elsif ($pairing && $line =~ /\A\d+\z/) {
            $coefficients_left = $line + 1;
        }
        print {$out} "$line\n";
    }
    close $out or die "$destination: $!\n";
}

my $work = tempdir(CLEANUP => 1);
my @projected = ("$work/expected", "$work/actual");
print "Comparing seed energies and degenerate block norms in $ARGV[0] and $ARGV[1].\n";
for my $i (0 .. $#ARGV) {
    project_data($ARGV[$i], $projected[$i]);
}
my $status = system($^X, "$RealBin/../mycomp.pl", @projected);
exit(($status == -1 || ($status & 127)) ? 2 : $status >> 8);
