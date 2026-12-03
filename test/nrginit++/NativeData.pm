package NativeData;
use strict;
use warnings;
use Exporter 'import';
our @EXPORT_OK = qw(read_data tables);

sub read_data {
    open my $in, '<', 'data' or die "data: $!";
    local $/;
    return <$in>;
}

sub tables {
    my ($data, $marker, $count) = @_;
    my (undef, $suffix) = split /^$marker\n/m, $data, 2;
    return () if !defined $suffix;
    my @lines = split /\n/, $suffix;
    my @tables;
    for (1 .. $count) {
        my $length = shift(@lines) + 1;
        push @tables, [splice(@lines, 0, $length)];
    }
    return @tables;
}

1;
