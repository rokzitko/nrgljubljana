package NativeData;
use strict;
use warnings;
use Exporter 'import';
our @EXPORT_OK = qw(join_sections read_data tables);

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

# A section may occur only once in param: append the entries of a repeated section to the first one.
sub join_sections {
    my ($text) = @_;
    my (@order, %entries);
    my $section = '';
    for (split /\n/, $text) {
        if (/^\[\w+\]$/) { $section = $_; push @order, $section if !$entries{$section}; $entries{$section} //= ''; }
        else { $entries{$section} .= "$_\n"; }
    }
    return ($entries{''} // '') . join '', map { "$_\n$entries{$_}" } @order;
}

1;
