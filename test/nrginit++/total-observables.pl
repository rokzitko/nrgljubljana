#!/usr/bin/env perl
# The built-in totals ntotUP, ntotDO, their squares, SZtot, Ixtot, Iptot and Imtot include every impurity orbital: they
# have the matrix elements of the explicit sums over d, a, b (and the Wilson orbital) defined in modeloperators.m.
use strict;
use warnings;
use File::Spec;
use File::Temp qw(tempdir);
use Test::More;

my $initializer = File::Spec->rel2abs($ARGV[0]);
my $more_symmetries = $ARGV[1] // 1;
my $workdir = tempdir(CLEANUP => 1);
chdir $workdir or die "$workdir: $!";

sub write_file {
    my ($name, $text) = @_;
    open my $out, '>', $name or die "$name: $!";
    print {$out} $text;
    close $out or die "$name: $!";
}

sub read_file {
    my ($name) = @_;
    open my $in, '<', $name or die "$name: $!";
    local $/;
    return <$in>;
}

# The matrix elements of one operator: the text after its name up to the next name (a letter in the first column).
sub block {
    my ($data, $name) = @_;
    return $data =~ /^[a-z]\Q$name\E\n(.*?)(?=^[a-zA-Z#])/ms ? $1 : undef;
}

sub agree {
    my ($actual, $expected) = @_;
    my @a = split ' ', $actual;
    my @e = split ' ', $expected;
    return @a == @e && !grep { abs($a[$_] - $e[$_]) > 1e-12 } 0 .. $#a;
}

my @orbitals = qw(d a b);
for my $count (1 .. 3) {
    my @used = @orbitals[0 .. $count - 1];
    my $sum = sub { my ($term) = @_; return join ' + ', map { $term =~ s/X/$_\[\]/gr } @used; };
    # Different level energies: the orbitals are not equivalent.
    my $hamiltonian = "def1ch[$count];\nH = H0 + Hc + " . join(' + ', map { "(" . ($_ + 1) . "/10) number[$used[$_]\[\]]" } 0 .. $#used)
        . join('', map { " + 1/5 hop[$used[$_ - 1]\[\], $used[$_]\[\]]" } 1 .. $#used) . ";\n";
    my %references = (
        QSZ => {
            ntotUP => ['mtSingletOp', $sum->('number[X, UP]')],
            ntotDO => ['mtSingletOp', $sum->('number[X, DO]')],
            'ntotUP^2' => ['mtSingletOp', 'pow[' . $sum->('number[X, UP]') . ', 2]'],
            'ntotDO^2' => ['mtSingletOp', 'pow[' . $sum->('number[X, DO]') . ', 2]'],
            SZtot => ['mtGlobalOp', $sum->('spinz[X]') . ' + spinz[f[0]]'],
        });
    if ($more_symmetries) {
        my $plus = $sum->('isospinplus[X, nnop[X]]') . ' + isospinplus[f[0], nnop[f[0]]]';
        $references{SPSU2} = {
            Iptot => ['mtGlobalOp', $plus],
            Imtot => ['mtGlobalOp', "conj[$plus]"],
            Ixtot => ['mtGlobalOp', "($plus + conj[$plus])/2"],
        };
    }
    for my $symtype (sort keys %references) {
        my $operators = $references{$symtype};
        my @names = sort keys %$operators;
        my %alias = map { $names[$_] => "reference$_" } 0 .. $#names;
        my $gap = $symtype eq 'SPSU2' ? "bcsgap=0\n" : '';
        write_file('param', "[extra]\nGamma=0.1\n[param]\nsymtype=$symtype\n${gap}model=model.m\nLambda=2\nNmax=2\nops=" . join(' ', @names, values %alias) . "\n");
        write_file('model.m', $hamiltonian);
        write_file('modeloperators.m', join('', map { "$operators->{$_}[0]\[\"$alias{$_}\", $operators->{$_}[1]];\n" } @names));
        is(system("'$initializer' > log 2>&1"), 0, "$symtype seed with $count orbitals") or do { diag((split /\n/, read_file('log'))[-1]); next; };
        my $data = read_file('data');
        for my $name (@names) {
            my ($actual, $expected) = map { block($data, $_) } $name, $alias{$name};
            ok(defined $actual && defined $expected && $expected =~ /[1-9]/ && agree($actual, $expected),
               "$symtype $name sums over $count orbitals");
        }
    }
}
chdir File::Spec->rootdir();
done_testing();
