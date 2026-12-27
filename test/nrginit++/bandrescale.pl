#!/usr/bin/env perl
# bandrescale=D is the half bandwidth in the energy units of the calculation. Two checks for each kind of bath:
#
# 1. Multiplying every energy in the input by D and setting bandrescale=D changes only the unit of energy. The seed
#    energies in units of SCALE and the operator matrices are the same, and the ground-state energy, SCALE and all Wilson
#    coefficients are multiplied by D. The parameters given in units of the half bandwidth (bcsgap, globalB, globalh,
#    bulkh, a band=dmft expression) stay as they are.
# 2. The coefficients written by nrgchain include bandrescale. Importing them (band=manual) gives the seed and the chain
#    of the direct calculation, i.e. bandrescale is applied once.
#
# With a Mathematica kernel as the last argument, the same checks for the legacy nrginit.
use strict;
use warnings;
use File::Spec;
use File::Temp qw(tempdir);
use FindBin qw($Bin);
use Test::More;

my ($initializer, $adapt, $nrgchain, $instantiate) = map { File::Spec->rel2abs($_) } @ARGV[0 .. 3];
my $more_symmetries = $ARGV[4] // 1;
my $kernel = $ARGV[5];
my @initializer = $kernel ? (File::Spec->rel2abs("$Bin/../nrginit/run"), $kernel) : ($initializer);
my $workdir = tempdir(CLEANUP => 1);
chdir $workdir or die "$workdir: $!";

my $nmax = 6;
my @widths = $kernel ? (2.5) : (0.4, 2.5);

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

sub run_ok {
    my ($name, @command) = @_;
    my $status = system("'" . join("' '", @command) . "' > log 2>&1");
    is($status, 0, $name) or diag((split /\n/, read_file('log'))[-1]);
    return $status == 0;
}

sub near {
    my ($actual, $expected, $scale, $tolerance) = @_;
    return abs($actual - $expected) <= ($tolerance // 1e-12) * $scale;
}

# The first difference between two data files after division of the energies in actual by width, or an empty string.
# The sign of an eigenvector is arbitrary: operator matrix elements are compared by magnitude.
sub difference {
    my ($actual, $expected, $width, $tolerance) = @_;
    my @a = grep { !/^#(?! SCALE)/ } split /\n/, $actual;
    my @e = grep { !/^#(?! SCALE)/ } split /\n/, $expected;
    return 'different number of lines: ' . @a . ' and ' . @e if @a != @e;
    my ($unit, $table) = (1, 0);
    for my $i (0 .. $#a) {
        my @x = split ' ', $a[$i];
        my @y = split ' ', $e[$i];
        return "different number of fields: $a[$i] | $e[$i]" if @x != @y;
        if ($e[$i] =~ /^[zZ]$/) { $table = 1; }
        $unit = $e[$i] =~ /^# SCALE/ || $table || ($i > 0 && $e[$i - 1] eq 'e') ? $width : 1;
        for my $j (0 .. $#x) {
            next if $x[$j] eq $y[$j] && ($unit == 1 || $y[$j] !~ /\d/ || $y[$j] == 0);
            if ($x[$j] !~ /^[-+.\d(]/ || $y[$j] !~ /^[-+.\d(]/) { return "$a[$i] | $e[$i]"; }
            next if $table && @y == 1 && $y[$j] eq "$nmax" && $x[$j] eq $y[$j]; # length of a table
            my ($u, $v) = ($x[$j] / $unit, $y[$j]);
            ($u, $v) = (abs $u, abs $v) if $unit == 1;
            return "$a[$i] | $e[$i]" if !near($u, $v, 1 + abs($v), $tolerance);
        }
    }
    return '';
}

sub scaled { my ($factor, @values) = @_; return map { sprintf '%.17g', $factor * $_ } @values; }

sub write_table { my ($name, $factor, @values) = @_; write_file($name, join('', map { "$_\n" } scaled($factor, @values))); }

# settings: independent of the unit. energies and extra: multiplied by the half bandwidth. files: writes other inputs.
sub parameters {
    my ($case, $width) = @_;
    my $section = sub { my ($values) = @_; return join '', map { "$_=" . (scaled($width, $values->{$_}))[0] . "\n" } sort keys %$values; };
    my $model = $case->{settings} =~ /^model=/m ? '' : "model=SIAM\n";
    return "[param]\n${model}Lambda=2.5\nz=0.7\nNmax=$nmax\nbandrescale=$width\n$case->{settings}\n"
        . "[extra]\n" . $section->({%{$case->{energies} // {}}, %{$case->{extra} // {}}}) . ($case->{sections} // '');
}

my $siam = {U => 0.3, delta => -0.07, Gamma => 0.05};
my @xi = map { 0.5 * 2.5**(-$_ / 2) * (1 + 0.1 * cos($_)) } 0 .. $nmax;
my @zeta = map { 0.04 * 2.5**(-$_ / 2) * sin($_ + 1) } 0 .. $nmax;
my $wilson = sub {
    my ($width, @suffixes) = @_;
    for my $n (0 .. $#suffixes) {
        write_table("theta$suffixes[$n].dat", $width, 1.7 + 0.2 * $n);
        write_table("xi$suffixes[$n].dat", $width * (1 + 0.1 * $n), @xi);
        write_table("zeta$suffixes[$n].dat", $width * (1 - 0.3 * $n), @zeta);
    }
};
my $tabulated = sub {
    my ($width) = @_;
    my @density = ([-1, 0.02], [-0.3, 0.05], [0.2, 0.03], [1, 0.06]);
    write_file('Delta.dat', join('', map { join(' ', scaled($width, @$_)) . "\n" } @density));
    run_ok("adapt P, D=$width", $adapt, 'P');
    run_ok("adapt N, D=$width", $adapt, 'N');
};
my $asymode = "band=asymode\ndos=Delta.dat\nsolpath=.\ndiscretization=Z\ntri=old";

my @cases = (
    ['flat, Z', {settings => "symtype=QS\ndiscretization=Z\nops=A_d n_d", energies => $siam}],
    ['flat, Y, two seed sites', {settings => "symtype=QS\ndiscretization=Y\nNinit=1\nops=A_d n_d", energies => $siam}],
    ['flat with the star written for the solver', {settings => "symtype=QS\ndiscretization=Z\ntri=none", energies => $siam}],
    ['impurity and bath fields', {settings => "symtype=QSZ\nvariant=MAGFIELD\npolarized=true\nglobalB=0.11\ndiscretization=Z",
                                  energies => $siam, extra => {B => 0.02}}],
    ['shifted flat band', {settings => "symtype=QSZ\npolarized=true\nband=flat_with_bulk_field\nbulkh=0.2\ndiscretization=Z", energies => $siam}],
    ['cosine band', {settings => "symtype=QS\nband=cosine\ndiscretization=Y", energies => $siam}],
    ['dmft expression', {settings => "symtype=QS\nband=dmft\ndiscretization=Y", energies => $siam, sections => "[dmft]\ngamma=1+eps/2\n"}],
    ['Kondo exchange', {settings => "symtype=QS\nmodel=KONDO\ndiscretization=Y", extra => {Jkondo => 0.2, B => 0}, sections => "spin=1/2\n"}],
    # Local models name the width of a channel with gammaPolch1, gammaPolch2, gammaPolch3.
    ['Gamma1 and Gamma2 of a local model', {settings => "symtype=QS\nmodel=model.m\ndiscretization=Y", energies => $siam,
        extra => {Gamma1 => 0.03, Gamma2 => 0.08}, files => sub { write_file('model.m',
            "def2ch[1];\nH = H0 + H1 + gammaPolch1 hop[f[0], d[]] + gammaPolch2 hop[f[1], d[]];\n"); }}],
    # The terms with v1, v2, v3 lift the degeneracy of the channels, which would leave the seed eigenvectors undetermined.
    ['Gamma1, Gamma2 and Gamma3 of a local model', {settings => "symtype=QS\nmodel=model.m\ndiscretization=Y", energies => $siam,
        extra => {Gamma1 => 0.03, Gamma2 => 0.08, Gamma3 => 0.02, v1 => 0.05, v2 => -0.09, v3 => 0.17}, files => sub { write_file('model.m',
            "def3ch[1];\nH = H0 + H1 + gammaPolch1 hop[f[0], d[]] + gammaPolch2 hop[f[1], d[]] + gammaPolch3 hop[f[2], d[]] +\n"
            . "  v1 number[f[0]] + v2 number[f[1]] + v3 number[f[2]] + v1 spinspin[f[0], f[1]] + v2 spinspin[f[1], f[2]];\n"); }}],
    ['tabulated density', {settings => "symtype=QS\n$asymode", energies => {U => 0.3, delta => -0.07}, files => $tabulated}],
    ['manual chain', {settings => "symtype=QS\nband=manual\ntri=manual\ndiscretization=Z", energies => $siam, files => sub { $wilson->($_[0], ''); }}],
    ['manual hoppings of a flat band', {settings => "symtype=QS\nband=flat\ntri=manual\ndiscretization=Z", energies => $siam,
        files => sub { $wilson->($_[0], ''); }}],
    ['manual polarized chain in a field', {settings => "symtype=QSZ\npolarized=true\nglobalB=0.11\nband=manual\ntri=manual\ndiscretization=Z",
        energies => $siam, files => sub { $wilson->($_[0], 1, 2); }}],
    ['manual rungs', {settings => "symtype=QS\nmodel=model.m\nrungs=true\nband=manual\ntri=manual\ndiscretization=Z", energies => $siam, files => sub {
        my ($width) = @_;
        $wilson->($width, 1, 2);
        for my $n (1, 2) { write_table("xiR$n.dat", 0.2 * $width, @xi); write_table("zetaR$n.dat", 0.5 * $width, @zeta); }
        write_file('model.m', "def2ch[1];\nH = H0 + H1 + Hc;\n"); }}],
);
if ($more_symmetries) {
    push @cases,
        ['constant gap', {settings => "symtype=SPSU2\nbcsgap=0.03\ndiscretization=Z\nops=A_d", energies => $siam}],
        ['bath field with pairing', {settings => "symtype=SPU1\npolarized=true\nglobalh=0.05\nbcsgap=0.03\ndiscretization=Z", energies => $siam}],
        ['manual pairing tables', {settings => "symtype=SPSU2\nband=manual\ntri=manual_nambu_new\ndiscretization=Z", energies => $siam, files => sub {
            my ($width) = @_;
            $wilson->($width, '');
            write_table('scdelta.dat', 0.3 * $width, @xi);
            write_table('sckappa.dat', 0.1 * $width, @xi); }}];
}

for my $entry (@cases) {
    my ($name, $case) = @$entry;
    my %data;
    for my $width (1, @widths) {
        my $directory = File::Spec->catdir($workdir, ($name =~ s/\W+/_/gr) . "_$width");
        mkdir $directory or die "$directory: $!";
        chdir $directory or die "$directory: $!";
        write_file('param', parameters($case, $width));
        $case->{files}->($width) if $case->{files};
        run_ok("$name, D=$width", @initializer) or last;
        $data{$width} = read_file('data');
        is(difference($data{$width}, $data{1}, $width), '', "$name: D=$width changes only the unit of energy") if $width != 1;
    }
    isnt($data{1}, '', "$name produced data");
}

# Templates: instantiate evaluates the same coefficients. For the templates of the legacy nrginit it takes the hybridization
# from the tabulated density only. nrginit++ writes templates for a tabulated density only with GENERATE_TEMPLATE_ALL and a
# localized spin.
my @templates = $kernel ? (
    # The tables of the template route are normalized to the weight of the retained shells, 1 - O(Lambda^(-mMAX)).
    ['template with a tabulated density', {settings => "symtype=QS\nmodel=model.m\nmMAX=28\n$asymode", energies => {U => 0.3, delta => -0.07},
        tolerance => 1e-10, files => sub {
            $tabulated->($_[0]);
            write_file('model.m', "def1ch[1];\nH = H0 + H1 + gammaPolCh[1] hop[f[0], d[]];\n"); }}],
) : (
    ['template of a flat band', {settings => "symtype=QS\ndiscretization=Y\ntri=old\nops=A_d", energies => $siam}],
    ['template with Gamma1 and Gamma2', {settings => "symtype=QS\nmodel=model.m\ndiscretization=Y\ntri=old", energies => $siam,
        extra => {Gamma1 => 0.03, Gamma2 => 0.08}, files => sub { write_file('model.m',
            "def2ch[1];\nH = H0 + H1 + gammaPolch1 hop[f[0], d[]] + gammaPolch2 hop[f[1], d[]];\n"); }}],
    ['template with Gamma1, Gamma2 and Gamma3', {settings => "symtype=QS\nmodel=model.m\ndiscretization=Y\ntri=old", energies => $siam,
        extra => {Gamma1 => 0.03, Gamma2 => 0.08, Gamma3 => 0.02}, files => sub { write_file('model.m',
            "def3ch[1];\nH = H0 + H1 + gammaPolch1 hop[f[0], d[]] + gammaPolch2 hop[f[1], d[]] + gammaPolch3 hop[f[2], d[]];\n"); }}],
    ['template with a manual chain', {settings => "symtype=QS\nband=manual\ntri=manual\ndiscretization=Z", energies => $siam,
        files => sub { $wilson->($_[0], ''); }}],
);
for my $entry (@templates) {
    my ($name, $case) = @$entry;
    for my $width (1, @widths) {
        my $directory = File::Spec->catdir($workdir, ($name =~ s/\W+/_/gr) . "_$width");
        mkdir $directory or die "$directory: $!";
        chdir $directory or die "$directory: $!";
        my $param = parameters($case, $width);
        write_file('param', $param);
        $case->{files}->($width) if $case->{files};
        run_ok("$name, direct generation, D=$width", @initializer);
        my $direct = read_file('data');
        unlink 'data' or die "data: $!";
        mkdir 'template' or die "template: $!";
        chdir 'template' or die "template: $!";
        write_file('param', $param =~ s/^\[param\]\n/[param]\noptions=GENERATE_TEMPLATE\n/r);
        $case->{files}->($width) if $case->{files};
        run_ok("$name, generation, D=$width", @initializer);
        chdir $directory or die "$directory: $!";
        run_ok("$name, instantiation, D=$width", $instantiate) or next;
        # Degenerate seed vectors may be rotated: compare the numbers that do not depend on the basis.
        my $invariant = sub {
            my ($data) = @_;
            my ($ground) = $data =~ /^e\n(\S+)/m;
            my (undef, $tables) = split /^z\n/m, $data, 2;
            return split ' ', "$ground $tables";
        };
        my @a = $invariant->(read_file('data'));
        my @e = $invariant->($direct);
        ok(@a == @e && !(grep { !near($a[$_], $e[$_], $width, $case->{tolerance}) } 0 .. $#a), "$name: ground-state energy and chain of the direct seed, D=$width");
    }
}

# nrgchain writes theta, xi and zeta in the units of the calculation.
for my $width (1, @widths) {
    my $directory = File::Spec->catdir($workdir, "import_$width");
    mkdir $directory or die "$directory: $!";
    chdir $directory or die "$directory: $!";
    my $case = {settings => "symtype=QS\nops=A_d n_d\nmMAX=28\n$asymode", energies => {U => 0.3, delta => -0.07}};
    write_file('param', parameters($case, $width));
    $tabulated->($width);
    run_ok("direct tabulated density, D=$width", @initializer);
    my $direct = read_file('data');
    run_ok("nrgchain, D=$width", $nrgchain);
    # Gamma multiplies the imported weight. The tabulated density is the hybridization function itself.
    $case = {settings => "symtype=QS\nops=A_d n_d\nband=manual\ntri=manual\ndiscretization=Z", energies => {U => 0.3, delta => -0.07},
        sections => "Gamma=1\n"};
    write_file('param', parameters($case, $width));
    run_ok("import of the nrgchain tables, D=$width", @initializer);
    # nrgchain normalizes the chain to the weight of the retained shells, 1 - O(Lambda^(-mMAX)).
    is(difference(read_file('data'), $direct, 1, 1e-10), '', "the imported chain reproduces direct generation, D=$width");
}
chdir File::Spec->rootdir();
done_testing();
