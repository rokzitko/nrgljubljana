#!/usr/bin/env perl
# Operators defined in modeloperators.m and the parts of the Hamiltonian: normalization of spin triplets, messages about
# definitions that do not fit the symmetry type, Himp and Hhyb, and settings of [extra] that nothing reads.
use strict;
use warnings;
use File::Spec;
use File::Temp qw(tempdir);
use Test::More;

my ($initializer, $nrg) = map { File::Spec->rel2abs($_) } @ARGV[0, 1];
my ($more_symmetries, $all_symmetries) = map { $_ // 1 } @ARGV[2, 3];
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

sub run {
    my ($program) = @_;
    my $status = system("'$program' > log 2>&1");
    return ($status, read_file('log'));
}

sub initialize {
    my ($title, $param, %files) = @_;
    unlink 'model.m', 'modeloperators.m', 'data';
    write_file('param', $param);
    write_file($_, $files{$_}) for keys %files;
    my ($status, $log) = run($initializer);
    is($status, 0, "$title: accepted") or diag($log);
    return ($log, $status == 0 ? read_file('data') : '');
}

sub refuse {
    my ($title, $param, $expected, %files) = @_;
    unlink 'model.m', 'modeloperators.m', 'data';
    write_file('param', $param);
    write_file($_, $files{$_}) for keys %files;
    my ($status, $log) = run($initializer);
    isnt($status, 0, "$title: refused");
    like($log, $expected, "$title: message");
}

# The matrix elements of one operator: the text after its name up to the next name (a letter in the first column).
sub block {
    my ($data, $name) = @_;
    return $data =~ /^[a-z]\Q$name\E\n(.*?)(?=^[a-zA-Z#])/ms ? $1 : undef;
}

# One column of a file with numbers, or the only row of values below a header.
sub column {
    my ($file, $index) = @_;
    return map { (split)[$index] } grep { !/^#/ && /\S/ } split /\n/, read_file($file);
}

sub agree {
    my ($title, $tolerance, $actual, $expected) = @_;
    my $ok = @$actual && @$actual == @$expected && !grep { abs($actual->[$_] - $expected->[$_]) > $tolerance * (1 + abs($expected->[$_])) } 0 .. $#$actual;
    ok($ok, $title) or diag("@$actual\nexpected\n@$expected");
}

# Triplets. Without field, the correlators do not depend on how much of the spin symmetry is used.
my $siam = "model=SIAM\nLambda=3\nNmax=3\nkeep=2000\nT=0.05\nfdm=true\nfdmmats=true\nmats=3\n[extra]\nU=0.6\nGamma=0.05\ndelta=0.1\n";
my @triplet;
for my $symtype ('QS', 'QSZ', $more_symmetries ? qw(SPSU2 SPU1) : ()) {
    my $gap = $symtype =~ /^SP/ ? "bcsgap=0\n" : '';
    initialize("triplet in $symtype", "[param]\nsymtype=$symtype\n${gap}ops=Sloc\nspect=Sloc-Sloc\n$siam", 'modeloperators.m' => "mtTripletOp[\"Sloc\", d[]];\n");
    is((run($nrg))[0], 0, "triplet in $symtype: calculation") or next;
    my @spectrum = column('spin_FDMmats_dens_Sloc-Sloc.dat', 1);
    @triplet = @spectrum if $symtype eq 'QS';
    agree("$symtype: spin correlator of QS", 1e-7, \@spectrum, \@triplet);
}
initialize('built-in triplet', "[param]\nsymtype=QS\nops=sigma_d\nspect=sigma_d-sigma_d\n$siam");
is((run($nrg))[0], 0, 'built-in triplet: calculation');
agree('the built-in sigma_d has the same normalization', 1e-9, [column('spin_FDMmats_dens_sigma_d-sigma_d.dat', 1)], \@triplet);

# Parts of a singlet that connect different subspaces are not written to data.
my $qsz = "[param]\nsymtype=QSZ\nmodel=SIAM\nLambda=2\nNmax=2\nops=X1\n[extra]\nU=0.5\nGamma=0.1\ndelta=0\n";
my ($log) = initialize('diagonal singlet', $qsz, 'modeloperators.m' => "mtSingletOp[\"X1\", number[d[]] + spinz[d[]]];\n");
unlike($log, qr/WARNING/, 'diagonal singlet: no warning');
($log) = initialize('singlet with a transverse part', $qsz, 'modeloperators.m' => "mtSingletOp[\"X1\", spinz[d[]] + spinx[d[]]];\n");
like($log, qr/WARNING: Operator X1 has a part that connects states with different quantum numbers of symtype=QSZ/, 'reports the dropped part');
($log) = initialize('transverse singlet', $qsz, 'modeloperators.m' => "mtSingletOp[\"X1\", spinx[d[]]];\n");
like($log, qr/WARNING: Operator X1 only connects states with different quantum numbers/, 'reports the empty operator');

# A definition in modeloperators.m replaces the built-in operator.
my $doubled = $qsz =~ s/ops=X1/ops=n_d X1/r;
($log, my $data) = initialize('built-in name', $doubled, 'modeloperators.m' => "mtSingletOp[\"n_d\", 2 number[d[]]];\nmtSingletOp[\"X1\", 2 number[d[]]];\n");
like($log, qr/The definition of n_d in modeloperators\.m replaces the built-in operator n_d\./, 'reports the replacement');
is(block($data, 'n_d'), block($data, 'X1'), 'the definition in modeloperators.m is used');
is(scalar(() = $data =~ /^sn_d$/mg), 1, 'the operator is written once');
refuse('two definitions', $qsz, qr/Operator X1 is defined twice in modeloperators\.m/, 'modeloperators.m' => "mtSingletOp[\"X1\", number[d[]]];\nmtSingletOp[\"X1\", spinz[d[]]];\n");

# Charge operators are not isospin scalars.
if ($more_symmetries) {
    my $iso = "[param]\nsymtype=ISO\nmodel=SIAM\nLambda=2\nNmax=2\nops=OPS\n[extra]\nU=0.5\nGamma=0.1\ndelta=0\n";
    for my $name (qw(n_d q_d n_f n_d^2)) {
        refuse("$name in ISO", $iso =~ s/OPS/$name/r, qr/Operator \Q$name\E does not conserve .* symtype=ISO\. Charge operators are components of the isospin/);
    }
    initialize('isospin scalars', $iso =~ s/OPS/q_d^2 q_f^2 Himp/r);
}

# Himp and Hhyb of models with several impurity terms or with impurity spins.
my %models = (
    KONDO => ["symtype=QSZ\nmodel=KONDO\n", "spin=1\nJkondo=0.2\nB=0.1\n"],
    SIDE => ["symtype=QS\nmodel=SIDE\n", "U=0.6\ndelta=0.1\nt=0.2\nGamma=0.05\n"],
);
{
    my $common = "Lambda=2\nNmax=1\nops=Himp Hhyb\n";
    (undef, my $kondo) = initialize('KONDO', "[param]\n$models{KONDO}[0]$common\[extra]\n$models{KONDO}[1]");
    my @himp = split ' ', block($kondo, 'Himp');
    ok((grep { abs(abs($_) - 0.1) < 1e-12 } @himp), 'KONDO: Himp contains the field');
    my @hhyb = split ' ', block($kondo, 'Hhyb');
    ok((grep { /\./ && abs($_) > 1e-3 && abs($_) < 0.3 } @hhyb), 'KONDO: Hhyb contains the exchange');
    # The built-in model has the parts of an explicit definition.
    (undef, my $side) = initialize('SIDE', "[param]\nsymtype=QS\nmodel=model.m\n$common\[extra]\n$models{SIDE}[1]",
        'model.m' => "def1ch[2];\nH = H0 + H1 + Hc + Ha + t hop[d[], a[]];\nHimp = H1 + Ha + t hop[d[], a[]];\n");
    (undef, my $builtin) = initialize('SIDE, built-in', "[param]\n$models{SIDE}[0]$common\[extra]\n$models{SIDE}[1]");
    for my $name (qw(Himp Hhyb)) { is(block($builtin, $name), block($side, $name), "SIDE: $name of the built-in model"); }
}

# In every built-in model Himp and Hhyb add up to H without the band. The difference consists of rounding errors, which must
# not be reported as an operator that breaks the symmetry. With an even flat band H0 vanishes in the seed.
{
    my $spin2 = "spin1=1/2\nJkondo1=0.3\nJkondo1ch2=0.1\ng1=2\nB=0.1\nBx=0.2\nan1x=0.1\nan1y=0.2\nan1z=0.3\n";
    my @cases = (
        ['QS', 'SIAM', '', "U=1\ndelta=0.1\n"],
        ['QSZ', 'SIAM', 'MAGFIELD', "U=1\ndelta=0.1\nB=0.3\n"],
        ['QS', 'SIAM', 'KONDO', "Jkondo=0.3\n"],
        ['QS', 'ONE', 'SIAM', "U=1\ndelta=0.1\n"],
        ['QS', 'ONE', 'KONDO', "Jkondo1=0.3\nJkondo2=0.2\n"],
        ['QS', '3CH1', 'KONDO', "Jkondo1=0.3\nJkondo2=0.2\nJkondo3=0.1\n"],
        ['QSZ', 'KONDO', 'ANISONEW', "spin=1\nJkondo=0.3\nB=0.2\nanD=0.4\nanE=0\n"],
        ['QSZ', 'KONDO2CH', '', "spin=1\nJkondo1=0.3\nJkondo2=0.2\nB=0.2\n"],
        ['U1', 'ONEKONDO2CH', 'FULL', $spin2],
        ['QSZ', 'TWOKONDO', '', "spin1=1\nspin2=1/2\nJkondo1=0.3\nJkondo2=0.2\nB=0.1\n"],
        ['U1', 'TWOKONDO2CH', 'FULL', "${spin2}spin2=1/2\nJkondo2=0.2\nJkondo2ch2=0.15\nJspin=0.25\nJ12=0.25\ng2=1\nan2x=0.1\nan2y=0.2\nan2z=0.3\n"],
        ['QSZ', 'SIDE', 'MAGFIELD', "U=1\ndelta=0.1\nt=0.3\nB=0.2\n"],
        ['QS', 'SU4', '', "U=1\ndelta=0.1\nBorb=0.2\nB=0\nphi=1\n"],
        ['SL3', 'SL3', '', "eps1=-0.3\neps2=-0.2\neps3=0.1\nV=0.4\n"],
    );
    for (@cases) {
        my ($symtype, $model, $variant, $extra) = @$_;
        next if !$all_symmetries && $symtype !~ /^(QS|QSZ)$/;
        my $title = "$model $variant";
        (undef, my $data) = initialize($title, "[param]\nsymtype=$symtype\nmodel=$model\n" . ($variant && "variant=$variant\n")
            . "Lambda=2\nNmax=1\ndiscretization=Y\nz=0.8\nbandrescale=2\nops=Hhyb rest\n[extra]\nGamma=0.1\n$extra",
            'modeloperators.m' => "mtSingletOp[\"rest\", (H - H0 - Himp - Hhyb) /. params];\n");
        my $largest = sub { my $max = 0; for (grep { /\./ || /e/ } split ' ', block($data, $_[0]) // '') { $max = abs($_) if abs($_) > $max; } $max };
        ok($largest->('Hhyb') > 0.01 && $largest->('rest') < 1e-13, "$title: H = H0 + Himp + Hhyb")
            or diag($largest->('Hhyb') . ' ' . $largest->('rest'));
    }
}

# In SU2 and DBLSU2 each spin component is a separate operator, so that an orbital alone does not define a doublet.
if ($all_symmetries) {
    my $su2 = "[param]\nsymtype=SU2\nmodel=SIAM\nLambda=2\nNmax=1\nops=X_u A_d_u\n[extra]\nU=0.5\ndelta=0\nGamma=0.1\n";
    my $partners = "mtDoubletOp[\"X_u\", {d[CR,UP], (-1)^nnop[d[]] d[AN,DO]}];\n";
    ($log) = initialize('orbital in SU2', $su2 =~ s/X_u/X/r, 'modeloperators.m' => "mtDoubletOp[\"X\", d[]];\n");
    like($log, qr/WARNING: mtDoubletOp\["X", \.\.\.\] with an orbital gives wrong matrix elements in symtype=SU2/, 'warns about the orbital');
    ($log, my $components) = initialize('isospin partners in SU2', $su2, 'modeloperators.m' => $partners);
    unlike($log, qr/WARNING/, 'isospin partners: no warning');
    agree('the partners give the built-in operator', 1e-13, map { [split ' ', block($components, $_)] } 'X_u', 'A_d_u');
    ($log) = initialize('orbital in QS', $su2 =~ s/X_u A_d_u/X/r =~ s/SU2/QS/r, 'modeloperators.m' => "mtDoubletOp[\"X\", d[]];\n");
    unlike($log, qr/WARNING/, 'an orbital in QS: no warning');
}

# nrg reports the operators in the requested spectra that have no nonzero matrix element. Here specs was added after data
# had been generated, so that nrginit++ could not report them.
{
    my $kondo = "[param]\nsymtype=QSZ\nmodel=KONDO\nLambda=3\nNmax=4\nkeep=200\nT=0.05\nfdm=true\nbroaden=false\nops=SX SZ\n[extra]\nspin=1/2\nJkondo=0.3\nB=0\n";
    ($log) = initialize('SX in QSZ', $kondo);
    my $solve = sub {
        write_file('param', $kondo =~ s/ops=/$_[0]\nops=/r);
        my ($status, $text) = run($nrg);
        is($status, 0, "nrg with $_[0]") or diag($text);
        return grep { /WARNING: all matrix elements/ } split /\n/, $text;
    };
    my @warnings = $solve->('specs=SX-SX SZ-SZ');
    is(scalar(@warnings), 1, 'one warning');
    like($warnings[0] // '', qr/of the operator SX in data are zero, and so are its spectra and susceptibilities\. .* changes the quantum numbers of symtype=QSZ/, 'names the operator');
    is(scalar(@{[$solve->('specs=SZ-SZ')]}), 0, 'no warning for SZ alone');
}

# Settings of [extra]
my $base = "[param]\nsymtype=QSZ\nmodel=MODEL\nLambda=2\nNmax=2\nops=n_d\n[extra]\nU=0.5\nGamma=0.1\ndelta=0\n";
($log) = initialize('misspelled delta', ($base =~ s/MODEL/SIAM/r) . "Delta=0.2\n");
like($log, qr/WARNING: \[extra\] Delta is read neither by the model nor by the operators in ops; it has no effect on data\./, 'reports the unused setting');
($log) = initialize('field without MAGFIELD', ($base =~ s/MODEL/SIAM/r) . "B=0.2\n");
like($log, qr/WARNING: \[extra\] B is read neither/, 'reports the ignored field');
($log) = initialize('used settings', ($base =~ s/MODEL/SIAM\nvariant=MAGFIELD/r) . "B=0.2\n");
unlike($log, qr/WARNING/, 'used settings: no warning');
($log) = initialize('settings of a local model', ($base =~ s/MODEL/model.m/r) . "eps=0.1\nW=0.3\n",
    'model.m' => "def1ch[1];\nH = H0 + H1 + Hc + eps number[d[]];\n", 'modeloperators.m' => "mtSingletOp[\"unused\", W number[d[]]];\n");
like($log, qr/WARNING: \[extra\] W is read neither/, 'an operator that is not requested reads nothing');
unlike($log, qr/WARNING: \[extra\] eps/, 'settings read by a local model');

# Decimal spin
my %seed;
for my $spin (qw(1/2 0.5 3/2 1.5)) {
    (undef, $seed{$spin}) = initialize("spin=$spin", "[param]\nsymtype=QS\nmodel=KONDO\nLambda=2\nNmax=2\n[extra]\nspin=$spin\nJkondo=0.2\nB=0\n");
}
is($seed{'0.5'}, $seed{'1/2'}, 'spin=0.5 is 1/2');
is($seed{'1.5'}, $seed{'3/2'}, 'spin=1.5 is 3/2');
for my $spin (qw(0.3 -0.5 7)) {
    refuse("spin=$spin", "[param]\nsymtype=QS\nmodel=KONDO\nLambda=2\nNmax=2\n[extra]\nspin=$spin\nJkondo=0.2\nB=0\n",
        qr/Expected an exact integer or half-integer spin in \[0, 6\]/);
}
chdir File::Spec->rootdir();
done_testing();
