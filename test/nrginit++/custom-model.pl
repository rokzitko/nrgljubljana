#!/usr/bin/env perl
use strict;
use warnings;
use File::Spec;
use File::Temp qw(tempdir);
use List::Util qw(max);
use Test::More;
use FindBin qw($Bin);
use lib $Bin;
use NativeData qw(join_sections tables);

my ($initializer, $fixture) = map { File::Spec->rel2abs($_) } @ARGV[0, 1];
my $full_symmetries = $ARGV[2] // 0;
my $more_symmetries = $ARGV[3] // $full_symmetries;
sub read_text {
    my ($path) = @_;
    open my $in, '<', $path or die "$path: $!";
    local $/;
    return <$in>;
}
sub write_text {
    my ($path, $contents) = @_;
    $contents = join_sections($contents) if $path eq 'param';
    open my $out, '>', $path or die "$path: $!";
    print {$out} $contents or die "$path: $!";
    close $out or die "$path: $!";
}
sub run_init {
    my $pid = fork // die "fork: $!";
    if (!$pid) {
        open STDOUT, '>', 'init.log' or die "init.log: $!";
        open STDERR, '>&', \*STDOUT or die "stderr: $!";
        exec {$initializer} $initializer or die "$initializer: $!";
    }
    waitpid $pid, 0;
    return $?;
}

my $workdir = tempdir(CLEANUP => 1);
chdir $workdir or die "$workdir: $!";
my $params = read_text($fixture);
write_text('param', $params);
is(run_init(), 0, 'built-in SIAM succeeds') or die read_text('init.log');
my $builtin = read_text('data');

write_text('param', "$params\nprec=100\n");
is(run_init(), 0, 'flat-band inputs accept legacy precision settings') or die read_text('init.log');
is(read_text('data'), $builtin, 'legacy precision leaves native Lanczos coefficients and seed unchanged');
write_text('param', "$params\nprec=0\n");
isnt(run_init(), 0, 'legacy precision must be positive');
like(read_text('init.log'), qr/param: prec/, 'reports invalid precision');
ok(!-e 'data', 'invalid precision leaves no data');

write_text('param', "$params\nvariant=MAGFIELD\n[extra]\nB=0\n");
is(run_init(), 0, 'QS accepts the archived zero-field variant') or die read_text('init.log');
is(read_text('data'), $builtin, 'the zero-field variant gives the spin-symmetric seed');
write_text('param', "$params\nvariant=MAGFIELD\n[extra]\nB=0.1\n");
isnt(run_init(), 0, 'QS rejects a nonzero field');
like(read_text('init.log'), qr/QS MAGFIELD.*B=0/, 'reports the QS field requirement');
ok(!-e 'data', 'the rejected field leaves no data');

my $manual_params = $params =~ s/^(tri|band)=.*$/$1=manual/gmr;
write_text('param', $manual_params);
write_text('xi.dat', "0.5\n" x 5);
write_text('zeta.dat', "0.2\n");
write_text('theta.dat', "2\n");
isnt(run_init(), 0, 'a truncated manual Wilson chain is rejected');
like(read_text('init.log'), qr/zeta.dat requires at least 5 coefficients/, 'reports the truncated coefficient table');
ok(!-e 'data', 'a truncated manual chain leaves no data');
write_text('zeta.dat', "0.2\n" x 5);
write_text('xi.dat', join('', map { "$_ 0.5\n" } 0 .. 4));
isnt(run_init(), 0, 'coefficients with an index column are rejected');
like(read_text('init.log'), qr/xi\.dat requires one coefficient per line, without an index column: 0 0\.5/, 'reports the index column');
write_text('xi.dat', "# hopping\n\n" . "0.5\n" x 5);
is(run_init(), 0, 'comments and empty lines are skipped') or die read_text('init.log');
unlink 'data';

$params =~ s/^model=SIAM$/model=custom.m/m or die 'Unexpected fixture model';
write_text('param', $params);
write_text('custom.m', "def1ch[1];\nH = H0 + H1 + Hc;\n");
is(run_init(), 0, 'equivalent local model succeeds') or die read_text('init.log');
is(read_text('data'), $builtin, 'built-in and local model use the same path');

write_text('param', "$params\n[extra]\nweight=!1/3\n");
write_text('custom.m', <<'MODEL');
def1ch[1];
anti = antikomutator[f[AN,0,UP], d[CR,UP]];
H = H0 + H1 + Hc + Simplify[I weight anti];
MODEL
is(run_init(), 0, 'Simplify cancels imaginary terms after parameter replacement') or die read_text('init.log');
is(read_text('data'), $builtin, 'the simplified real seed agrees with the original seed');

write_text('param', "$params\n[extra]\nLevelShift=2\n");
write_text('custom.m', <<'MODEL');
def1ch[1];
strength[n_Integer] /; n > 0 := n/3;
H = H0 + H1 + Hc + strength[extraLevelShift] number[d[]];
MODEL
is(run_init(), 0, 'edited model succeeds') or die read_text('init.log');
my $edited = read_text('data');
isnt($edited, $builtin, 'Wolfram expression changes the seed');

write_text('custom.m', "def1ch[1];\nH = Unsupported[H1];\n");
isnt(run_init(), 0, 'unsupported call fails');
like(read_text('init.log'), qr/custom\.m:2:\d+: Unsupported function Unsupported/, 'reports source position and name');
ok(!-e 'data', 'evaluation failure leaves no data');

write_text('custom.m', "def1ch[1];\nH = H1 + missing number[d[]];\n");
isnt(run_init(), 0, 'unresolved coefficient fails');
like(read_text('init.log'), qr/custom\.m:2:\d+: Unresolved symbol missing/, 'reports source position of unresolved symbol');
ok(!-e 'data', 'parameter replacement failure leaves no data');

write_text('custom.m', "def1ch[1];\nH = nc[number[d[]], hop[f[0], d[]]];\n");
isnt(run_init(), 0, 'non-Hermitian model fails');
like(read_text('init.log'), qr/H is not Hermitian/, 'reports Hamiltonian error');
ok(!-e 'data', 'seed validation failure leaves no data');

write_text('param', "$params\noptions=GENERATE_TEMPLATE\n");
write_text('data', "old data\n");
isnt(run_init(), 0, 'template mode fails clearly');
like(read_text('init.log'), qr/H is not Hermitian/, 'template mode validates the local model');
is(read_text('data'), "old data\n", 'template mode does not change data');
ok(!-e 'data.in', 'no incomplete template is published');

my $cluster = "$params\nNinit=1\n";
write_text('param', $cluster);
write_text('custom.m', <<'MODEL');
def1ch[1];
H = H0 + H1 + Hc + (1/100) nc[number[f[0, 1]], number[d[]]];
MODEL
is(run_init(), 0, 'local model can act on retained Wilson sites') or die read_text('init.log');

write_text('custom.m', "H = number[f[0, 2]];\n");
isnt(run_init(), 0, 'a Wilson orbital outside the cluster fails');
like(read_text('init.log'), qr/custom\.m:1:\d+: Expected a Wilson site index in \[0, Ninit\]/, 'reports the invalid orbital index');
ok(!-e 'data', 'invalid orbital leaves no data');

$cluster =~ s/^Nmax=.*$/Nmax=1/m or die 'Unexpected fixture Nmax';
write_text('param', $cluster);
isnt(run_init(), 0, 'rejects a chain ending inside the seed');
like(read_text('init.log'), qr/resolved Nmax must be greater than Ninit/, 'reports the length restriction');
ok(!-e 'data', 'invalid chain length leaves no data');

write_text('param', $params);
write_text('custom.m', "H = number[d[]];\ndef2ch[2];\n");
isnt(run_init(), 0, 'changing the orbital layout after using orbitals fails');
like(read_text('init.log'), qr/Declare the channel and impurity counts before using orbitals/, 'reports when to declare the layout');
ok(!-e 'data', 'late declaration leaves no data');

write_text('param', "$params\nNinit=1\n");
write_text('custom.m', "def3ch[3];\nH = H0 + H1 + Ha + Hb + Hc;\n");
isnt(run_init(), 0, 'a seed with more than six orbitals fails');
like(read_text('init.log'), qr/Seeds support up to six orbitals/, 'reports the seed size limit');
ok(!-e 'data', 'oversized seed leaves no data');

write_text('param', $params);
write_text('custom.m', "def1ch[4];\nH = H0;\n");
isnt(run_init(), 0, 'four impurity orbitals fail');
like(read_text('init.log'), qr/Expected zero to three impurity orbitals/, 'reports the impurity count limit');

my $qsz_params = $params =~ s/^symtype=QS$/symtype=QSZ/mr;
subtest 'SU(2) scalar declarations and seed energy origin' => sub {
    my $small = $params =~ s/^(U|Gamma)=.*$/$1=0/gmr;
    $small =~ s/^delta=.*$/delta=1e-6/m;
    $small =~ s/^Nmax=.*$/Nmax=1/m;
    write_text('param', $small);
    for my $tensor ('', "nph=1; MAKEPHONON=1;\n") {
        my $h = "def1ch[1];\n" . $tensor . "H = H0 + H1 + Hc";
        $h .= " + phononnumber[nph]/10" if $tensor;
        write_text('custom.m', "$h;\n");
        is(run_init(), 0, 'unshifted seed generation succeeds') or die read_text('init.log');
        my $unshifted = read_text('data');
        my $shift = $tensor ? "1000000000000 phononid[nph]" : "1000000000000";
        write_text('custom.m', "$h + $shift;\n");
        is(run_init(), 0, 'shifted seed generation succeeds') or die read_text('init.log');
        my $shifted = read_text('data');
        my ($ground) = $shifted =~ /^e\n(\S+)$/m;
        my ($ground0) = $unshifted =~ /^e\n(\S+)$/m;
        cmp_ok(abs($ground - ($ground0 + 1e12)), '<=', 1e-4, 'absolute ground energy includes the shift');
        $shifted =~ s/^e\n\S+$/e\n0/m;
        $unshifted =~ s/^e\n\S+$/e\n0/m;
        is($shifted, $unshifted, 'excitation energies and operator matrices are invariant under the shift');
        write_text('custom.m', "$h + spinz[d[]]/10 + $shift;\n");
        isnt(run_init(), 0, 'a uniform energy shift cannot hide a symmetry-breaking field');
        like(read_text('init.log'), qr/H does not conserve/);
        ok(!-e 'data', 'rejected Hamiltonian leaves no data');
    }

    my $custom = $small =~ s/^ops=.*$/ops=SzLocal/mr;
    write_text('custom.m', "def1ch[1];\nH = H0 + H1 + Hc;\n");
    write_text('modeloperators.m', 'mtSingletOp["SzLocal", spinz[d[]]];');
    write_text('param', $custom);
    isnt(run_init(), 0, 'Sz is not an SU(2) scalar');
    like(read_text('init.log'), qr/Operator SzLocal does not conserve/);
    write_text('param', "$custom\noptions=GENERATE_TEMPLATE\n");
    isnt(run_init(), 0, 'template generation rejects the same scalar declaration');
    like(read_text('init.log'), qr/Operator SzLocal does not conserve/);
    write_text('param', $custom);
    write_text('modeloperators.m', 'mtSingletOp["SzLocal", 1000000000000 + spinz[d[]]];');
    isnt(run_init(), 0, 'an identity contribution cannot hide the non-scalar observable');
    like(read_text('init.log'), qr/Operator SzLocal does not conserve/);
    write_text('modeloperators.m', 'mtSingletOp["SzLocal", spinz[d[]]];');
    write_text('param', $custom =~ s/^symtype=QS$/symtype=QSZ/mr);
    is(run_init(), 0, 'Sz is supported in spin-projection symmetry') or die read_text('init.log');
    write_text('param', $custom);
    write_text('custom.m', "def1ch[1];\nnph=1; MAKEPHONON=1;\nH=H0+H1+Hc+phononnumber[nph]/10;\n");
    write_text('modeloperators.m', 'mtSingletOp["SzLocal", spinz[d[]] + phononnumber[nph]];');
    isnt(run_init(), 0, 'a tensor observable must also be an SU(2) scalar');
    like(read_text('init.log'), qr/Operator SzLocal does not conserve/);
    write_text('modeloperators.m', 'mtSingletOp["SzLocal", number[d[]] + phononnumber[nph]];');
    is(run_init(), 0, 'a valid scalar tensor observable is accepted') or die read_text('init.log');
    unlink 'modeloperators.m' or die "unlink modeloperators.m: $!";
};
write_text('param', $qsz_params);
write_text('custom.m', "def1ch[1];\nH = H0 + H1 + Hc + (1/10) spinz[d[]];\n");
is(run_init(), 0, 'QSZ model may split the spin projections') or die read_text('init.log');
my $qsz_data = read_text('data');
like($qsz_data, qr/^# symtype QSZ$/m, 'writes the QSZ header');

write_text('custom.m', "def1ch[1];\nH = H0 + H1 + Hc + spinplus[d[]] + spinminus[d[]];\n");
isnt(run_init(), 0, 'spin-flip terms violate QSZ symmetry');
like(read_text('init.log'), qr/H does not conserve charge and spin projection for symtype=QSZ/, 'reports invalid QSZ Hamiltonian');
ok(!-e 'data', 'failed QSZ generation leaves no data');

my $qsz_siam_params = $qsz_params =~ s/^model=custom\.m$/model=SIAM/mr;
write_text('param', "$qsz_siam_params\nvariant=MAGFIELD\n");
isnt(run_init(), 0, 'MAGFIELD requires a local field');
like(read_text('init.log'), qr/variant=MAGFIELD requires B in \[extra\]/, 'reports missing B');
ok(!-e 'data', 'missing B leaves no data');

write_text('param', "$qsz_siam_params\noptions=GENERATE_TEMPLATE\n");
is(run_init(), 0, 'QSZ template generation is supported');
ok(-e 'data.in', 'QSZ template generation writes a bundle');
unlink 'data.in', glob('ham_*'), glob('op.*');

my $qs_kondo_params = $params =~ s/^model=custom\.m$/model=SIAM\nvariant=KONDO/mr;
write_text('param', "$qs_kondo_params\noptions=GENERATE_TEMPLATE\n\n[extra]\nJkondo=0.2\n");
is(run_init(), 0, 'projected Kondo template generation is supported') or diag read_text('init.log');
ok(-e 'data.in', 'projected Kondo template generation writes a bundle');
unlink 'data.in', glob('ham_*'), glob('op.*');

my $bath_params = $params =~ s/^ops=n_d$/ops=n_f/mr;
my $clean_params = $bath_params =~ s/^model=custom\.m$/model=CLEAN/mr;
write_text('param', $clean_params);
is(run_init(), 0, 'CLEAN model succeeds') or die read_text('init.log');
my $clean_data = read_text('data');
write_text('param', $bath_params);
write_text('custom.m', "def1ch[0];\nH = H0;\n");
is(run_init(), 0, 'local model can declare zero impurity orbitals') or die read_text('init.log');
is(read_text('data'), $clean_data, 'local model and CLEAN produce the same seed');

write_text('param', $params);
isnt(run_init(), 0, 'impurity observable requires an impurity orbital');
like(read_text('init.log'), qr/unsupported observable n_d/, 'reports the unavailable observable');
ok(!-e 'data', 'unavailable observable leaves no data');

write_text('param', "$bath_params\nNinit=1\nsubsteps=true\n");
isnt(run_init(), 0, 'interleaved iteration requires a site-zero seed');
like(read_text('init.log'), qr/substeps=true requires Ninit=0/, 'reports the interleaved seed requirement');
ok(!-e 'data', 'invalid interleaved seed request leaves no data');

write_text('param', "$params\npolarized=true\n");
isnt(run_init(), 0, 'polarized seed requires spin-projection sectors');
like(read_text('init.log'), qr/polarized=true requires symtype=QSZ/, 'reports the supported polarized symmetry');
ok(!-e 'data', 'invalid polarized symmetry leaves no data');

my $bulk_params = $qsz_siam_params =~ s/^band=flat$/band=flat_with_bulk_field/mr;
write_text('param', "$bulk_params\npolarized=true\nbulkh=2\n");
isnt(run_init(), 0, 'bulk field must keep both halves of the band');
like(read_text('init.log'), qr/bulkh must satisfy \|bulkh\| < 2/, 'reports the bulk field bound');
ok(!-e 'data', 'invalid bulk field leaves no data');

for my $tri (qw(old cpp)) {
    my $polarized_params = $qsz_params =~ s/^tri=old$/tri=$tri/mr;
    $polarized_params .= "\npolarized=true\nbandrescale=1.5\n";
    write_text('param', "${polarized_params}globalB=0.25\n");
    write_text('custom.m', "def1ch[1];\nH = H0 + H1 + Hc;\n");
    is(run_init(), 0, "site-zero field with tri=$tri succeeds") or die read_text('init.log');
    my ($field_seed) = split /^z$/m, read_text('data');

    write_text('param', $polarized_params);
    write_text('custom.m', "def1ch[1];\nH = H0 + H1 + Hc + (3/8) spinz[f[0]];\n");
    is(run_init(), 0, "explicit site-zero spin term with tri=$tri succeeds") or die read_text('init.log');
    my ($explicit_seed) = split /^z$/m, read_text('data');
    is($field_seed, $explicit_seed, "globalB gives the expected site-zero Hamiltonian with tri=$tri");
}

mkdir 'solutions' or die "solutions: $!";
write_text('density.dat', "-2 0.25\n-0.01 0.25\n0.01 0.25\n2 0.25\n");
my $tabulated_params = $params =~ s/^band=flat$/band=asymode/mr;
$tabulated_params .= "\ndos=density.dat\nsolpath=solutions\nxmax=4\nmMAX=3\nbandrescale=2\n";
my $tabulated_data;
for my $case (
    ['ungapped', '', '1', "1 0.75\n3 0.75\n4 -0.5\n"],
    ['hard-gap', "hardgap=true\nboundary=0.25\n", '45/64', "1 0.6875\n2 0.8125\n3 1.0625\n4 1.5625\n5 2.5625\n"]
) {
    my ($description, $gap, $weight, $solution) = @$case;
    write_text('param', $tabulated_params . $gap);
    write_text('solutions/FSOL.dat', $solution);
    write_text('solutions/FSOLNEG.dat', $solution);
    write_text('custom.m', "def1ch[1];\nH = H0 + H1 + Hc + thetaCh[1] number[d[]];\n");
    is(run_init(), 0, "$description tabulated band succeeds") or die read_text('init.log');
    $tabulated_data = read_text('data');

    write_text('custom.m', <<"MODEL");
def1ch[1];
H = H0 + H1 + Sqrt[1/Pi] Sqrt[$weight] hop[f[0], d[]] + ($weight) number[d[]];
MODEL
    is(run_init(), 0, "$description tabulated band with explicit coupling succeeds") or die read_text('init.log');
    is(read_text('data'), $tabulated_data, "$description seed uses the expected integrated weight");
}

unlink 'solutions/FSOLNEG.dat' or die "FSOLNEG.dat: $!";
isnt(run_init(), 0, 'tabulated band needs both representative-energy files');
like(read_text('init.log'), qr{solutions/FSOLNEG\.dat}, 'reports the missing input path');
ok(!-e 'data', 'missing representative-energy file leaves no data');

my $star_params = $tabulated_params =~ s/^tri=old$/tri=cpp/mr;
write_text('param', $star_params);
write_text('solutions/FSOL.dat', "1 0.75\n2 0.75\n3 0.5\n");
write_text('solutions/FSOLNEG.dat', "1 0.75\n3 0.75\n");
write_text('custom.m', "def1ch[1];\nH = H0 + H1 + Hc;\n");
is(run_init(), 0, 'the branches of an ungapped band can have different representative energies') or die read_text('init.log');
my $star_data = read_text('data');
like($star_data, qr/^T\n3\n(?:[0-9][^\n]*\n){4}3\n(?:[0-9][^\n]*\n){4}/m, 'star tables have positive energies on both branches');
# At bandwidth 2 the first moment of this finite star is -7/160.
my ($onsite) = $star_data =~ /^z\n0\n[^\n]+\n0\n([^\n]+)\nT$/m;
ok(defined($onsite) && abs($onsite + 7/160) < 1e-14, 'site-zero energy is the first moment of the star');

# The ODE method of adapt can give such tables at large x.
for my $case (['FSOL.dat', '-0.5'], ['FSOLNEG.dat', '-0.5'], ['FSOL.dat', '0']) {
    my ($file, $value) = @$case;
    write_text("solutions/$_", "1 0.75\n2 0.75\n3 0.75\n") for qw(FSOL.dat FSOLNEG.dat);
    write_text("solutions/$file", "1 0.75\n2 0.75\n3 $value\n");
    for my $tri (qw(old cpp)) {
        write_text('param', $tabulated_params =~ s/^tri=old$/tri=$tri/mr);
        isnt(run_init(), 0, "$file with f=$value is refused with tri=$tri");
        like(read_text('init.log'), qr{must be positive and finite: solutions/$file gives E=\S+ at x=3\. Calculate the tables with adapt --integral\.}, 'names the file and the position');
        ok(!-e 'data', "$file with f=$value leaves no data");
    }
}

write_text('solutions/FSOL.dat', "1 0.75\n2 0.75\n3 -0.5\n");
write_text('param', "${star_params}hardgap=true\nboundary=0.25\n");
isnt(run_init(), 0, 'hard-gap tables require positive representatives on both branches');
like(read_text('init.log'), qr/hard-gap table requires increasing abscissas and positive finite coefficients/, 'reports the invalid hard-gap input');
ok(!-e 'data', 'invalid hard-gap input leaves no data');

subtest 'complex seed selection' => sub {
    my $complex_params = $params =~ s/^ops=n_d$/ops=n_d A_d/mr;
    my $phase = "\n[extra]\nphi=!1/4\n";
    write_text('param', "$complex_params\noptions=COMPLEX$phase");
    write_text('custom.m', "def1ch[1];\nH = H0 + H1 + hopphi[f[0], d[], phi];\n");
    is(run_init(), 0, 'phase-dependent Hermitian hopping produces a complex seed') or die read_text('init.log');
    my $seed = read_text('data');
    like($seed, qr/^# COMPLEX$/m, 'marks complex arithmetic in the data header');
    my @imaginary = $seed =~ /\([^,()\n]+,([^()\n]+)\)/g;
    ok(scalar(grep { abs($_) > 1e-8 } @imaginary), 'writes imaginary operator matrix elements');

    write_text('param', $complex_params . $phase);
    isnt(run_init(), 0, 'imaginary hopping requires complex arithmetic');
    like(read_text('init.log'), qr/H with imaginary coefficients requires options=COMPLEX/, 'reports the missing complex option');
    ok(!-e 'data', 'rejected real arithmetic leaves no data');

    write_text('param', "$complex_params\noptions=COMPLEX\n");
    write_text('custom.m', "def1ch[1];\nH = H0 + I number[d[]];\n");
    isnt(run_init(), 0, 'complex seeds reject a non-Hermitian Hamiltonian');
    like(read_text('init.log'), qr/H is not Hermitian/, 'reports the failed Hermiticity check');
    ok(!-e 'data', 'non-Hermitian input leaves no data');
};

subtest 'Yoshida DMFT coefficient order' => sub {
    my $dmft_params = <<'PARAM';
[dmft]
gamma=1 + ch eps/5
[param]
symtype=QSZ
model=ZERO
band=dmft
discretization=Yoshida
Lambda=2
polarized=true
tri=cpp
tridiag_method=rkpw
Nmax=2
PARAM
    write_text('param', $dmft_params);
    is(run_init(), 0, 'spinful two-channel DMFT succeeds') or die read_text('init.log');
    my $seed = read_text('data');
    my ($tables) = $seed =~ /^z\n(.*?)^T$/ms;
    ok(defined($tables), 'writes the chain prefix and the star') or return;
    my @entries = split /\n/, $tables;
    is(scalar(@entries), 16, 'writes one hopping and one onsite table for each coefficient set') or return;
    for my $ch (1 .. 4) {
        my $onsite = $entries[7 + 2 * $ch];
        ok(abs($onsite - $ch/15) < 1e-14, "onsite energy of set $ch matches its band moment");
    }

    write_text('param', $dmft_params =~ s/^gamma=.*$/gamma=1+2 eps/mr);
    isnt(run_init(), 0, 'negative hybridization is rejected');
    like(read_text('init.log'), qr/DMFT hybridization must be nonnegative/, 'reports the invalid hybridization');
    ok(!-e 'data', 'invalid hybridization leaves no data');
};

subtest 'three-channel spinful bath' => sub {
    my $local = $bath_params =~ s/^ops=n_f$/ops=n_f2 A_f2/mr;
    write_text('param', $local =~ s/^model=custom\.m$/model=ZERO3CH/mr);
    is(run_init(), 0, 'spinful ZERO3CH succeeds') or die read_text('init.log');
    my $seed = read_text('data');
    like($seed, qr/^3 \d+ \d+\n/m, 'header declares three channels');
    like($seed, qr/^f 2 0\n/m, 'seed includes the third Wilson-channel operator');
    like($seed, qr/^dA_f2\n/m, 'seed includes the local fermion on the third channel');

    write_text('param', $local);
    write_text('custom.m', "def3ch[0];\nH = H0;\n");
    is(run_init(), 0, 'local three-channel bath succeeds') or die read_text('init.log');
    is(read_text('data'), $seed, 'local three-channel bath agrees with ZERO3CH');
};

subtest 'Yoshida correction for the built-in Kondo exchange' => sub {
    my $kondo = $params =~ s/^model=custom\.m$/model=KONDO/mr;
    $kondo =~ s/^discretization=Z$/discretization=Y/m;
    $kondo =~ s/^ops=.*$/ops=S/m;
    write_text('param', "$kondo\n[extra]\nspin=1/2\nJkondo=0.2\nB=0\n");
    is(run_init(), 0, 'built-in spin one-half Kondo model succeeds') or die read_text('init.log');
    my ($ground) = read_text('data') =~ /^e\n(\S+)$/m;
    # For Lambda=2 the correction is (3/2)*log(2). The singlet has S.s=-3/4.
    my $singlet = -0.75 * 0.2 * 1.5 * log(2);
    ok(defined($ground) && abs($ground - $singlet) < 1e-12, 'ground energy includes the exchange correction');
};

subtest 'basis rule retains singly occupied impurity states' => sub {
    my $projected = $params =~ s/^ops=.*$/ops=n_d A_d/mr;
    my $model = <<'MODEL';
def1ch[1];
BASISRULE = "projector1[d[]]";
H = H0 + number[d[]]/4 - projector2[d[]];
MODEL
    write_text('param', $projected);
    write_text('custom.m', $model);
    is(run_init(), 0, 'single occupancy selects a spin-half impurity') or die read_text('init.log');
    my $seed = read_text('data');
    my ($ground) = $seed =~ /^e\n(\S+)$/m;
    ok(defined($ground) && abs($ground - 0.25) < 1e-12, 'the lower-energy doubly occupied impurity is excluded');
    my ($occupation, $creation) = $seed =~ /^sn_d\n(.*?)^dA_d\n(.*?)(?=^z\n)/ms;
    like($occupation // '', qr/^-1 2 -1 2\n1$/m, 'the retained impurity has unit occupation');
    like($creation // '', qr/^0 1 -1 2\n0$/m, 'impurity creation has zero matrix elements in the retained basis');

    write_text('param', $projected =~ s/^symtype=QS$/symtype=QSZ/mr);
    is(run_init(), 0, 'single occupancy also applies in a spin-projection basis') or die read_text('init.log');
    $seed = read_text('data');
    ($ground) = $seed =~ /^e\n(\S+)$/m;
    ok(defined($ground) && abs($ground - 0.25) < 1e-12, 'the spin-projection basis also excludes double occupation');

    write_text('custom.m', $model =~ s/projector1\[d\[\]\]/projector1[f[0]]/r);
    isnt(run_init(), 0, 'the basis rule requires an impurity orbital');
    like(read_text('init.log'), qr/BASISRULE requires an impurity orbital/, 'reports the invalid projected orbital');
    ok(!-e 'data', 'a failed basis projection leaves no data');
};

subtest 'reduced impurity spin ket operator' => sub {
    my $spin_params = $params =~ s/^ops=.*$/ops=S/mr;
    write_text('param', $spin_params);
    write_text('custom.m', <<'MODEL');
If[!paramexists["spin", "extra"], MyError["Define the impurity spin"]];
def1ch[0];
MAKESPINKET = ToExpression @ param["spin", "extra"];
H = H0;
MODEL
    isnt(run_init(), 0, 'missing spin fails');
    like(read_text('init.log'), qr/custom\.m:1:\d+: Define the impurity spin/, 'reports the model error');
    write_text('param', "$spin_params\n[extra]\nspin=1/2\n");
    is(run_init(), 0, 'decoupled spin one-half seed succeeds') or die read_text('init.log');
    my ($triplet) = read_text('data') =~ /^tS\n(.*?)(?=^z\n)/ms;
    my ($empty_site) = ($triplet // '') =~ /^-1 2 -1 2\n(\S+)$/m;
    ok(defined($empty_site) && abs($empty_site - sqrt(3)/2) < 1e-12, 'empty-bath block has reduced matrix element sqrt(3)/2');
};

subtest 'impurity spin projection sectors' => sub {
    my $spin_params = $params =~ s/^symtype=QS$/symtype=QSZ/mr;
    $spin_params =~ s/^ops=.*$/ops=SZ/m;
    write_text('param', $spin_params);
    my $model = <<'MODEL';
def1ch[0];
MAKESPINKET = 1/2;
H = H0 + spinketbraZ[1/2];
MODEL
    write_text('custom.m', $model);
    is(run_init(), 0, 'longitudinal impurity field conserves total spin projection') or die read_text('init.log');
    my $seed = read_text('data');
    my ($spin_z) = $seed =~ /^sSZ\n(.*?)(?=^z\n)/ms;
    like($spin_z // '', qr/^-1 0 -1 0\n-0\.5$/m, 'spin-down impurity state has 1+2*Sz=0');
    like($spin_z // '', qr/^-1 2 -1 2\n0\.5$/m, 'spin-up impurity state has 1+2*Sz=2');

    write_text('custom.m', $model . "H = H + spinketbraX[1/2];\n");
    isnt(run_init(), 0, 'a transverse field violates spin projection conservation');
    like(read_text('init.log'), qr/H does not conserve .*for symtype=QSZ/, 'reports the broken spin projection symmetry');
    ok(!-e 'data', 'a spin projection error leaves no data');
};

subtest 'two impurity spins contribute to the projection' => sub {
    my $twokondo = $params =~ s/^model=custom\.m$/model=TWOKONDO/mr;
    $twokondo =~ s/^symtype=QS$/symtype=QSZ/m;
    $twokondo =~ s/^ops=.*$/ops=S1Z S2Z SZtot/m;
    write_text('param', "$twokondo\n[extra]\nspin1=1/2\nspin2=1\nJkondo1=0\nJkondo2=0\nB=0.1\n");
    is(run_init(), 0, 'spin one-half and spin one form a product seed') or die read_text('init.log');
    my $seed = read_text('data');
    my ($ground) = $seed =~ /^e\n(\S+)$/m;
    ok(defined($ground) && abs($ground + 0.15) < 1e-12, 'the field couples to both local spins');
    my ($first, $second, $total) = $seed =~ /^sS1Z\n(.*?)^sS2Z\n(.*?)^gSZtot\n(.*?)(?=^z\n)/ms;
    like($first // '', qr/^-1 -2 -1 -2\n-0\.5$/m, 'the first spin contributes -1/2 in the lowest empty-bath sector');
    like($second // '', qr/^-1 -2 -1 -2\n-1$/m, 'the second spin contributes -1 in that sector');
    like($first // '', qr/^-1 4 -1 4\n0\.5$/m, 'the highest empty-bath sector has total 2*Sz+1=4');
    like($total // '', qr/^-1 -2 -1 -2\n-1\.5$/m, 'the total spin operator includes both impurity spins');
};

subtest 'SNEG spin matrices in the Hamiltonian and observables' => sub {
    write_text('param', $qsz_params =~ s/^ops=.*$/ops=archiveLZ/mr);
    write_text('custom.m', <<'MODEL');
def1ch[0];
MAKESPINKET = 1/2;
MAKEORBKET = 1;
orbital = VMV[spinket[1, {0,1}], su3g[3], spinbra[1, {0,1}]];
H = H0 + nc[spinketbraZ[1/2], orbital];
MODEL
    write_text('modeloperators.m', 'mtSingletOp["archiveLZ", VMV[spinket[1,{0,1}], spinmatrixZ[1], spinbra[1,{0,1}]]];');
    is(run_init(), 0, 'spin and orbital matrices produce a seed') or die read_text('init.log');
    my $seed = read_text('data');
    my ($ground) = $seed =~ /^e\n(\S+)$/m;
    ok(defined($ground) && abs($ground + 0.5) < 1e-12, 'orbital exchange fixes the ground-state energy');
    my ($orbital_z) = $seed =~ /^sarchiveLZ\n(.*?)(?=^z\n)/ms;
    like($orbital_z // '', qr/^-1 2 -1 2\n0 0 0\n0 -1 0\n0 0 1$/m, 'empty-bath block has the orbital moments in energy order');

    write_text('custom.m', "def1ch[0];\nMAKESPINKET = 1/2;\nH = H0 + spinketbraZ[1/2];\n");
    isnt(run_init(), 0, 'an orbital observable requires a declared orbital factor');
    like(read_text('init.log'), qr/modeloperators\.m:1:\d+: Declare MAKEORBKET/, 'reports the missing factor at the observable');
    ok(!-e 'data', 'rejected observable leaves no data');
    unlink 'modeloperators.m' or die "unlink modeloperators.m: $!";
};

subtest 'SNEG current in a complex observable' => sub {
    my $current_params = $qsz_params =~ s/^ops=.*$/ops=archiveCurrent/mr;
    write_text('param', "$current_params\noptions=COMPLEX\n");
    write_text('custom.m', "def1ch[1];\nH = H0 + number[d[]]/5;\n");
    write_text('modeloperators.m', 'mtSingletOp["archiveCurrent", current[f[0], d[], UP]];');
    is(run_init(), 0, 'complex current produces a seed') or die read_text('init.log');
    my ($current) = read_text('data') =~ /^sarchiveCurrent\n(.*?)(?=^z\n)/ms;
    like($current // '', qr/\(0,-1\)/, 'the observable contains a negative imaginary matrix element');
    like($current // '', qr/\(0,1\)/, 'the observable contains its adjoint matrix element');
    unlink 'modeloperators.m' or die "unlink modeloperators.m: $!";
};

subtest 'Hubbard-Holstein self-energy observables' => sub {
    # The spin-resolved Hartree operators require spin-projection symmetry.
    my $phonon_params = $qsz_params =~ s/^ops=.*$/ops=SigmaHd SigmaHd-u SigmaHd-d/mr;
    write_text('param', "$phonon_params\noptions=Nph=1\n[extra]\neps1=-0.25\nU1=0.5\nomega=0.75\ng=0.125\nn0=1\n");
    write_text('custom.m', <<'MODEL');
def1ch[1];
nph = ToExpression @ optionvalue["Nph"];
Hpot = U1 hubbard[d[]] + omega phononnumber[nph] + g nc[number[d[]]-n0, phononplus[nph] + phononminus[nph]];
H1 = eps1 number[d[]] + Hpot;
H := H0 + H1 + Hc;
MAKEPHONON = 1;
Hselfd = Hpot;
selfopd = (Chop @ Expand @ komutator[Hselfd /. params, d[#1, #2]])&;
SigmaHd = Expand @ antikomutator[selfopd[CR, #1], d[AN, #1]] /. params &;
SigmaHdAvg := Expand @ (SigmaHd[UP] + SigmaHd[DO])/2;
MODEL
    write_text('modeloperators.m', <<'OPERATORS');
mtSingletOp["SigmaHd", SigmaHdAvg];
mtSingletOp["SigmaHd-u", SigmaHd[UP]];
mtSingletOp["SigmaHd-d", SigmaHd[DO]];
OPERATORS
    is(run_init(), 0, 'a phonon commutator and a delayed observable produce a seed') or die read_text('init.log');
    my $seed = read_text('data');
    for my $observable (qw(SigmaHd SigmaHd-u SigmaHd-d)) {
        like($seed, qr/^s\Q$observable\E$/m, "exports $observable");
    }

    write_text('modeloperators.m', <<'OPERATORS');
displacement = extrag (phononplus[1] + phononminus[1]);
mtSingletOp["SigmaHd", extraU1/2 number[d[]] + displacement];
mtSingletOp["SigmaHd-u", extraU1 number[d[], DO] + displacement];
mtSingletOp["SigmaHd-d", extraU1 number[d[], UP] + displacement];
OPERATORS
    is(run_init(), 0, 'the explicit self-energy operators produce a seed') or die read_text('init.log');
    my $reference = read_text('data');
    for my $observable (qw(SigmaHd SigmaHd-u SigmaHd-d)) {
        my ($actual_block) = $seed =~ /^s\Q$observable\E\n(.*?)(?=^[sz])/ms;
        my ($expected_block) = $reference =~ /^s\Q$observable\E\n(.*?)(?=^[sz])/ms;
        my @actual = split ' ', $actual_block // '';
        my @expected = split ' ', $expected_block // '';
        if (@expected < 2 || @actual != @expected) {
            fail("$observable has the expected matrix blocks");
            next;
        }
        my $error = max map { abs($actual[$_] - $expected[$_]) } 0 .. $#expected;
        cmp_ok($error, '<=', 1e-12, "$observable matches the density and displacement formula element by element");
    }
    unlink 'modeloperators.m' or die "unlink modeloperators.m: $!";
};

subtest 'side-coupled dot dimer and local field' => sub {
    my $side = $params =~ s/^model=custom\.m$/model=SIDE/mr;
    $side =~ s/^(U|Gamma|delta)=.*$/$1=0/mg;
    my $dimer = "$side\n[extra]\nt=0.2\n";
    write_text('param', $dimer);
    is(run_init(), 0, 'isolated side-coupled dimer succeeds') or die read_text('init.log');
    my $seed = read_text('data');
    my ($ground) = $seed =~ /^e\n(\S+)$/m;
    ok(defined($ground) && abs($ground + 0.4) < 1e-12, 'both spins occupy the bonding orbital');

    if ($more_symmetries) {
        my $iso = $dimer =~ s/^symtype=QS$/symtype=ISO/mr;
        $iso =~ s/^ops=.*$/ops=q_d^2/m; # an isospin scalar, unlike n_d
        write_text('param', $iso);
        is(run_init(), 0, 'the dimer hopping preserves isospin') or die read_text('init.log');
    }

    my $field = "$side\nvariant=MAGFIELD\n[extra]\nt=0\nB=0.1\n";
    write_text('param', $field);
    isnt(run_init(), 0, 'SIDE/MAGFIELD breaks QS spin symmetry');
    like(read_text('init.log'), qr/model=SIDE.*variant=MAGFIELD.*local field/, 'reports the symmetry requirement');

    my @field_symmetries = ('QSZ');
    push @field_symmetries, qw(ISOSZ SPU1) if $more_symmetries;
    push @field_symmetries, qw(SPU1LR SU2 U1 NONE P QSZ4 SPZ4) if $full_symmetries;
    for my $symmetry (@field_symmetries) {
        my $param = $field =~ s/^symtype=QS$/symtype=$symmetry/mr;
        $param =~ s/^ops=.*$/ops=q_d^2/m if $symmetry =~ /ISO|^SU2$/;
        $param =~ s/^(symtype=SPU1.*)$/$1\nbcsgap=0/m;
        write_text('param', $param);
        is(run_init(), 0, "$symmetry accepts a uniform field on the dots") or die read_text('init.log');
        ($ground) = read_text('data') =~ /^e\n(\S+)$/m;
        ok(defined($ground) && abs($ground + 0.1) < 1e-12, "$symmetry gives each dot energy -B/2 at t=0");
    }
};

subtest 'local Hamiltonian parts use explicit model definitions' => sub {
    my $parts = $params =~ s/^ops=.*$/ops=Himp Hhyb Hpot/mr;
    write_text('param', "$parts\n[extra]\nV=0.25\n");
    write_text('custom.m', <<'MODEL');
def1ch[1];
Himp = 2 number[d[]];
Hhyb = 0;
Hpot = V number[d[]];
H = H0 + Himp + Hhyb + Hpot;
MODEL
    is(run_init(), 0, 'model-defined Hamiltonian parts can be exported') or die read_text('init.log');
    my $seed = read_text('data');
    my ($impurity, $hybridization, $potential) = $seed =~ /^sHimp\n(.*?)^sHhyb\n(.*?)^sHpot\n(.*?)(?=^z\n)/ms;
    like($impurity // '', qr/^2 1 2 1\n4$/m, 'uses the explicit Himp instead of the default dot energy');
    like($hybridization // '', qr/^-1 2 -1 2\n0 0\n0 0$/m, 'uses the explicit zero hybridization in the one-particle sector');
    like($potential // '', qr/^2 1 2 1\n0\.5$/m, 'the potential includes substitution of the extra parameter');
};

subtest 'SU4 charging energy with separate orbital shifts' => sub {
    my $su4 = $qsz_params =~ s/^model=custom\.m$/model=SU4/mr;
    $su4 =~ s/^Gamma=.*$/Gamma=0/m;
    write_text('param', "$su4\n[extra]\nB=0.2\nBorb=0.3\nphi=1\n");
    is(run_init(), 0, 'isolated SU4 orbitals in spin and orbital fields succeed') or die read_text('init.log');
    my ($ground) = read_text('data') =~ /^e\n(\S+)$/m;
    # One down-spin electron in d[] has zero charging energy and delta - Borb - B/2.
    ok(defined($ground) && abs($ground + 0.3) < 1e-12, 'the single electron selects the lower orbital and spin');
};

subtest 'spin-one anisotropy in ONEKONDO2CH' => sub {
    my $kondo = $params =~ s/^model=custom\.m$/model=ONEKONDO2CH\nvariant=FULL/mr;
    $kondo =~ s/^symtype=QS$/symtype=QSZ/m;
    $kondo =~ s/^ops=.*$/ops=S1Z2/m;
    my $extra = "[extra]\nspin1=1\nJkondo1=0\nJkondo1ch2=0\ng1=1\nB=0\nBx=0\nan1x=0.25\nan1y=0.25\nan1z=-0.15\n";
    write_text('param', "$kondo\n$extra");
    is(run_init(), 0, 'equal transverse anisotropies conserve the spin projection') or die read_text('init.log');
    my $seed = read_text('data');
    my ($ground) = $seed =~ /^e\n(\S+)$/m;
    # The local Hamiltonian is 0.25*S^2 - 0.4*Sz^2.
    ok(defined($ground) && abs($ground - 0.1) < 1e-12, 'the spin-one levels include the Cartesian anisotropies');
    my ($spin_z_squared) = $seed =~ /^sS1Z2\n(.*?)(?=^z\n)/ms;
    like($spin_z_squared // '', qr/^-2 -1 -2 -1\n1$/m, 'the empty-bath state with Sz=-1 has S1Z2=1');
    like($spin_z_squared // '', qr/^-2 1 -2 1\n0$/m, 'the empty-bath state with Sz=0 has S1Z2=0');
};

if ($full_symmetries) {
    subtest 'spin-up Majorana hopping preserves fermion parity' => sub {
        my $majorana = $params =~ s/^model=custom\.m$/model=SIAM\nvariant=MAJORANAUPDO/mr;
        $majorana =~ s/^symtype=QS$/symtype=P/m;
        $majorana =~ s/^(U|delta)=.*$/$1=0/mg;
        my $extra = "[extra]\nanodelta=0\nmajdeltado=0\n";
        write_text('param', "$majorana\n$extra\nmajdeltaup=0\n");
        is(run_init(), 0, 'ordinary hopping conserves fermion parity') or die read_text('init.log');
        # The two-orbital seed labels even parity -1 and odd parity 1.
        my $parity_energies = qr/^-1\n\d+\n(\S+).*?^1\n\d+\n(\S+)/ms;
        my ($even, $odd) = read_text('data') =~ $parity_energies;
        ok(defined($odd) && abs($even) < 1e-12 && $odd > 0.1, 'ordinary hopping places the ground state in the even sector');

        write_text('param', "$majorana\n$extra\nmajdeltaup=1\n");
        is(run_init(), 0, 'the spin-up Majorana hopping conserves fermion parity') or die read_text('init.log');
        ($even, $odd) = read_text('data') =~ $parity_energies;
        ok(defined($odd) && abs($even) < 1e-12 && abs($odd) < 1e-12,
            'equal normal and anomalous hopping gives a ground state in each parity sector');
    };

    subtest 'ISO exchange composite fermion' => sub {
        plan skip_all => 'ISO not compiled' unless $more_symmetries;
        my $kondo = $params =~ s/^model=custom\.m$/model=SIAM\nvariant=KONDO/mr;
        $kondo =~ s/^symtype=QS$/symtype=ISO/m;
        $kondo =~ s/^ops=.*$/ops=O_fxx/m;
        write_text('param', "$kondo\n[extra]\nJkondo=0.2\n");
        is(run_init(), 0, 'projected impurity gives an ISO exchange doublet') or die read_text('init.log');
        my $seed = read_text('data');
        my ($boundary) = $seed =~ /^f 0 0\n(.*?)(?=^e\n)/ms;
        my ($composite) = $seed =~ /^dO_fxx\n(.*?)(?=^z\n)/ms;
        my ($fermion) = ($boundary // '') =~ /^1 1 2 2\n(\S+)$/m;
        my ($exchange) = ($composite // '') =~ /^1 1 2 2\n(\S+)$/m;
        ok(defined($fermion) && abs($fermion) > 0.1 && defined($exchange) && abs($exchange / $fermion + 0.75) < 1e-12,
            'the signed singlet transition is -3/4 times the corresponding boundary matrix element');
    };

    subtest 'SDS current is twice the phase derivative' => sub {
        plan skip_all => 'SPSU2 not compiled' unless $more_symmetries;
        my $sds = $params =~ s/^model=custom\.m$/model=ONE\nvariant=SDS/mr;
        $sds =~ s/^symtype=QS$/symtype=SPSU2/m;
        $sds =~ s/^U=.*$/U=0/m;
        $sds =~ s/^delta=.*$/delta=0/m;
        $sds =~ s/^ops=.*$/ops=jc2/m;
        my $phase = -0.7;
        my $step = 1e-4;
        my @seeds;
        for my $value ($phase - $step, $phase, $phase + $step) {
            write_text('param', "$sds\nbcsgap1=0.07\nbcsgap2=-0.07\n\n[extra]\nphi=$value\n");
            is(run_init(), 0, "generates an SDS seed at phi=$value") or die read_text('init.log');
            push @seeds, read_text('data');
        }
        # This chain extends beyond the one-step physical oracle. Check every Z entry.
        my ($last) = $sds =~ /^Nmax=(\d+)$/m;
        my ($tables) = $seeds[1] =~ /^Z\n(.*)/ms;
        my @expected = map { $last, ($_) x ($last + 1) } (0.07, -0.07, 0, 0);
        is_deeply([map { 0 + $_ } split ' ', $tables // ''], \@expected, 'constant opposite gaps and zero anomalous hopping through Nmax');
        my ($lower) = $seeds[0] =~ /^e\n(\S+)$/m;
        my ($upper) = $seeds[2] =~ /^e\n(\S+)$/m;
        my ($current) = $seeds[1] =~ /^sjc2\n\d+\n1 1\n(\S+)/m;
        ok(defined($current) && $current < -1e-4, 'negative phase gives a nonvanishing negative ground-state current');
        ok(defined($lower) && defined($upper) && defined($current) && abs($current - ($upper - $lower) / $step) < 1e-8,
            'the signed ground-state current matches the derivative of the seed energy');
    };

    subtest 'two-channel Kondo impurity with a field along y' => sub {
        my $kondo = $params =~ s/^model=custom\.m$/model=ONEKONDO2CH\nvariant=FULLBY/mr;
        $kondo =~ s/^symtype=QS$/symtype=SU2/m;
        $kondo =~ s/^ops=.*$/ops=S1Y/m;
        my $extra = "[extra]\nspin1=1/2\nJkondo1=0\nJkondo1ch2=0\ng1=2\nB=0\nBx=0\nBy=0.1\nan1x=0\nan1y=0\nan1z=0\n";
        write_text('param', "$kondo\noptions=COMPLEX\n\n$extra");
        is(run_init(), 0, 'FULLBY accepts a transverse field in a bath-isospin seed') or die read_text('init.log');
        my $seed = read_text('data');
        my ($ground) = $seed =~ /^e\n(\S+)$/m;
        ok(defined($ground) && abs($ground + 0.1) < 1e-12, 'the field shifts the ground energy by -g1*By/2');
        my ($spin_y) = $seed =~ /^sS1Y\n\d+\n1 1\n\(([-+0-9.eE]+),/m;
        ok(defined($spin_y) && abs($spin_y + 0.5) < 1e-12, 'the ground state has S1Y=-1/2');

        write_text('param', "$kondo\n$extra");
        isnt(run_init(), 0, 'the transverse y field requires complex arithmetic');
        like(read_text('init.log'), qr/H with imaginary matrix elements requires options=COMPLEX/, 'reports the missing complex option');
        ok(!-e 'data', 'a real arithmetic error leaves no data');
    };

    subtest 'unequal exchange in the two-channel Kondo model' => sub {
        my $kondo = $params =~ s/^model=custom\.m$/model=KONDO2CH/mr;
        $kondo =~ s/^symtype=QS$/symtype=DBLISOSZ/m;
        $kondo =~ s/^ops=.*$/ops=I/m;
        write_text('param', "$kondo\n[extra]\nspin=1/2\nJkondo1=0.2\nJkondo2=0\nB=0\n");
        is(run_init(), 0, 'only the first bath channel couples to the spin') or die read_text('init.log');
        my $seed = read_text('data');
        my ($scale) = $seed =~ /^# SCALE (\S+)$/m;
        my ($screened) = $seed =~ /^1 2 1\n2\n(\S+) /m;
        my ($uncoupled) = $seed =~ /^2 1 1\n2\n(\S+) /m;
        ok(defined($screened) && abs($screened) < 1e-12, 'the first channel hosts the singlet ground state');
        ok(defined($scale) && defined($uncoupled) && abs($scale * $uncoupled - 0.15) < 1e-12,
            'the uncoupled second channel lies 3*Jkondo1/4 above the ground state');
    };

    subtest 'mirror parity of a coupled spin seed' => sub {
        my $mirror_params = $params =~ s/^symtype=QS$/symtype=QSLR/mr;
        $mirror_params =~ s/^ops=.*$/ops=S/m;
        write_text('param', $mirror_params);
        my $model = <<'MODEL';
def2ch[0];
lrchain = {f[1], f[0]};
MAKESPINKET = 1/2;
H = H0;
MODEL
        write_text('custom.m', $model);
        is(run_init(), 0, 'reflection leaves the impurity spin invariant') or die read_text('init.log');
        write_text('custom.m', $model . "H = H + nc[spinketbraI[1/2], number[f[0]]];\n");
        isnt(run_init(), 0, 'the coupled Hamiltonian must conserve mirror parity');
        like(read_text('init.log'), qr/H does not conserve mirror parity/, 'reports the broken reflection symmetry');
        ok(!-e 'data', 'a reflection error leaves no data');
    };
    subtest 'QST and QJ bath angular momentum' => sub {
        my $model = <<'MODEL';
def3ch[0];
H = H0 + Sum[number[f[ch]], {ch, {1, 0, -1}}]/10;
MODEL
        for my $symmetry (qw(QST QJ)) {
            my $angular_params = $params =~ s/^symtype=QS$/symtype=$symmetry/mr;
            $angular_params =~ s/^ops=.*$/ops=I/m;
            write_text('param', $angular_params);
            write_text('custom.m', $model);
            is(run_init(), 0, "$symmetry accepts a scalar bath potential") or die read_text('init.log');

            write_text('custom.m', $model . "H = H + number[f[1]];\n");
            isnt(run_init(), 0, "$symmetry rejects a potential on just one orbital");
            like(read_text('init.log'), qr/H does not conserve .*for symtype=$symmetry/, 'reports the broken symmetry');
            ok(!-e 'data', 'symmetry validation leaves no data');

            write_text('custom.m', "def3ch[1]; H = H0;\n");
            isnt(run_init(), 0, "$symmetry rejects a fermionic impurity");
            like(read_text('init.log'), qr/require zero fermionic impurity orbitals/, 'reports the seed scope');
            ok(!-e 'data', 'failed model validation leaves no data');
        }

        my $qst_params = $params =~ s/^symtype=QS$/symtype=QST/mr;
        $qst_params =~ s/^ops=.*$/ops=orbsigma_F/m;
        write_text('param', $qst_params);
        write_text('custom.m', $model);
        is(run_init(), 0, 'QST provides the bath orbital moment') or die read_text('init.log');
        my $default = read_text('data');
        like($default, qr/^oorbsigma_F$/m, 'writes an orbital triplet');
        write_text('custom.m', $model . <<'MODEL');
orbmomentz[F] = 2 orbmomentz[F];
orbmomentplus[F] = 2 orbmomentplus[F];
orbmomentminus[F] = conj[orbmomentplus[F]];
MODEL
        is(run_init(), 0, 'QST accepts orbital components from the model') or die read_text('init.log');
        isnt(read_text('data'), $default, 'the orbital triplet uses the supplied components');
    };

    subtest 'orbital projection metadata and Hamiltonian validation' => sub {
        my $tz_params = $params =~ s/^symtype=QS$/symtype=QSZTZ/mr;
        $tz_params =~ s/^ops=.*$/ops=I/m;
        my $model = <<'MODEL';
def3ch[1];
impuritybasis = {d[1]};
qsztzImpurityCharges = {d[1] -> -1};
H = H0 + gammaPolCh[3] hop[f[-1], d[1]];
MODEL
        write_text('param', $tz_params);
        write_text('custom.m', $model);
        is(run_init(), 0, 'indexed impurity couples to its matching Wilson channel') or die read_text('init.log');
        for my $case ([$model =~ s/^qsztzImpurityCharges.*\n//mr, qr/qsztzImpurityCharges must give one integer charge/, 'missing charge'],
                      [$model =~ s/-> -1/-> -1\/2/r, qr/qsztzImpurityCharges must give one integer charge/, 'fractional charge'],
                      [$model =~ s/(qsztzImpurityCharges = \{)d\[1\]/${1}d[2]/r, qr/orbital outside impuritybasis/, 'wrong charge key'],
                      [$model =~ s/hop\[f\[-1\], d\[1\]\]/hop[f[-1], d[]]/r, qr/orbital outside impuritybasis/, 'inactive impurity'],
                      [$model =~ s/hop\[f\[-1\]/hop[f[0]/r, qr/H does not conserve charge, spin projection and orbital projection/, 'orbital charge transfer']) {
            my ($source, $diagnostic, $description) = @$case;
            write_text('custom.m', $source);
            isnt(run_init(), 0, "$description is rejected");
            like(read_text('init.log'), $diagnostic, "$description is diagnosed");
            ok(!-e 'data', "$description leaves no data");
        }

        write_text('param', $tz_params =~ s/^symtype=QSZTZ$/symtype=QSTZ/mr);
        write_text('custom.m', <<'MODEL');
def3ch[1];
qstzImpurityCharges = {d[] -> 100000000};
H = H0 + spinspin[d[], f[0]];
MODEL
        is(run_init(), 0, 'QSTZ spin exchange conserves Tz at large orbital charges') or die read_text('init.log');
        like(read_text('data'), qr/^-?\d+ \d+ 200000002$/m, 'Tz is the unshifted sum of occupied orbital charges');
    };

    subtest 'spinless channel occupations' => sub {
        my $sl3_params = $params =~ s/^symtype=QS$/symtype=SL3/mr;
        my $model = <<'MODEL';
def3ch[3];
H = H0 + gammaPolCh[1] hop[f[0], d[]] + gammaPolCh[2] hop[f[1], a[]] + gammaPolCh[3] hop[f[2], b[]];
MODEL
        write_text('param', "$sl3_params\nspinless=true\n");
        write_text('custom.m', $model);
        is(run_init(), 0, 'SL3 groups impurity and Wilson occupations') or die read_text('init.log');
        my $seed = read_text('data');
        like($seed, qr/^3 \d+ 27\n/m, 'two orbitals per channel give three occupations per channel');
        like($seed, qr/^2 2 2\n1\n/m, 'the filled seed has two particles in each channel');

        write_text('custom.m', $model . "H = H + hop[f[0], a[]];\n");
        isnt(run_init(), 0, 'SL3 rejects interchannel hopping');
        like(read_text('init.log'), qr/H does not conserve the charge of each channel for symtype=SL3/, 'reports channel charge transfer');
        ok(!-e 'data', 'channel charge transfer leaves no data');
    };

    subtest 'mirror layout and Hamiltonian validation' => sub {
        my $lr_params = $params =~ s/^symtype=QS$/symtype=QSLR/mr;
        my $model = <<'MODEL';
def2ch[1];
lrchain = {f[0], d[], f[1]};
H = H0 + H1 + Hc;
MODEL
        write_text('param', $lr_params);
        write_text('custom.m', $model);
        is(run_init(), 0, 'mirror-symmetric local model succeeds') or die read_text('init.log');

        my $duplicate = $model =~ s/f\[1\]/f[0]/r;
        my $wrong_reflection = $model =~ s/d\[\], f\[1\]/f[1], d[]/r;
        for my $case ([$duplicate, qr/lrchain must contain each orbital once/, 'duplicate orbital'],
                      [$wrong_reflection, qr/lrchain must reflect each Wilson site/, 'invalid Wilson reflection'],
                      [$model . "H = H + number[f[0]];\n", qr/H does not conserve mirror parity/, 'asymmetric Hamiltonian']) {
            my ($source, $diagnostic, $description) = @$case;
            write_text('custom.m', $source);
            isnt(run_init(), 0, "$description is rejected");
            like(read_text('init.log'), $diagnostic, "$description is diagnosed");
            ok(!-e 'data', "$description leaves no data");
        }

        write_text('custom.m', $model);
        my $pairing_params = $lr_params =~ s/^symtype=QSLR$/symtype=SPU1LR/mr;
        write_text('param', "$pairing_params\nbcsgap1=0.1\nbcsgap2=0.2\n");
        isnt(run_init(), 0, 'unequal channel gaps are rejected');
        like(read_text('init.log'), qr/Mirror symmetry requires equal pairing/, 'unequal gaps are diagnosed');
        ok(!-e 'data', 'unequal gaps leave no data');
    };

    subtest 'separate channel quantum numbers' => sub {
        my $dbl_params = $params =~ s/^symtype=QS$/symtype=DBLQSZ/mr;
        my $model = <<'MODEL';
def2ch[2];
lrchain = {f[0], a[], d[], f[1]};
Hc = gammaPolCh[1] hop[f[0], a[]] + gammaPolCh[2] hop[f[1], d[]];
H = H0 + H1 + Ha + Hc + spinspin[d[], a[]]/10;
MODEL
        write_text('param', $dbl_params);
        write_text('custom.m', $model);
        is(run_init(), 0, 'DBLQSZ respects impurity channel assignments') or die read_text('init.log');

        write_text('custom.m', $model =~ s/^lrchain .*\n//mr);
        isnt(run_init(), 0, 'hybridization across the assigned channels is rejected');
        like(read_text('init.log'), qr/H does not conserve the charge of each channel/, 'diagnoses charge transfer');
        ok(!-e 'data', 'charge transfer leaves no data');

        write_text('custom.m', $model =~ s/f\[0\], a\[\], d\[\], f\[1\]/f[1], a[], d[], f[0]/r);
        isnt(run_init(), 0, 'Wilson sites cannot swap their channel labels');
        like(read_text('init.log'), qr/lrchain must keep each Wilson site in its channel/, 'diagnoses misplaced Wilson sites');
        ok(!-e 'data', 'invalid assignments leave no data');

        my $iso_params = $dbl_params =~ s/^delta=.*$/delta=0/mr;
        $iso_params =~ s/^ops=.*$/ops=q_d^2/m;
        write_text('custom.m', $model);
        for my $symmetry (qw(DBLSU2 DBLISOSZ)) {
            write_text('param', $iso_params =~ s/^symtype=DBLQSZ$/symtype=$symmetry/mr);
            is(run_init(), 0, "$symmetry supports particle-hole-symmetric impurity groups") or die read_text('init.log');
        }
    };
}

subtest 'constant gaps index physical channels in polarized baths' => sub {
    plan skip_all => 'SPU1 not compiled' unless $more_symmetries;
    my $base = "[param]\nsymtype=SPU1\npolarized=true\nband=flat\nbandrescale=2\nNmax=2\n";
    my $one = "${base}model=CLEAN\ntri=old\n";
    write_text('param', "${one}bcsgap=0.125\n");
    is(run_init(), 0, 'scalar reference') or die read_text('init.log');
    my $scalar = read_text('data');
    write_text('param', "${one}bcsgap1=0.125\n");
    is(run_init(), 0, 'one physical channel needs only bcsgap1') or die read_text('init.log');
    is(read_text('data'), $scalar, 'numbered gap gives the same seed and both spin tables as a global gap');
    write_text('param', "${one}bcsgap=0.125\nbcsgap1=-0.5\nbcsgap2=0\n");
    isnt(run_init(), 0, 'scalar and physical channel gaps are mutually exclusive');
    like(read_text('init.log'), qr/not both/, 'diagnostic identifies mixed gap settings');
    ok(!-e 'data', 'rejection leaves no data');
    write_text('param', "${one}bcsgap1=0\nbcsgap2=0.1\n");
    isnt(run_init(), 0, 'one polarized channel cannot accept a second nonzero gap');
    like(read_text('init.log'), qr/bcsgap2.*physical channel/, 'diagnostic identifies bcsgap2');
    ok(!-e 'data', 'rejection leaves no data');

    my $two = "${base}model=ZERO\ntri=cpp\nbcsgap1=0.125\nbcsgap2=-0.375\n";
    write_text('param', "${two}bcsgap3=0.0\n");
    is(run_init(), 0, 'two physical gaps with deferred normal chain') or die read_text('init.log');
    my $seed = read_text('data');
    my @expected = map { [($_) x 3] } (0.25, -0.75, 0.25, -0.75, (0) x 4);
    is_deeply([tables($seed, 'Z', 8)], \@expected, 'all sites carry scaled [A,B,A,B] gaps followed by zero anomalous hoppings');

    for my $global ('', "bcsgap=0.25\n") {
        write_text('param', "${two}${global}bcsgap3=0.125\n");
        isnt(run_init(), 0, 'spin-down set is not a third physical channel' . ($global ? ', even with a scalar gap' : ''));
        like(read_text('init.log'), qr/bcsgap3.*physical channel/, 'diagnostic identifies the extra key');
        ok(!-e 'data', 'invalid gap leaves no data');
    }
};

chdir '/' or die "chdir: $!";
done_testing();
