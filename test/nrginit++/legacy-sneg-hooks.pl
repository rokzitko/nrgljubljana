use strict;
use warnings;
use File::Copy qw(copy);
use File::Spec;
use File::Temp qw(tempdir);
use FindBin qw($Bin);
use lib $Bin;
use NativeData qw(read_data);
use Test::More;

my ($initializer, $instantiate, $band_fixture) = map { File::Spec->rel2abs($_) } @ARGV[0 .. 2];
my ($full, $pairing) = @ARGV[3, 4];
my $workdir = tempdir(CLEANUP => 1);
chdir $workdir or die "$workdir: $!";

sub write_file {
    my ($path, $contents) = @_;
    open my $out, '>', $path or die "$path: $!";
    print {$out} $contents;
    close $out or die "$path: $!";
}

sub read_file {
    my ($path) = @_;
    open my $in, '<', $path or die "$path: $!";
    local $/;
    return <$in>;
}

sub run {
    my (@command) = @_;
    my $pid = fork // die "fork: $!";
    if (!$pid) {
        open STDOUT, '>', 'run.log' or die "run.log: $!";
        open STDERR, '>&', \*STDOUT or die "stderr: $!";
        exec @command or die "$command[0]: $!";
    }
    waitpid $pid, 0;
    return $?;
}

sub initialize {
    my ($message) = @_;
    is(run($initializer), 0, $message) or BAIL_OUT(read_file('run.log'));
    return read_data();
}

sub ground {
    my ($data) = @_;
    my ($energy) = $data =~ /^e\n(\S+)$/m;
    die 'Missing ground energy' unless defined $energy;
    return $energy;
}

sub levels {
    my ($data) = @_;
    my @lines = grep { !/^#/ && length } split /\n/, $data;
    my (undef, undef, $sectors) = split ' ', shift @lines;
    my %result;
    for (1 .. $sectors) {
        my ($sector, $dimension, $energies) = splice @lines, 0, 3;
        my @energies = split ' ', $energies;
        die "Bad seed dimension for $sector" unless @energies == $dimension;
        $result{$sector} = \@energies;
    }
    return \%result;
}

my $base = "[param]\nNmax=4\nLambda=2\nz=0.37\ntri=old\nmodel=model.m\n";

subtest 'mixed QS Kondo-lattice seed and template' => sub {
    my $parameters = $base . "symtype=QS\nGamma=0\nops=SdSk A_d self_d SigmaHd O_d\n";
    my $extra = "[extra]\nspin=1/2\nJK=1\nU1=0\n";
    write_file('model.m', <<'MODEL');
def1ch[1];
spin = ToExpression @ param["spin", "extra"];
sx = spinketbraX[spin]; sy = spinketbraY[spin]; sz = spinketbraZ[spin];
exchange = nc[sx, spinx[d[]]] + nc[sy, spiny[d[]]] + nc[sz, spinz[d[]]];
Hpot = JK exchange + U1 hubbard[d[]];
Himp = Hpot;
H = H0 + Himp + Hc;
MAKESPINKET = spin;
selfopd = (Chop @ Expand @ komutator[Hpot /. params, d[#1, #2]])&;
SigmaHd[s_] := antikomutator[selfopd[CR, s], d[AN, s]];
SigmaHdAvg := (SigmaHd[UP] + SigmaHd[DO])/2;
MODEL
    write_file('modeloperators.m', <<'OPERATORS');
If[calcopq["A_d"] && calcopq["SdSk"] && !calcopq["missing"],
  mtSingletOp["SdSk", exchange]
];
mtSingletOp["SigmaHd", SigmaHdAvg];
OPERATORS
    write_file('param', $parameters . $extra);
    my $data = initialize('a fermionic dot and localized spin share the QS seed');
    cmp_ok(abs(ground($data) + 0.75), '<', 1e-12, 'dot–spin singlet energy');
    like($data, qr/^sSdSk$/m, 'calcopq sees the original request after A_d registration');
    like($data, qr/^dself_d$/m, 'tensor-valued self-energy callback is exported');
    like($data, qr/^dO_d$/m, 'the spin-exchange doublet is exported');
    like($data, qr/^sSigmaHd$/m, 'the singlet self-energy moment is exported');
    my $sectors = levels($data);
    my ($scale) = $data =~ /^# SCALE (\S+)$/m;
    cmp_ok(abs($sectors->{'-1 3'}[-1] * $scale - 1), '<', 1e-12, 'singlet–triplet splitting');

    for my $file (qw(Delta.dat FSOL.dat FSOLNEG.dat)) {
        copy("$band_fixture/$file", $file) or die "$file: $!";
    }
    $parameters .= "band=asymode\ndos=Delta.dat\nsolpath=.\nbandrescale=1.5\n";
    write_file('param', $parameters . $extra);
    write_file('direct.data', initialize('direct QS seed with a tabulated hybridization'));
    write_file('param', $parameters . "options=GENERATE_TEMPLATE GENERATE_TEMPLATE_ALL\n" . $extra);
    is(run($initializer), 0, 'write the local QS template') or BAIL_OUT(read_file('run.log'));
    like(read_file('data.in'), qr/^# nrginit\+\+ QS local spin model$/m, 'marks native spin template');
    is(run($instantiate, '--template-dir', '.'), 0, 'instantiate with the tabulated chain') or BAIL_OUT(read_file('run.log'));
    is(system($^X, "$Bin/../nrginit/compare-degenerate-data.pl", '--sector-fields', '2', 'direct.data', 'data'),
        0, 'template and direct seeds agree on energies, operators and chain');
    unlink 'modeloperators.m' or die "modeloperators.m: $!";
};

subtest 'spin and oscillator tensor product' => sub {
    write_file('param', $base . "symtype=QSZ\noptions=Nph=1\nops=PRlast\n");
    write_file('model.m', <<'MODEL');
def1ch[0];
nph = ToExpression @ optionvalue["Nph"];
si = spinketbraI[1];
sz = ketbratensorproduct[spinketbraZ[1], phononid[nph]];
x = ketbratensorproduct[si, phononx[nph]];
PRlast = ketbratensorproduct[si, nc[ket[nph], bra[nph]]];
H = nc[sz, x];
MAKESPINKET = 1;
MAKEPHONONTENSOR = 1;
MODEL
    write_file('modeloperators.m', 'mtSingletOp["PRlast", PRlast];');
    my $data = initialize('spin and oscillator are independent local factors');
    my $sectors = levels($data);
    is_deeply([sort keys %$sectors], [sort ('-1 -1', '-1 1', '-1 3', '0 -2', '0 0', '0 2', '0 4', '1 -1', '1 1', '1 3')],
        'only the spin shifts the electronic sector labels');
    is(scalar @{$sectors->{'-1 1'}}, 2, 'oscillator doubles the spin-zero sector dimension');
    cmp_ok(abs(ground($data) + 1), '<', 1e-12, 'longitudinal spin–oscillator ground energy');
    like($data, qr/^sPRlast$/m, 'highest-occupation projector is exported');
    unlink 'modeloperators.m' or die "modeloperators.m: $!";
};

subtest 'spin six and legacy irreducible tables' => sub {
    plan skip_all => 'requires SYM_ALL' unless $full;
    write_file('param', $base . "symtype=U1\nops=hyb_f_u S2X\n");
    write_file('model.m', <<'MODEL');
def1ch[0];
H = 0;
H += spinketbraspinspin[{1/2, 6}];
Hhyb = nc[spinketbraZ[1/2, {1,0}], number[f[0]]];
MAKESPINKET = {1/2, 6};
MODEL
    write_file('modeloperators.m', <<'OPERATORS');
hybopf = (Chop @ komutator[Hhyb, f[#1, 0, #2]])&;
Module[{t = {}},
  If[calcopq["hyb_f_u"],
    AppendTo[t, {"dhyb_f_u"}];
    t = Join[t, ireducTable[hybopf, UP]];
  ];
  t
]
OPERATORS
    my $data = initialize('large spin exchange and U1 table callback');
    cmp_ok(abs(ground($data) + 3.5), '<', 1e-12, 'spin-six antiferromagnetic exchange energy');
    my $sectors = levels($data);
    is((sort { $a <=> $b } map { scalar @$_ } values %$sectors)[0], 26, 'both spin factors are present');
    like($data, qr/^dhyb_f_u\n[1-9]/m, 'legacy callback emits U1 doublet blocks');
    unlink 'modeloperators.m' or die "modeloperators.m: $!";
};

subtest 'spectator spin and finite charge ladder hooks' => sub {
    for my $case (
        ['basisSpectatorSpin[1]', 'spinketbraZ[1]', 'spectator spin'],
        ['basisChargeLadder[1]', 'chargenumber[1]', 'charge ladder'],
    ) {
        my ($hook, $energy, $name) = @$case;
        write_file('param', $base . "symtype=QS\nhook_basis=basis.m\n");
        write_file('basis.m', "$hook;\n");
        write_file('model.m', "def1ch[0]; H = $energy;\n");
        my $data = initialize($name);
        my $sectors = levels($data);
        is_deeply([sort keys %$sectors], ['-1 1', '0 2', '1 1'], "$name preserves the QS labels");
        is_deeply([map { scalar @$_ } values %$sectors], [3, 3, 3], "$name triples every sector");
        cmp_ok(abs(ground($data) + 1), '<', 1e-12, "$name spectrum");
    }
    my $ladder = read_data();
    write_file('basis.m', 'bvc = {};');
    isnt(run($initializer), 0, 'a legacy basis assignment requires a native basis declaration');
    like(read_file('run.log'), qr/Native basis hooks require/, 'reports the required basis operation');
    is(read_data(), $ladder, 'an unsupported basis hook preserves the seed');
};

subtest 'parity-matched oscillator basis' => sub {
    plan skip_all => 'requires SYM_MORE' unless $pairing;
    my $parameters = $base . "symtype=SPSU2\n";
    write_file('param', $parameters);
    write_file('model.m', 'def1ch[1]; H = hop[f[0], d[]];');
    write_file('direct.data', initialize('fermionic reference'));

    write_file('param', $parameters . "hook_basis=basis.m\n");
    write_file('basis.m', 'basisParityMatch[f[0]];');
    my $model = <<'MODEL';
def1ch[1];
MAKEPHONON = 2;
parity = phononid[2, {0, 1}];
flip = nc[ket[0,0], bra[0,1]] + nc[ket[0,1], bra[0,0]];
MODEL
    write_file('model.m', $model . 'H = nc[hop[f[0], d[]], flip];');
    my $matched = initialize('the auxiliary parity follows the Wilson-site occupation');
    is(system($^X, "$Bin/../nrginit/compare-degenerate-data.pl", '--sector-fields', '1', 'direct.data', 'data'),
        0, 'matching retains one copy of each state and dresses the boundary fermion');
    write_file('model.m', $model . 'H = hop[f[0], d[]];');
    isnt(run($initializer), 0, 'reject a Hamiltonian that leaves the projected space');
    like(read_file('run.log'), qr/H changes the matched local parity/, 'reports the parity mismatch');
    is(read_data(), $matched, 'failed projection preserves the published seed');
};

done_testing();
