use strict;
use warnings;
use File::Copy qw(copy);
use File::Spec;
use File::Temp qw(tempdir);
use FindBin qw($Bin);
use List::Util qw(max);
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

sub operator_block {
    my ($data, $tag) = @_;
    my ($block) = $data =~ /^\Q$tag\E\n(.*?)(?=^[A-Za-z]|\z)/ms;
    die "Missing operator $tag" unless defined $block;
    return $block;
}

my $base = "[param]\nNmax=4\nLambda=2\nz=0.37\ntri=old\nmodel=model.m\n";

subtest 'mixed QS Kondo-lattice seed and template' => sub {
    my $parameters = $base . "symtype=QS\nops=SdSk A_d self_d SigmaHd O_d\n";
    my $extra = "[extra]\nGamma=0\nspin=1/2\nJK=1\nU1=0\n";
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

subtest 'user-defined operators and a composed basis projection' => sub {
    my $param = $base . "symtype=QS\nops=A_f sigma_f probe probeSpin\n";
    write_file('modeloperators.m', <<'OPERATORS');
spinor[action_, s_, op_[j___]] := With[{v = {op[action,j,UP], op[action,j,DO]}},
  (PauliZ . PauliZ . v)[[If[s == UP,1,2]]]];
mtSingletOp["unrequested", number[f[2]]];
texportable = Join[{{"dprobe"}}, ireducTable[spinor[#1,#2,f[0]]&],
  {{"tprobeSpin"}}, ireducsigmaTable[f[0]]];
OPERATORS
    for my $phase ('1', 'I') {
        write_file('param', $param . ($phase eq 'I' ? "options=COMPLEX\n" : ""));
        write_file('model.m', "relative = $phase;\n" . <<'MODEL');
def1ch[2];
even = (d[#1,#2] + relative a[#1,#2])/Sqrt[2]&;
odd = (d[#1,#2] - relative a[#1,#2])/Sqrt[2]&;
BASISRULE = nc[projector0[even], projector1[odd]];
H = H0 + spinspin[f[0],odd] + hop[f[0],even];
MODEL
        my $data = initialize("rotated basis with phase $phase");
        cmp_ok(abs(ground($data) + 0.75), '<', 1e-12, 'projection retains the spin singlet and removes hopping to the empty orbital');
        my $sectors = levels($data);
        my $states = 0;
        for my $sector (keys %$sectors) {
            my (undef, $multiplicity) = split ' ', $sector;
            $states += $multiplicity * scalar(@{$sectors->{$sector}});
        }
        is($states, 8, 'one spin doublet and the bath Fock space are retained');
        for my $operators (['dprobe', 'dA_f'], ['tprobeSpin', 'tsigma_f']) {
            my ($custom, $reference) = @$operators;
            my ($custom_blocks) = $data =~ /^\Q$custom\E\n(.*?)(?=^[A-Za-z]|\z)/ms;
            my ($reference_blocks) = $data =~ /^\Q$reference\E\n(.*?)(?=^[A-Za-z]|\z)/ms;
            like($custom_blocks, qr/^[1-9]/, "$custom generates nonempty blocks");
            is($custom_blocks, $reference_blocks, "$custom matches the reference operator in the projected basis");
        }
    }

    my $data = read_data();
    write_file('model.m', 'def1ch[1]; H = H0; BASISRULE = number[d[]];');
    isnt(run($initializer), 0, 'a number operator with eigenvalue two is rejected as a projection');
    like(read_file('run.log'), qr/BASISRULE must be a projector/, 'reports the invalid basis rule');
    ok(!-e 'data', 'invalid basis rule leaves no data');
    unlink 'modeloperators.m' or die "unlink modeloperators.m: $!";

    write_file('param', $base . "symtype=QS\n");
    write_file('model.m', <<'MODEL');
def1ch[2];
rotated = (d[#1,#2] + a[#1,#2])/Sqrt[2]&;
BASISRULE = "projector1[rotated]";
MAKEPHONON = 1;
H = (H0 - energy projector1[rotated] + phononnumber[1]) //. {energy -> strength, strength -> 1};
MODEL
    $data = initialize('string projector on a rotated orbital alongside a phonon');
    cmp_ok(abs(ground($data) + 1), '<', 1e-12, 'projection applies in the tensor basis');
    my $states = 0;
    my $sectors = levels($data);
    for my $sector (keys %$sectors) {
        my (undef, $multiplicity) = split ' ', $sector;
        $states += $multiplicity * scalar(@{$sectors->{$sector}});
    }
    is($states, 64, 'the tensor basis retains both phonon states for each selected fermion state');
};

subtest 'stock single-oscillator observables' => sub {
    my @tags = qw(sacr saan snph snph^2 sph0 sph2 sph9 sdispl sdispl^2 sdisplq sdisplhop0 dM_d dN_d);
    my @names = map { substr($_, 1) } @tags;
    my $operators = join ' ', @names, map { "ref$_" } @names;
    my $anderson = "[extra]\nU=0.1\nGamma=0.1\ndelta=0\n";
    write_file('model.m', <<'MODEL');
def1ch[1];
MAKEPHONON = 1;
H = H0 + H1 + Hc + (1/3) phononnumber[2] + (1/10) nc[phononx[2], number[d[]]-1];
MODEL
    write_file('modeloperators.m', <<'OPERATORS');
xref = phononplus[2] + phononminus[2];
mtSingletOp["refacr", phononplus[2]];
mtSingletOp["refaan", phononminus[2]];
mtSingletOp["refnph", phononnumber[2]];
mtSingletOp["refnph^2", nc[phononnumber[2], phononnumber[2]]];
mtSingletOp["refph0", nc[ket[0], bra[0]]];
mtSingletOp["refph2", nc[ket[2], bra[2]]];
mtSingletOp["refph9", 0];
mtSingletOp["refdispl", xref];
mtSingletOp["refdispl^2", nc[xref, xref]];
mtSingletOp["refdisplq", nc[xref, number[d[]]-1]];
mtSingletOp["refdisplhop0", nc[xref, hop[d[], f[0]]]];
mtDoubletOp["refM_d", (nc[xref, d[#1, #2]])&];
mtDoubletOp["refN_d", (nc[xref, f[#1, 0, #2]])&];
OPERATORS
    write_file('param', $base . "symtype=QS\nops=$operators neven n_d\n$anderson");
    my $data = initialize('stock oscillator operators use the resolved cutoff');
    for my $tag (@tags) {
        my $name = substr($tag, 1);
        my $reference = substr($tag, 0, 1) . "ref$name";
        is(operator_block($data, $tag), operator_block($data, $reference), "$name matches its explicit definition");
    }
    is(operator_block($data, 'sneven'), operator_block($data, 'sn_d'), 'neven equals n_d for one impurity');
    unlink 'modeloperators.m' or die "unlink modeloperators.m: $!";

    subtest 'SPSU2 template carries the oscillator operators' => sub {
        plan skip_all => 'requires SYM_MORE' unless $pairing;
        my $param = $base . "symtype=SPSU2\nband=flat\nbcsgap=0.08\nops=@names\n";
        write_file('param', $param . $anderson);
        write_file('phonon-direct.data', initialize('direct SPSU2 oscillator seed'));
        write_file('param', $param . "options=GENERATE_TEMPLATE Nph=2\n$anderson");
        is(run($initializer), 0, 'write the SPSU2 oscillator template') or BAIL_OUT(read_file('run.log'));
        is(run($instantiate, '--template-dir', '.'), 0, 'instantiate the oscillator template') or BAIL_OUT(read_file('run.log'));
        is(system($^X, "$Bin/../nrginit/compare-degenerate-data.pl", '--sector-fields', '1', 'phonon-direct.data', 'data'),
            0, 'template reproduces the direct oscillator seed and matrices');
    };
};

subtest 'stock two-impurity observables' => sub {
    write_file('model.m', 'def1ch[2]; H = H0 + number[d[]]/5 - hop[d[], a[]]/4;');
    write_file('modeloperators.m', <<'OPERATORS');
even = ((d[#1, #2] + a[#1, #2])/Sqrt[2])&;
odd = ((d[#1, #2] - a[#1, #2])/Sqrt[2])&;
mtSingletOp["evenRef", number[even]];
mtSingletOp["oddRef", number[odd]];
mtTripletOp["spinRef", a[]];
OPERATORS
    write_file('param', $base . "symtype=QS\nops=neven nodd n_d n_a evenRef oddRef sigma_a spinRef\n");
    my $data = initialize('two-impurity occupations and spin triplet');
    is(operator_block($data, 'tsigma_a'), operator_block($data, 'tspinRef'), 'sigma_a uses the second impurity');
    my ($even, $odd, $dot, $side, $even_ref, $odd_ref) =
        map { [split ' ', operator_block($data, "s$_")] } qw(neven nodd n_d n_a evenRef oddRef);
    is_deeply([map { scalar @$_ } ($odd, $dot, $side, $even_ref, $odd_ref)], [(scalar @$even) x 5],
        'the singlets have matching matrix block dimensions');
    cmp_ok(max(map { abs($even->[$_] - $even_ref->[$_]) } 0 .. $#$even), '<', 1e-12, 'neven measures the symmetric orbital');
    cmp_ok(max(map { abs($odd->[$_] - $odd_ref->[$_]) } 0 .. $#$odd), '<', 1e-12, 'nodd measures the antisymmetric orbital');
    cmp_ok(max(map { abs($even->[$_] + $odd->[$_] - $dot->[$_] - $side->[$_]) } 0 .. $#$even),
        '<', 1e-12, 'neven plus nodd equals the two impurity occupations');
    unlink 'modeloperators.m' or die "unlink modeloperators.m: $!";

    subtest 'second-impurity pairing' => sub {
        plan skip_all => 'requires SYM_MORE' unless $pairing;
        write_file('param', $base . "symtype=SPSU2\nbcsgap=0.08\nops=pair_a pairRef\n");
        write_file('modeloperators.m', 'mtSingletOp["pairRef", nc[a[CR, UP], a[CR, DO]]];');
        $data = initialize('second-impurity pair creator in SPSU2');
        is(operator_block($data, 'spair_a'), operator_block($data, 'spairRef'), 'pair_a follows the legacy fermion order');
        unlink 'modeloperators.m' or die "unlink modeloperators.m: $!";
    };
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
    write_file('basis.m', 'bvc = {};');
    isnt(run($initializer), 0, 'a legacy basis assignment requires a native basis declaration');
    like(read_file('run.log'), qr/Native basis hooks require/, 'reports the required basis operation');
    ok(!-e 'data', 'an unsupported basis hook leaves no data');
};

subtest 'parity-matched oscillator basis' => sub {
    plan skip_all => 'requires SYM_MORE' unless $pairing;
    my $parameters = $base . "symtype=SPSU2\nbcsgap=0\n";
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
    ok(!-e 'data', 'failed projection leaves no data');
};

done_testing();
