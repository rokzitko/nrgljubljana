#!/usr/bin/env perl
# Settings that would give wrong or missing results: errors and warnings of nrg, and the hints in the
# error messages of nrginit++.
use strict;
use warnings;
use File::Spec;
use File::Temp qw(tempdir);
use FindBin qw($Bin);
use lib $Bin;
use NativeData qw(join_sections);
use Test::More;

my ($initializer, $nrg) = map { File::Spec->rel2abs($_) } @ARGV[0, 1];
my $more_symmetries = $ARGV[2] // 1;
my $workdir = tempdir(CLEANUP => 1);
chdir $workdir or die "$workdir: $!";

sub write_file {
    my ($name, $text) = @_;
    $text = join_sections($text) if $name eq 'param';
    open my $out, '>', $name or die "$name: $!";
    print {$out} $text;
    close $out or die "$name: $!";
}

sub run {
    my ($program) = @_;
    my $status = system("'$program' > log 2>&1");
    open my $in, '<', 'log' or die "log: $!";
    my $log = do { local $/; <$in> };
    return ($status, $log);
}

my $anderson = "[extra]\nU=0.1\nGamma=0.1\ndelta=0\n\n";
my $without_T = "$anderson\[param]\nmodel=SIAM\nLambda=3\nNmax=2\nkeep=1000\nops=A_d n_d\n";
our $common = "${without_T}T=0.05\n";

# nrg. The first element of each case is added to param after data has been generated.
sub solver {
    my ($title, $settings, $failure, $expected) = @_;
    write_file('param', "$common$settings");
    my ($status, $log) = run($nrg);
    ok($failure ? $status != 0 : $status == 0, "$title: " . ($failure ? 'refused' : 'accepted')) or diag($log =~ s/.*(?=(.*\n){3}\z)//sr);
    if (defined $expected) { like($log, $expected, "$title: message"); }
    else { unlike($log, qr/WARNING: (?:spec|fdmexpvn)/, "$title: no warning"); }
}

write_file('param', "${common}symtype=QS\n");
is((run($initializer))[0], 0, 'QS seed');
solver('valid spectrum', "symtype=QS\nspecd=A_d-A_d\nspecs=n_d-n_d\nfdm=true\nfdmexpv=true\n", 0);
solver('spectrum without algorithm', "symtype=QS\nspecd=A_d-A_d\n", 1, qr/require an algorithm: set fdm=true/);
solver('fdmexpv is not an algorithm for spectra', "symtype=QS\nspecd=A_d-A_d\nfdmexpv=true\n", 1, qr/require an algorithm/);
{
    local $common = $without_T;
    solver('no method that uses T', "symtype=QS\n", 0);
    solver('spectrum without T', "symtype=QS\nspecd=A_d-A_d\nfdm=true\n", 1, qr/fdm=true requires the temperature: set T in the \[param\] section/);
    solver('expectation values without T', "symtype=QS\nfdmexpv=true\n", 1, qr/fdmexpv=true requires the temperature/);
}
solver('conductance needs no algorithm', "symtype=QS\nspecgt=A_d-A_d\n", 0);
solver('rescaled seed with absolute=true', "symtype=QS\nabsolute=true\n", 1, qr/absolute=true requires data_has_rescaled_energies=false/);
solver('unknown operator', "symtype=QS\nspecd=A_d-A_d self_d-A_d\nfinite=true\n", 0, qr/WARNING: specd: no operators in data match self_d-A_d;/);
solver('operator of another type', "symtype=QS\nspect=n_d-n_d\nfdm=true\n", 0, qr/WARNING: spect: no operators in data match n_d-n_d;/);
{
    open my $in, '<', 'log' or die "log: $!";
    is(scalar(grep { /WARNING: spect:/ } <$in>), 1, 'one warning for two sweeps');
}
solver('fdmexpvn beyond the chain', "symtype=QS\nfdmexpv=true\nfdmexpvn=2\n", 0, qr/WARNING: fdmexpvn=2 is outside the calculated shells 0 to 1;/);
write_file('param', "${common}symtype=QS\nNinit=1\n");
is((run($initializer))[0], 0, 'QS seed with two Wilson orbitals');
solver('fdmexpvn before the first shell', "symtype=QS\nNinit=1\nfdmexpv=true\nfdmexpvn=0\n", 0, qr/WARNING: fdmexpvn=0 is outside the calculated shells 1 to 1;/);
for (['fdmexpvn=Ninit', "fdmexpvn=1\n"], ['default fdmexpvn', '']) {
    my ($title, $setting) = @$_;
    unlink 'customfdm';
    solver($title, "symtype=QS\nNinit=1\nfdmexpv=true\n$setting", 0);
    open my $in, '<', 'customfdm' or die "customfdm: $!";
    is(scalar(grep { !/^#/ } <$in>), 1, "$title: customfdm with one row");
}

# Values that cannot be parsed
for my $case (['keepmin=1e3', qr/Invalid parameter keepmin: Lexical cast \[1e3\] failed\./], ['hardgap=ja', qr/hardgap: Invalid boolean value \[ja\];/]) {
    my ($setting, $expected) = @$case;
    write_file('param', "${common}symtype=QS\n$setting\n");
    my ($status, $log) = run($initializer);
    ok($status != 0, "nrginit++ with $setting: refused");
    like($log, $expected, "nrginit++ with $setting: message");
}

# Settings that do not fit the data file or each other
write_file('param', "${common}symtype=QS\n");
is((run($initializer))[0], 0, 'QS seed');
solver('symtype of another data file', "symtype=QSZ\n", 1, qr/param has symtype=QSZ, but data was generated for symtype=QS\./);
solver('routine for complex matrices', "symtype=QS\ndiag=zheev\n", 1, qr/diag=zheev is not available for real matrix elements; expected one of default, dsyev,/);
solver('strategy with a comment', "symtype=QS\nstrategy=kept # default\n", 1, qr/Unknown strategy=kept # default; expected kept or all/);
solver('exponent in an integer', "symtype=QS\nkeepmin=1e3\n", 1, qr/Invalid parameter keepmin: Lexical cast \[1e3\] failed\./);
solver('comment after a number', "symtype=QS\nkeepenergy=8 # energy units\n", 1, qr/Invalid parameter keepenergy: Lexical cast \[8 # energy units\] failed\./);
solver('boolean value', "symtype=QS\nfdmexpv=ja\n", 1, qr{Invalid parameter fdmexpv: Invalid boolean value \[ja\]; expected yes/no, true/false, or 1/0\.});
solver('tri=cpp without the tables of the band', "symtype=QS\ntri=cpp\n", 1, qr/tri=cpp requires the tables of the discretized band/);
solver('FDM in a Floquet calculation', "symtype=QS\nfloquet=true\nfdmexpv=true\n[extra]\nOmega=1\n", 1, qr/floquet=true does not support fdm, fdmgt, fdmls, fdmmats and fdmexpv\./);

# Output files that cannot be written: nonzero status and no DONE.
unlink 'DONE', 'td';
mkdir 'td' or die "td: $!";
solver('output file that cannot be opened', "symtype=QS\n", 1, qr/td/);
ok(!-e 'DONE', 'no DONE without the output files');
rmdir 'td' or die "td: $!";

# nrginit++
{
    # The number of energy intervals mMAX has to exceed Nmax/2, the length of the chain in units of Lambda.
    my $chain = "$anderson\[param]\nsymtype=QS\nmodel=SIAM\nLambda=2\nNmax=20\nops=n_d\n";
    my $small = qr/mMAX=\d+ is (?:too )?small for Nmax/;
    for my $case (['default', '', undef], ['sufficient', "mMAX=30\n", undef],
                  ['small', "mMAX=16\n", qr/WARNING: mMAX=16 is small for Nmax=20: .* of the order of 3\.9e-03\. Use mMAX>=28 for an error of 1e-6\./],
                  ['too small', "mMAX=10\n", qr/WARNING: mMAX=10 is too small for Nmax=20: .* of the order of 2\.5e-01\. Use mMAX>=28 for an error of 1e-6\./]) {
        my ($title, $setting, $expected) = @$case;
        write_file('param', "$chain$setting");
        my ($status, $log) = run($initializer);
        is($status, 0, "mMAX $title: accepted") or diag($log);
        if (defined $expected) { like($log, $expected, "mMAX $title: message"); }
        else { unlike($log, $small, "mMAX $title: no message"); }
    }
}

sub initializer_refuses {
    my ($title, $param, $model, $expected) = @_;
    write_file('param', $param);
    write_file('model.m', $model);
    my ($status, $log) = run($initializer);
    isnt($status, 0, "$title: refused");
    like($log, $expected, "$title: message");
}

my $local = "[param]\nsymtype=QS\nmodel=model.m\nLambda=2\nNmax=2\nops=";
my $indexed = "def1ch[1];\nimpuritybasis={d[1]};\nH = H0 + 0.1 number[d[1]] + 0.2 hop[f[0], d[1]];\n";
for my $name (qw(n_d A_d n_d^2)) {
    initializer_refuses("$name with impuritybasis", "$local$name\n", $indexed,
        qr/The built-in definition of \Q$name\E uses the orbitals d\[\], a\[\], b\[\]\. .* mtSingletOp\["n1", number\[d\[1\]\]\]/);
}
# The definitions recommended in the message
write_file('modeloperators.m', "mtSingletOp[\"n1\", number[d[1]]];\nmtDoubletOp[\"A1\", d[1]];\n");
write_file('param', "${local}n1 A1 n_f\n");
is((run($initializer))[0], 0, 'local definitions with impuritybasis') and do {
    open my $in, '<', 'data' or die "data: $!";
    is(scalar(grep { /^(?:sn1|dA1|sn_f)$/ } <$in>), 3, 'three operators in data');
};
unlink 'modeloperators.m';

for my $condition ('eps > 0', 'eps > 0 && U > 0', '!(eps < 0)') {
    initializer_refuses("If[$condition]", "${local}n_d\n[extra]\neps=0.1\n", "def1ch[1];\nH1 = If[$condition, eps, 0] number[d[]];\nH = H0 + H1;\n",
        qr/The parameter eps is symbolic; use extraeps for its value in \[extra\]/);
}
write_file('model.m', "def1ch[1];\nH1 = If[extraeps > 0, eps, 0] number[d[]];\nH = H0 + H1;\n");
is((run($initializer))[0], 0, 'If[extraeps > 0]');

if ($more_symmetries) {
    for my $symtype (qw(P NONE)) {
        for my $name (qw(A_d A_f)) {
            initializer_refuses("$name in $symtype", "$anderson\[param]\nsymtype=$symtype\nmodel=SIAM\nLambda=2\nNmax=2\nops=$name\n", '',
                qr/unsupported observable $name; for symtype=$symtype request ${name}_u and ${name}_d/);
        }
        write_file('param', "$anderson\[param]\nsymtype=$symtype\nmodel=SIAM\nLambda=2\nNmax=2\nops=A_d_u A_d_d A_f_u A_f_d\n");
        is((run($initializer))[0], 0, "$symtype operators for one spin");
    }
}
initializer_refuses('unknown operator', "$anderson\[param]\nsymtype=QS\nmodel=SIAM\nLambda=2\nNmax=2\nops=n_d nosuch\n", '', qr/unsupported observable nosuch$/m);
chdir File::Spec->rootdir();
done_testing();
