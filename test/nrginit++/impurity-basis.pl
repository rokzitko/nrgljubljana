#!/usr/bin/env perl
# impuritybasis with several orbitals: a two-orbital model written with the indexed orbitals d[1], d[2] and
# impuritybasis = {d[1], d[2]} gives the seed of the same model written with the declared orbitals d[], a[], also in
# the order impuritybasis sets; and the malformed lists are refused.
use strict;
use warnings;
use File::Spec;
use File::Temp qw(tempdir);
use FindBin qw($Bin);
use Test::More;

my ($initializer) = File::Spec->rel2abs($ARGV[0]);
sub read_text {
    my ($path) = @_;
    open my $in, '<', $path or die "$path: $!";
    local $/;
    return <$in>;
}
sub write_text {
    my ($path, $contents) = @_;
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
write_text('param', <<'PARAM');
[extra]
U=0.5
delta=0.1
Gamma=0.1

[param]
symtype=QS
model=two.m
tri=old
tridiag_method=lanczos
band=flat
discretization=Z
Lambda=2.0
Nmax=4
keep=100
ops=n_1 n_2 n_1n_2 A_1 A_2
PARAM

# The model and its operators with the two impurity orbitals given as one and two.
sub model {
    my ($one, $two, $basis) = @_;
    return ($basis ? "def2ch[2];\nimpuritybasis = $basis;\n" : "def2ch[2];\n")
      . "H = H0 + U hubbard[$one] + U/2 hubbard[$two] + delta number[$one] - delta number[$two]\n"
      . "  + 3/10 hop[$one, $two] - 1/5 spinspin[$one, $two] + gammaPolCh[1] hop[f[0], $one] + gammaPolCh[2] hop[f[1], $two];\n";
}
sub operators {
    my ($one, $two) = @_;
    return "Join[mtSingletOp[\"n_1\", number[$one]], mtSingletOp[\"n_2\", number[$two]],\n"
      . "  mtSingletOp[\"n_1n_2\", nc[number[$one], number[$two]]], mtDoubletOp[\"A_1\", $one], mtDoubletOp[\"A_2\", $two]]\n";
}
sub seed {
    my ($one, $two, $basis) = @_;
    write_text('two.m', model($one, $two, $basis));
    write_text('modeloperators.m', operators($one, $two));
    unlink 'data';
    is(run_init(), 0, "the model with $one, $two" . ($basis ? " and impuritybasis $basis" : '')) or diag read_text('init.log');
}

sub same_seed {
    my ($one, $two, $basis, $name) = @_;
    seed($one, $two, $basis);
    # Preserve signs, labels and sector order; allow roundoff in the diagonalization.
    is(system($^X, "$Bin/../mycomp.pl", '--check-comments', '--atol', '1e-13', '--rtol', '0', 'declared.data', 'data'), 0, $name);
}

seed('d[]', 'a[]');
ok(-s 'data', 'the declared orbitals give a seed');
rename 'data', 'declared.data' or die "rename data: $!";
same_seed('d[1]', 'd[2]', '{d[1], d[2]}', 'indexed orbitals in impuritybasis give the same seed');
same_seed('d[2]', 'd[1]', '{d[2], d[1]}', 'impuritybasis sets the order of the impurity orbitals');
same_seed('d[7]', 'd[-3]', '{d[7], d[-3]}', 'any integer labels');
same_seed('d[]', 'a[]', '{d[], a[]}', 'the declared orbitals listed in impuritybasis');

sub refused {
    my ($basis, $model, $pattern, $name) = @_;
    write_text('two.m', $model // model('d[1]', 'd[2]', $basis));
    write_text('modeloperators.m', operators('d[1]', 'd[2]'));
    isnt(run_init(), 0, $name);
    like(read_text('init.log'), $pattern, "$name: the message");
}
refused('{d[1]}', undef, qr/impuritybasis must contain the declared impurity orbitals/, 'one entry for two orbitals');
refused('{d[1], d[1]}', undef, qr/impuritybasis must not repeat an orbital/, 'a repeated entry');
refused('{f[0], d[1]}', undef, qr/impuritybasis must contain only impurity orbitals/, 'a Wilson orbital');
refused('{d[1], d[3]}', undef, qr/outside impuritybasis/, 'an orbital of the model not listed');
refused(undef, model('d[1]', 'd[2]'), qr/outside impuritybasis/, 'indexed orbitals without impuritybasis');

done_testing();
