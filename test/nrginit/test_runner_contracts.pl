#!/usr/bin/env perl
use strict;
use warnings;
use Cwd qw(abs_path);
use File::Copy qw(cp);
use File::Path qw(make_path);
use File::Temp qw(tempdir);
use Test::More;

my $source = abs_path(shift @ARGV // die "Usage: $0 SOURCE_DIR\n");
my $work = tempdir(CLEANUP => 1);
my $runner_dir = "$work/source/test/nrginit";
make_path("$work/source/nrginit", $runner_dir, "$work/fixture/ref", "$work/run");
# Keep the launcher's ../../nrginit lookup inside the mock source tree.
cp("$source/test/nrginit/run", "$runner_dir/run") or die "copy test launcher: $!";
symlink "$source/test/compare-ignoresigns.pl", "$work/source/test/compare-ignoresigns.pl" or die "symlink comparator: $!";

sub write_file {
    my ($path, $text) = @_;
    open my $out, '>', $path or die "$path: $!";
    print {$out} $text;
    close $out or die "$path: $!";
}

# A private fake source tree keeps the installed/local initializer untouched.
write_file("$work/source/nrginit/nrginit", <<'SH');
#!/bin/sh
set -eu
touch producer-ran
if [ "${NRG_INIT_NO_USER_MODULES:-}" = 1 ]; then touch producer-isolated; fi
case "${1:-$MOCK_MODE}" in
  no-output) ;;
  primary-only) cp "$MOCK_REF/$MOCK_PRIMARY" "$MOCK_PRIMARY" ;;
  complete) cp "$MOCK_REF/$MOCK_PRIMARY" "$MOCK_PRIMARY"; cp "$MOCK_REF/ham_1" ham_1 ;;
  *) exit 2 ;;
esac
SH
chmod 0755, "$work/source/nrginit/nrginit" or die "chmod: $!";
chdir "$work/run" or die "chdir: $!";
delete $ENV{NRG_INIT_NO_USER_MODULES};

for my $primary (qw(data data.in)) {
    unlink "$work/fixture/ref/data", "$work/fixture/ref/data.in";
    write_file("$work/fixture/ref/$primary", "1.0\n");
    write_file("$work/fixture/ref/ham_1", "2.0\n");
    local $ENV{MOCK_REF} = "$work/fixture/ref";
    local $ENV{MOCK_PRIMARY} = $primary;
    for my $mode (qw(no-output primary-only complete)) {
        write_file('data', "1.0\n");
        write_file('data.in', "1.0\n");
        write_file('ham_1', "2.0\n");
        unlink 'producer-ran', 'producer-isolated';
        my $pid = fork();
        die "fork: $!" unless defined $pid;
        if (!$pid) {
            open STDOUT, '>', 'runner.log' or die $!;
            open STDERR, '>&', \*STDOUT or die $!;
            exec 'bash', "$source/test/nrginit/runtest", "$work/source", "$work/fixture", $mode;
            die "exec: $!";
        }
        waitpid($pid, 0);
        my $status = $?;
        ok(-e 'producer-ran', "$primary $mode producer ran successfully");
        ok(-e 'producer-isolated', "$primary $mode launcher sets NRG_INIT_NO_USER_MODULES=1");
        if ($mode eq 'complete') {
            is($status, 0, "$primary accepts fresh complete outputs");
        } else {
            isnt($status, 0, "$primary rejects $mode despite seeded stale outputs");
            ok(!-e 'ham_1', "$primary stale auxiliary output removed");
            ok(!-e $primary, "$primary stale primary removed") if $mode eq 'no-output';
        }
    }
}
{
    unlink "$work/fixture/ref/data.in";
    write_file("$work/fixture/ref/data", "1.0\n");
    local $ENV{MOCK_REF} = "$work/fixture/ref";
    local $ENV{MOCK_PRIMARY} = 'data';
    my @native = ('bash', "$source/test/nrginit++/run", "$work/source", "$work");
    my @initialize = ("$work/source/nrginit/nrginit", 'seed', $^X, '-e', 'exit(-s $ARGV[0] ? 0 : 1)');
    for my $mode (qw(no-output complete)) {
        local $ENV{MOCK_MODE} = $mode;
        write_file('data', "1.0\n");
        unlink 'producer-ran';
        my $status = system(@native, "$work/fixture", @initialize);
        ok(-e 'producer-ran', "native $mode producer ran");
        is($status == 0, $mode eq 'complete', "native $mode requires fresh data");
        ok(!-e 'data', 'native stale seed removed') if $mode eq 'no-output';
    }
    local $ENV{MOCK_MODE} = 'no-output';
    unlink 'producer-ran';
    isnt(system(@native, "$work/run", @initialize), 0, 'native runner rejects source directory execution');
    ok(-s 'data' && !-e 'producer-ran', 'source seed is preserved');
}
chdir $source or die "restore cwd: $!";
done_testing();
