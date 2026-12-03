#!/usr/bin/env perl
use strict;
use warnings;
use List::Util qw(max sum);
use Test::More;

my ($path, $check_impurity) = @ARGV;
open my $data, '<', $path or die "$path: $!";
my @records = <$data>;
close $data or die "$path: $!";
my ($scale) = join('', @records) =~ /^# SCALE (\S+)$/m;
my @tokens = map { split ' ' } grep { !/^#/ } @records;
my ($channels, undef, $sector_count) = splice @tokens, 0, 3;
is($channels, 1, 'one physical channel');
my (%states, @energy);
for (1 .. $sector_count) {
    my ($q, $ss, $count) = splice @tokens, 0, 3;
    for (1 .. $count) {
        my $e = shift(@tokens) * $scale;
        my %multiplet;
        for (my $m = $ss - 1; $m >= 1 - $ss; $m -= 2) {
            $multiplet{$m} = scalar @energy;
            push @energy, $e;
        }
        push @{$states{"$q $ss"}}, \%multiplet;
    }
}
is(scalar @energy, 16, 'QS multiplets resolve the complete Fock space');

sub zero_matrix { return [map { [(0) x 16] } 1 .. 16]; }
sub expand_doublet {
    my ($blocks) = @_;
    my @creation = (zero_matrix(), zero_matrix());
    for (1 .. $blocks) {
        my ($bra_q, $bra_ss, $ket_q, $ket_ss) = splice @tokens, 0, 4;
        my $two_s = $ket_ss - 1;
        for my $bra (@{$states{"$bra_q $bra_ss"}}) {
            for my $ket (@{$states{"$ket_q $ket_ss"}}) {
                my $reduced = shift @tokens;
                for my $m (keys %$ket) {
                    for my $spin (0, 1) {
                        my $mu = 1 - 2 * $spin;
                        next unless exists $bra->{$m + $mu};
                        # <S,M; 1/2,mu/2 | S',M+mu/2> for the two spin couplings.
                        my $cg = $bra_ss > $ket_ss
                            ? sqrt(($two_s + $mu * $m + 2) / (2 * $ket_ss))
                            : -$mu * sqrt(($two_s - $mu * $m) / (2 * $ket_ss));
                        $creation[$spin][$bra->{$m + $mu}][$ket->{$m}] = $cg * $reduced;
                    }
                }
            }
        }
    }
    return @creation;
}

my ($label, $channel, $component, $blocks) = splice @tokens, 0, 4;
is("$label $channel $component", 'f 0 0', 'reduced Wilson-site fermion');
my @creation = expand_doublet($blocks);

my $anticommutator_error = 0;
for my $a (0, 1) {
    for my $b (0, 1) {
        for my $i (0 .. 15) {
            for my $j (0 .. 15) {
                my $value = sum(map {
                    $creation[$a][$_][$i] * $creation[$b][$_][$j] + $creation[$b][$i][$_] * $creation[$a][$j][$_]
                } 0 .. 15);
                my $target = ($a == $b && $i == $j) ? 1 : 0;
                $anticommutator_error = max($anticommutator_error, abs($value - $target));
            }
        }
    }
}
cmp_ok($anticommutator_error, '<', 1e-12, 'expanded fermion obeys the signed canonical anticommutator');

# Compare the second moment of the bath creation operator independently in
# the occupation basis. Seed energies are relative, so their shift cancels.
sub apply_fermion {
    my ($state, $mode, $create) = @_;
    return if (($state >> $mode) & 1) == $create;
    my $sign = 1;
    for my $lower (0 .. $mode - 1) {
        $sign *= -1 if ($state >> $lower) & 1;
    }
    return ($state ^ (1 << $mode), $sign);
}

my $hamiltonian = zero_matrix();
my $direct_creation = zero_matrix();
my $coupling = sqrt(2 * 0.1 / (4 * atan2(1, 1)));
for my $state (0 .. 15) {
    my $nd = (($state >> 2) & 1) + (($state >> 3) & 1);
    $hamiltonian->[$state][$state] = 0.1 * $nd + 0.5 * ($nd - 1)**2;
    my ($target, $sign) = apply_fermion($state, 0, 1);
    $direct_creation->[$target][$state] = $sign if defined $target;
    for my $pair ([0, 2], [2, 0], [1, 3], [3, 1]) {
        my ($from, $to) = @$pair;
        my ($intermediate, $remove) = apply_fermion($state, $from, 0);
        next unless defined $intermediate;
        my ($final, $add) = apply_fermion($intermediate, $to, 1);
        $hamiltonian->[$final][$state] += $coupling * $add * $remove if defined $final;
    }
}
my ($seed_moment, $direct_moment) = (0, 0);
for my $i (0 .. 15) {
    for my $j (0 .. 15) {
        $seed_moment += (($energy[$i] - $energy[$j]) * $creation[0][$i][$j])**2;
        my $commutator = sum(map {
            $hamiltonian->[$i][$_] * $direct_creation->[$_][$j] - $direct_creation->[$i][$_] * $hamiltonian->[$_][$j]
        } 0 .. 15);
        $direct_moment += $commutator**2;
    }
}
cmp_ok(abs($seed_moment - $direct_moment), '<', 1e-12, 'bath fermion second moment agrees with direct Fock matrices');

if ($check_impurity) {
    my @impurity;
    while (@tokens) {
        my $label = shift @tokens;
        last if $label eq 'z' || $label eq 'T';
        my $count = shift @tokens;
        next if $label eq 'e';
        if ($label eq 'dA_d') {
            @impurity = expand_doublet($count);
            last;
        }
        for (1 .. $count) {
            my ($bra_q, $bra_ss, $ket_q, $ket_ss) = splice @tokens, 0, 4;
            splice @tokens, 0, @{$states{"$bra_q $bra_ss"}} * @{$states{"$ket_q $ket_ss"}};
        }
    }
    die 'Missing impurity doublet dA_d' unless @impurity;

    # Tr(f [H, d^dagger]) = V Tr(f f^dagger) separately for each spin.
    # This fixes the relative sign of the chain and impurity doublets.
    for my $spin (0, 1) {
        my $mixed_moment = 0;
        for my $i (0 .. 15) {
            for my $j (0 .. 15) {
                $mixed_moment += ($energy[$i] - $energy[$j]) * $creation[$spin][$i][$j] * $impurity[$spin][$i][$j];
            }
        }
        cmp_ok(abs($mixed_moment - 8 * $coupling), '<', 1e-12, "signed bath-impurity moment for spin component $spin");
    }
}
done_testing();
