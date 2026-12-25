(* Three capacitively coupled spinless orbitals, as in the legacy_sl3 fixture. *)
def3ch[3];
H1 = eps1 number[d[]] + eps2 number[a[]] + eps3 number[b[]];
Hc = gammaPolch1 hop[f[0], d[]] + gammaPolch2 hop[f[1], a[]] + gammaPolch3 hop[f[2], b[]];
Himp = H1 + V (nc[number[d[]], number[a[]]] + nc[number[d[]], number[b[]]] + nc[number[a[]], number[b[]]]);
H = H0 + Hc + Himp;
