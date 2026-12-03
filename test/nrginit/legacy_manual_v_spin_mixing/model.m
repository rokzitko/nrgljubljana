def1ch[1];
With[{spins = {UP, DO}},
  Hc = Sum[hybV[i, j] hop[f[0], d[], spins[[i]], spins[[j]]], {i, 1, 2}, {j, 1, 2}]
];
H = H0 + H1 + Hc;
