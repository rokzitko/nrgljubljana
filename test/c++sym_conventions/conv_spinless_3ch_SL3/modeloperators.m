Module[{t},
  t = {};
  t = Join[t, mtGlobalOp["Qtot", number[f[0]] + number[f[1]] + number[f[2]] - 3]];
  t = Join[t, mtGlobalOp["N1", number[f[0]] - 1]];
  t = Join[t, mtGlobalOp["N2", number[f[1]] - 1]];
  t = Join[t, mtGlobalOp["N3", number[f[2]] - 1]];
  texportable = t;
];

texportable
