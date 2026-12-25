(* Kondo models adapted from nrginit/models.m (Rok Zitko). *)
If[MODEL == "KONDO2CH", def2ch[0], def1ch[0]];
If[!paramexists["spin", "extra"], MyError["Define the spin of the impurity"]];
SPIN = Rationalize[ToExpression @ param["spin", "extra"]];
MAKESPINKET = SPIN;

Module[{sx, sy, sz, exchange, coupling, impurity},
  sx = spinketbraX[SPIN];
  sy = spinketbraY[SPIN];
  sz = spinketbraZ[SPIN];
  exchange[site_] := spinKetExchange[SPIN, {1}, site];
  coupling = If[CHANNELS == 2, Jkondo1 exchange[f[0]] + Jkondo2 exchange[f[1]], Jkondo exchange[f[0]]];

  impurity = If[VARIANT == "FIELDXYZ", Bx sx + By sy + Bz sz, B sz];
  If[VARIANT == "ANISONEW", impurity = impurity + anD pow[sz, 2] + anE (pow[sx, 2] - pow[sy, 2])];
  Himp = impurity;
  Hhyb = gammaA coupling;
  H = H0 + Hhyb + Himp;
];
