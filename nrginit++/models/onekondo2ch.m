(* ONEKONDO2CH adapted from nrginit/models.m (Rok Zitko). *)
def2ch[0];
If[!paramexists["spin1", "extra"], MyError["Define the spin of impurity 1"]];
SPIN1 = Rationalize[ToExpression @ param["spin1", "extra"]];
MAKESPINKET = SPIN1;
lrchain = {f[0], f[1]};

Module[{sx, sy, sz, exchange, impurity},
  sx = spinketbraX[SPIN1];
  sy = spinketbraY[SPIN1];
  sz = spinketbraZ[SPIN1];
  exchange = Jkondo1 spinKetExchange[SPIN1, {1}, f[0]] + Jkondo1ch2 spinKetExchange[SPIN1, {1}, f[1]];
  impurity = g1 (B sz + Bx sx) + an1x pow[sx, 2] + an1y pow[sy, 2] + an1z pow[sz, 2];
  If[VARIANT == "FULLBY", impurity = impurity + g1 By sy];
  Himp = impurity;
  Hhyb = gammaA exchange;
  H = H0 + Hhyb + Himp;
];
