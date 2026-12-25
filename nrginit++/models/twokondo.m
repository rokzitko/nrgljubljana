(* Two-impurity Kondo models adapted from nrginit/models.m (Rok Zitko). *)
If[MODEL == "TWOKONDO2CH", def2ch[0], def1ch[0]];
If[!paramexists["spin1", "extra"], MyError["Define the spin of impurity 1"]];
If[!paramexists["spin2", "extra"], MyError["Define the spin of impurity 2"]];
SPIN1 = Rationalize[ToExpression @ param["spin1", "extra"]];
SPIN2 = Rationalize[ToExpression @ param["spin2", "extra"]];
MAKESPINKET = {SPIN1, SPIN2};

Module[{sz1, sz2, exchange},
  sz1 = spinketbraZ[SPIN1, {1,0}];
  sz2 = spinketbraZ[SPIN2, {0,1}];
  exchange = Jkondo1 spinKetExchange[SPIN1, {1,0}, f[0]] +
             Jkondo2 spinKetExchange[SPIN2, {0,1}, f[0]];
  Himp = B (sz1 + sz2);

  If[VARIANT == "FULL",
    Module[{sx1, sx2, sy1, sy2},
      sx1 = spinketbraX[SPIN1, {1,0}];
      sx2 = spinketbraX[SPIN2, {0,1}];
      sy1 = spinketbraY[SPIN1, {1,0}];
      sy2 = spinketbraY[SPIN2, {0,1}];
      exchange = exchange + Jkondo1ch2 spinKetExchange[SPIN1, {1,0}, f[1]] +
                            Jkondo2ch2 spinKetExchange[SPIN2, {0,1}, f[1]];
      Himp = B (g1 sz1 + g2 sz2) + Bx (g1 sx1 + g2 sx2) +
             J12 spinKetDot[SPIN1, SPIN2] +
             an1x pow[sx1, 2] + an1y pow[sy1, 2] + an1z pow[sz1, 2] +
             an2x pow[sx2, 2] + an2y pow[sy2, 2] + an2z pow[sz2, 2];
    ];
  ];
  Hhyb = gammaA exchange;
  H = H0 + Hhyb + Himp;
];
