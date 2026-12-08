def2ch[1];
nnop[d[]] = -1;
If[VARIANT == "KONDO" || VARIANT == "JKONDONEW",
  projectedKondo[Jkondo1 spinspin[f[0], d[]] + Jkondo2 spinspin[f[1], d[]]];
];
If[VARIANT == "SIAMFIELD", H1 = H1 + B spinz[d[]]];
If[VARIANT == "SDS",
  (* Real even/odd hoppings require opposite onsite gaps, including in the seed. *)
  sdsgapcheck[];
  Module[{angle, first, second},
    angle = phi/4;
    first = hybridizationTerm[1];
    second = hybridizationTerm[2];
    Hc = Cos[angle] first + Sin[angle] second;
    (* The Josephson current in units of e/hbar is twice the phase derivative. *)
    jc2 = (Cos[angle] second - Sin[angle] first)/2;
  ];
];
H = H0 + H1 + Hc;
