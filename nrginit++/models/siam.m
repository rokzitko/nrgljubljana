def1ch[1];
If[VARIANT == "EPS" || VARIANT == "MAGFIELDEPS",
  H1 = eps number[d[]] + U hubbard[d[]];
];
If[VARIANT == "MAGFIELD" || VARIANT == "MAGFIELDEPS", H1 = H1 + B spinz[d[]]];
If[VARIANT == "MAGFIELDXYZ", H1 = H1 + Bx spinx[d[]] + By spiny[d[]] + Bz spinz[d[]]];
If[VARIANT == "MAJORANAUPDO",
  Hc = Hc + gammaPolCh[1] (anodelta anomaloushop[f[0], d[]]
    + majdeltaup pairHopping[f[0], d[], UP, UP] + majdeltado pairHopping[f[0], d[], DO, DO]);
];
If[VARIANT == "KONDO", projectedKondo[Jkondo spinspin[f[0], d[]]]];
H = H0 + H1 + Hc;
