(* The nonnegative integer pow definitions are from nrginit/sneg.m (SNEG, Rok Zitko). *)
pow[op_, 0] := 1;
pow[op_, 1] := op;
pow[op_, i_Integer] /; i>1 := nc[pow[op, i-1], op];
fastpow[op_, i_Integer] := pow[op, i];
calcopq[op_] := MemberQ[lops, op];

(* SNEG accepts bare impurity symbols as orbital arguments. *)
orbitalReference[orbital_] := orbital;
orbitalReference[d] := d[];
orbitalReference[a] := a[];
orbitalReference[b] := b[];

number[orbital_] := orbitalNumber[orbitalReference[orbital]];
number[orbital_, spin_] := orbitalNumber[orbitalReference[orbital], spin];
number[orbital_Function, spin_] := Module[{cr},
  cr = orbital[CR, spin];
  nc[cr, conj[cr]]
];
number[orbital_Function] := If[SPINLESS, number[orbital, UP], number[orbital, UP] + number[orbital, DO]];

orbitalCreation[orbital_, spin_] := creation[orbitalReference[orbital], spin];
orbitalCreation[orbital_Function, spin_] := orbital[CR, spin];

phononx[cutoff_] := phononplus[cutoff] + phononminus[cutoff];
phononx[mode_, cutoffs_] := phononplus[mode, cutoffs] + phononminus[mode, cutoffs];
floquetid[cutoff_] := floquetshift[0, cutoff];
floquetplus[cutoff_] := floquetshift[1, cutoff];
floquetminus[cutoff_] := floquetshift[-1, cutoff];
floquetcos[cutoff_] := floquetplus[cutoff] + floquetminus[cutoff];
floquetlift[op_, offset_, cutoff_] := nc[op, floquetshift[offset, cutoff]];

projector0[op_] := 1 - number[op] + hubbard[op];
projector1[op_] := number[op] - 2 hubbard[op];
projector2[op_] := hubbard[op];
projectorUP[op_] := nc[number[op, UP], 1 - number[op, DO]];
projectorDO[op_] := nc[number[op, DO], 1 - number[op, UP]];

komutator[a_, b_] := nc[a, b] - nc[b, a];
antikomutator[a_, b_] := nc[a, b] + nc[b, a];
normalorder[op_] := op - vev[op];
chargecharge[a_, b_] := nc[number[a], number[b]];
spinspinz[a_, b_] := nc[spinz[a], spinz[b]];
spinspinxy[a_, b_] := (nc[spinplus[a], spinminus[b]] + nc[spinminus[a], spinplus[b]])/2;
spinspin[a_, b_] := spinspinz[a, b] + spinspinxy[a, b];

spinxyz[orbital_] := Module[{site},
  site = orbitalReference[orbital];
  {spinx[site], spiny[site], spinz[site]}
];
spinxyz[orbital_Function] := Module[{up, down, p, m},
  up = orbital[CR, UP];
  down = orbital[CR, DO];
  p = nc[up, conj[down]];
  m = conj[p];
  {(p+m)/2, (p-m)/(2 I), (nc[up, conj[up]] - nc[down, conj[down]])/2}
];
spinSquare[xyz_] := Sum[pow[component, 2], {component, xyz}];
withSpinSquare[xyz_] := Join[xyz, {spinSquare[xyz]}];
sumSpinVectors[vectors_] := Table[Sum[vector[[i]], {vector, vectors}], {i, 3}];
spinss[orbital_] := spinSquare[spinxyz[orbital]];
spinall[orbital_] := withSpinSquare[spinxyz[orbital]];
manyspin[orbitals_List] := withSpinSquare[sumSpinVectors[Table[spinxyz[orbital], {orbital, orbitals}]]];

isospinxyz[orbital_, index_] := Module[{site},
  site = orbitalReference[orbital];
  {isospinx[site, index], isospiny[site, index], isospinz[site, index]}
];
isospinxyz[orbital_] := isospinxyz[orbital, 0];
isospin[orbital_] := isospinxyz[orbital];
isospin[orbital_, index_] := isospinxyz[orbital, index];
manyisospin[orbitals_List] := withSpinSquare[sumSpinVectors[Table[isospinxyz[orbital], {orbital, orbitals}]]];
manyisospin[orbitals_List, indices_] /; indices === Null := manyisospin[orbitals];
manyisospin[orbitals_List, indices_List] := If[Length[orbitals] == Length[indices],
  withSpinSquare[sumSpinVectors[Table[isospinxyz[orbitals[[i]], indices[[i]]], {i, Length[orbitals]}]]],
  MyError["manyisospin requires one site index per orbital"]
];

projectedKondo[exchange_] := (
  BASISRULE = "projector1[d[]]";
  H1 = 0;
  Hc = gammaA exchange;
);
spinKetExchange[spin_, pos_, site_] := nc[spinketbraZ[spin, pos], spinz[site]] +
  (nc[spinketbraP[spin, pos], spinminus[site]] + nc[spinketbraM[spin, pos], spinplus[site]])/2;
spinKetDot[first_, second_] := spinketbraspinspin[{first, second}];

hopphi[a_, b_, spin_, phi_] := Exp[I phi] nc[creation[a, spin], annihilation[b, spin]]
  + Exp[-I phi] nc[creation[b, spin], annihilation[a, spin]];
hopphi[a_, b_, phi_] := hopphi[a, b, UP, phi] + hopphi[a, b, DO, phi];
spinfliphopphi[a_, b_, phi_] := Exp[I phi] (nc[creation[a, UP], annihilation[b, DO]]
  + nc[creation[a, DO], annihilation[b, UP]]) + Exp[-I phi] (nc[creation[b, UP], annihilation[a, DO]]
  + nc[creation[b, DO], annihilation[a, UP]]);

(* SNEG current flows from b to a. The order of the fermions in twohop fixes its sign. *)
current[a_, b_, spin_] := I (nc[creation[b, spin], annihilation[a, spin]] - nc[creation[a, spin], annihilation[b, spin]]);
current[a_, b_] := current[a, b, UP] + current[a, b, DO];
twohop[a_, b_] := nc[creation[a, DO], creation[a, UP], annihilation[b, DO], annihilation[b, UP]]
  + nc[creation[b, DO], creation[b, UP], annihilation[a, DO], annihilation[a, UP]];

(* Gell-Mann matrices in the SNEG normalization. *)
su3g[1] := {{0, 1, 0}, {1, 0, 0}, {0, 0, 0}};
su3g[2] := {{0, -I, 0}, {I, 0, 0}, {0, 0, 0}};
su3g[3] := {{1, 0, 0}, {0, -1, 0}, {0, 0, 0}};
su3g[4] := {{0, 0, 1}, {0, 0, 0}, {1, 0, 0}};
su3g[5] := {{0, 0, -I}, {0, 0, 0}, {I, 0, 0}};
su3g[6] := {{0, 0, 0}, {0, 0, 1}, {0, 1, 0}};
su3g[7] := {{0, 0, 0}, {0, 0, -I}, {0, I, 0}};
su3g[8] := {{1/Sqrt[3], 0, 0}, {0, 1/Sqrt[3], 0}, {0, 0, -2/Sqrt[3]}};

withAdjoint[t_, term_] := t term + Conjugate[t] conj[term];

pairCreation[a_, b_, spinA_, spinB_] := nc[orbitalCreation[a, spinA], orbitalCreation[b, spinB]];
pairingTerm[site_, gap_] := withAdjoint[gap, pairCreation[site, site, UP, DO]];
singletPairingTerm[a_, b_, gap_] := withAdjoint[gap, pairCreation[a, b, UP, DO] - pairCreation[a, b, DO, UP]];
bcs[orbital_] := pairingTerm[orbital, 1];
bcs[gap_, orbital_] := pairingTerm[orbital, gap];
bcs[orbital_, phase_] /; orbitalQ[orbital] := Module[{pair},
  pair = pairCreation[orbital, orbital, UP, DO];
  Exp[I phase] pair + Exp[-I phase] conj[pair]
];

(* Pair hopping conventions from nrginit/sneg.m. *)
genanhop[t_, a_, b_, spin_] := withAdjoint[t, pairCreation[a, b, spin, 1-spin]];
genanhop[t_, a_, b_] := singletPairingTerm[a, b, t];
anhop[a_, b_, spin_] := genanhop[1, a, b, spin];
anhop[a_, b_] := genanhop[1, a, b];
pairHopping[a_, b_, spinA_, spinB_] := withAdjoint[1, pairCreation[a, b, spinA, spinB]];
anomaloushop[a_, b_, spin_] := pairHopping[a, b, spin, 1-spin];
anomaloushop[a_, b_] := anomaloushop[a, b, UP] + anomaloushop[a, b, DO];

nnop[op_] := defaultIsospinIndex[op];

(* Normal-band terms from nrginit/hamiltonian.m. *)
genhop[t_, a_, b_, spin_] := withAdjoint[t, nc[orbitalCreation[a, spin], conj[orbitalCreation[b, spin]]]];
genhop[t_, a_, b_] := If[SPINLESS, genhop[t, a, b, UP], genhop[t, a, b, UP] + genhop[t, a, b, DO]];
hop[a_, b_, spin_] := genhop[1, a, b, spin];
hop[a_, b_] := genhop[1, a, b];
matrixhop[t_, a_, b_] := withAdjoint[1, VMV[
  {orbitalCreation[a, UP], orbitalCreation[a, DO]},
  t,
  {conj[orbitalCreation[b, UP]], conj[orbitalCreation[b, DO]]}
]];

rungChannel[ch_, spin_] := If[POLARIZED && spin == DO, ch + CHANNELS, ch];
fop[c_Integer, i_Integer] := If[ORBITALLABELS, f[1-c, i], f[c, i]];
HBANDonsite[ch_, i_] := If[POLARIZED,
  coefzeta[ch, i] (number[fop[ch-1, i], UP] - 1/2)
    + coefzeta[ch+CHANNELS, i] (number[fop[ch-1, i], DO] - 1/2),
  coefzeta[ch, i] (number[fop[ch-1, i]] - 1)
];
HBANDhop[ch_, i_] := If[POLARIZED,
  genhop[coefxi[ch, i-1], fop[ch-1, i-1], fop[ch-1, i], UP]
    + genhop[coefxi[ch+CHANNELS, i-1], fop[ch-1, i-1], fop[ch-1, i], DO],
  genhop[coefxi[ch, i-1], fop[ch-1, i-1], fop[ch-1, i]]
];
hybridizationTerm[ch_] := If[POLARIZED,
  gammaPolCh[ch] hop[fop[ch-1, 0], d[], UP] + gammaPolCh[ch+CHANNELS] hop[fop[ch-1, 0], d[], DO],
  gammaPolCh[ch] hop[fop[ch-1, 0], d[]]
];
gammaPol := gammaPolCh[1];
gammaPolch1 := gammaPolCh[1];
gammaPolch2 := gammaPolCh[2];
gammaPolch3 := gammaPolCh[3];

andersonDot[op_] := delta number[op] + U/2 pow[number[op]-1, 2];

defNormalBand[channels_Integer, dots_Integer] := (
  declareModelOrbitals[channels, dots];
  CHANNELS = channels;
  NRDOTS = dots;
  H0 = Sum[HBANDonsite[ch, i], {ch, CHANNELS}, {i, 0, Ninit}]
     + Sum[HBANDhop[ch, i], {ch, CHANNELS}, {i, 1, Ninit}];
  If[SUPERCONDUCTING,
    H0 = H0 + Sum[pairingTerm[fop[ch-1, i], coefdelta[ch, i]], {ch, CHANNELS}, {i, 0, Ninit}]
      + Sum[singletPairingTerm[fop[ch-1, i-1], fop[ch-1, i], coefkappa[ch, i-1]], {ch, CHANNELS}, {i, 1, Ninit}]
  ];
  If[RUNGS,
    H0 = H0 + Sum[genhop[coefrung[rungChannel[1, spin], i], f[0, i], f[1, i], spin], {i, 0, Ninit}, {spin, 0, 1}]
      + Sum[genhop[coefxiR[rungChannel[ch, spin], i-1], f[ch-1, i-1], f[2-ch, i], spin], {ch, 2}, {i, 1, Ninit}, {spin, 0, 1}]
  ];
  H1 = If[NRDOTS > 0, andersonDot[d[]], 0];
  Hc = If[NRDOTS > 0, Sum[hybridizationTerm[ch], {ch, CHANNELS}], 0];
  If[NRDOTS == 2, Ha = andersonDot[a[]]];
);

def1ch[] := def1ch[1];
def1ch[dots_Integer] := defNormalBand[1, dots];
def2ch[] := def2ch[1];
def2ch[dots_Integer] := defNormalBand[2, dots];
def3ch[] := def3ch[1];
def3ch[dots_Integer] := defNormalBand[3, dots];
def4ch[] := def4ch[1];
def4ch[dots_Integer] := defNormalBand[4, dots];

If[SYMTYPE == "QST",
  orbmomentz[F] := orbitalMoment[0];
  orbmomentplus[F] := orbitalMoment[1];
  orbmomentminus[F] := conj[orbmomentplus[F]];
  mtOrbTripletOp[name_, op_] := mtOrbTripletComponents[name,
    {-orbmomentplus[op]/Sqrt[2], orbmomentz[op], orbmomentminus[op]/Sqrt[2]}];
];
