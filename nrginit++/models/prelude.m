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

hubbard[op_] := nc[number[op, UP], number[op, DO]];
isozsq[op_] := pow[number[op]-1, 2];

phononx[cutoff_] := phononplus[cutoff] + phononminus[cutoff];
phononx[mode_, cutoffs_] := phononplus[mode, cutoffs] + phononminus[mode, cutoffs];
phononbasis[cutoff_Integer] := (phononid[cutoff]; Table[ket[i], {i, 0, cutoff}]);
phononbasis[cutoffs_List] /; Length[cutoffs] == 1 := phononbasis[cutoffs[[1]]];
phononbasis[cutoffs_List] /; Length[cutoffs] == 2 := (
  phononid[2, cutoffs];
  Flatten[Table[ket[i, j], {i, 0, cutoffs[[1]]}, {j, 0, cutoffs[[2]]}], 1]
);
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
projector02[op_] := projector0[op] + projector2[op];
PROJ0 = 1;
PROJUP = 2;
PROJDO = 3;
PROJ2 = 4;
PROJ1 = 5;
PROJ02 = 6;
projector[op_, PROJ0] := projector0[op];
projector[op_, PROJUP] := projectorUP[op];
projector[op_, PROJDO] := projectorDO[op];
projector[op_, PROJ2] := projector2[op];
projector[op_, PROJ1] := projector1[op];
projector[op_, PROJ02] := projector02[op];
outofdiag20[op_] := nc[orbitalCreation[op, UP], orbitalCreation[op, DO]];
outofdiag02[op_] := conj[outofdiag20[op]];
projectorEphi[op_, phase_] := (projector02[op] + Exp[I phase] outofdiag02[op] + Exp[-I phase] outofdiag20[op])/2;
projectorOphi[op_, phase_] := (projector02[op] - Exp[I phase] outofdiag02[op] - Exp[-I phase] outofdiag20[op])/2;
projectorE[op_] := projectorEphi[op, 0];
projectorO[op_] := projectorOphi[op, 0];

komutator[a_, b_] := nc[a, b] - nc[b, a];
antikomutator[a_, b_] := nc[a, b] + nc[b, a];
normalorder[op_] := op - vev[op];
chargecharge[a_, b_] := nc[number[a], number[b]];
inner[a_List, b_List] := If[Length[a] == Length[b], Sum[nc[a[[i]], b[[i]]], {i, Length[a]}],
  MyError["inner expects vectors of equal length"]];

PauliX = {{0, 1}, {1, 0}};
PauliY = {{0, -I}, {I, 0}};
PauliZ = {{1, 0}, {0, -1}};
PauliPlus = {{0, 2}, {0, 0}};
PauliMinus = {{0, 0}, {2, 0}};

spinplus[op_] := nc[orbitalCreation[op, UP], conj[orbitalCreation[op, DO]]];
spinminus[op_] := conj[spinplus[op]];
spinx[op_] := (spinplus[op]+spinminus[op])/2;
spiny[op_] := (spinplus[op]-spinminus[op])/(2 I);
spinz[op_] := (number[op, UP]-number[op, DO])/2;
spinspinpm[a_, b_] := nc[spinplus[a], spinminus[b]];
spinspinmp[a_, b_] := nc[spinminus[a], spinplus[b]];
spinspinx[a_, b_] := nc[spinx[a], spinx[b]];
spinspiny[a_, b_] := nc[spiny[a], spiny[b]];
spinspinz[a_, b_] := nc[spinz[a], spinz[b]];
spinspinxy[a_, b_] := (spinspinpm[a, b] + spinspinmp[a, b])/2;
spinspin[a_, b_] := spinspinz[a, b] + spinspinxy[a, b];
spinspinsymmetric[orbitals_List] /; Length[orbitals] >= 2 := Module[{n},
  n = Length[orbitals];
  2 Sum[spinspin[orbitals[[i]], orbitals[[j]]], {i, n-1}, {j, i+1, n}]/(n (n-1))
];

spinVector[cr_, matrices_] := Module[{an},
  an = conj[cr];
  Table[VMV[cr, matrix, an], {matrix, matrices}]
];
spinxyzgen[g_] := spinVector[{g[UP], g[DO]}, {PauliX/2, PauliY/2, PauliZ/2}];
spinxyzgen[g_, j_] := spinVector[Table[g[m], {m, spinprojections[j]}],
  {spinmatrixX[j], spinmatrixY[j], spinmatrixZ[j]}];
spinxyz[orbital_] := {spinx[orbital], spiny[orbital], spinz[orbital]};
spinxyz[orbital_Function] := spinxyzgen[orbital[CR, #]&];
spinSquare[xyz_] := Sum[pow[component, 2], {component, xyz}];
withSpinSquare[xyz_] := Join[xyz, {spinSquare[xyz]}];
sumSpinVectors[vectors_] := Table[Sum[vector[[i]], {vector, vectors}], {i, 3}];
spinss[orbital_] := spinSquare[spinxyz[orbital]];
spinall[orbital_] := withSpinSquare[spinxyz[orbital]];
manyspin[orbitals_List] := withSpinSquare[sumSpinVectors[Table[spinxyz[orbital], {orbital, orbitals}]]];

nambu[op_] := nambu[op, 0];
nambu[op_, index_] := {orbitalCreation[op, UP], isospinPhase[index] conj[orbitalCreation[op, DO]]};
isospinplus[op_] := outofdiag20[op];
isospinplus[op_, index_] := isospinPhase[index] isospinplus[op];
isospinminus[op_] := outofdiag02[op];
isospinminus[op_, index_] := isospinPhase[index] isospinminus[op];
isospinx1[op_] := isospinplus[op]/2;
isospinx1[op_, index_] := isospinplus[op, index]/2;
isospinx2[op_] := isospinminus[op]/2;
isospinx2[op_, index_] := isospinminus[op, index]/2;
isospinx[op_] := isospinx[op, 0];
isospinx[op_, index_] := isospinx1[op, index] + isospinx2[op, index];
isospiny[op_] := isospiny[op, 0];
isospiny[op_, index_] := (isospinplus[op, index]-isospinminus[op, index])/(2 I);
isospinz[op_] := (number[op]-1)/2;
isospinz[op_, index_] := (isospinPhase[index]^2) isospinz[op];
isospinxyz[op_, index_] := {isospinx[op, index], isospiny[op, index], isospinz[op]};
isospinxyz[orbital_] := isospinxyz[orbital, 0];
isospin[orbital_] := isospinxyz[orbital];
isospin[orbital_, index_] := isospinxyz[orbital, index];
isoiso[a_, b_] := inner[isospin[a, nnop[orbitalReference[a]]], isospin[b, nnop[orbitalReference[b]]]];
pairing[op_] := bcs[op];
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

hoppingElement[a_, b_, sa_, sb_] := nc[orbitalCreation[a, sa], conj[orbitalCreation[b, sb]]];
hopphi[a_, b_, spin_, phi_] := Exp[I phi] hoppingElement[a, b, spin, spin]
  + Exp[-I phi] hoppingElement[b, a, spin, spin];
hopphi[a_, b_, phi_] := If[SPINLESS, hopphi[a, b, UP, phi], hopphi[a, b, UP, phi] + hopphi[a, b, DO, phi]];
spinfliphop[a_, b_] := hop[a, b, UP, DO] + hop[a, b, DO, UP];
spinfliphopphi[a_, b_, phi_] := Exp[I phi] (hoppingElement[a, b, UP, DO] + hoppingElement[a, b, DO, UP])
  + Exp[-I phi] (hoppingElement[b, a, UP, DO] + hoppingElement[b, a, DO, UP]);

(* SNEG current flows from b to a. The order of the fermions in twohop fixes its sign. *)
currentphi[a_, b_, spin_, phi_] := I (Exp[-I phi] hoppingElement[b, a, spin, spin] - Exp[I phi] hoppingElement[a, b, spin, spin]);
currentphi[a_, b_, phi_] := If[SPINLESS, currentphi[a, b, UP, phi], currentphi[a, b, UP, phi] + currentphi[a, b, DO, phi]];
current[a_, b_, spin_] := currentphi[a, b, spin, 0];
current[a_, b_] := currentphi[a, b, 0];
twohop[a_, b_] := -withAdjoint[1, nc[outofdiag20[a], outofdiag02[b]]];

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
pairingTerm[site_, gap_] := withAdjoint[gap, outofdiag20[site]];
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
holehop[hole_, particle_, spin_] := pairHopping[particle, hole, spin, 1-spin];
holehop[hole_, particle_] := holehop[hole, particle, UP] + holehop[hole, particle, DO];

nnop[op_] := defaultIsospinIndex[op];

(* Normal-band terms from nrginit/hamiltonian.m. *)
genhop[t_, a_, b_, spin_] := withAdjoint[t, hoppingElement[a, b, spin, spin]];
genhop[t_, a_, b_] := If[SPINLESS, genhop[t, a, b, UP], genhop[t, a, b, UP] + genhop[t, a, b, DO]];
hop[a_, b_, spin_] := genhop[1, a, b, spin];
hop[a_, b_, sa_, sb_] := withAdjoint[1, hoppingElement[a, b, sa, sb]];
hop[a_, b_] := genhop[1, a, b];
matrixhop[t_, a_, b_] := withAdjoint[1, VMV[
  {orbitalCreation[a, UP], orbitalCreation[a, DO]},
  t,
  {conj[orbitalCreation[b, UP]], conj[orbitalCreation[b, DO]]}
]];
clusterhop[t_, a_, b_, displacement_, dimensions_List] :=
  clusterHopping[t, a[#]&, b[#]&, displacement, dimensions, 0];
clusterhop[t_, a_, b_, displacement_, dimensions_List, option_] :=
  clusterHopping[t, a[#]&, b[#]&, displacement, dimensions, clusterTwist[option]];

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
hybridizationTerm[ch_] := hybridizationTerm[ch, d[]];
hybridizationTerm[ch_, dot_] := If[POLARIZED,
  gammaPolCh[ch] hop[fop[ch-1, 0], dot, UP] + gammaPolCh[ch+CHANNELS] hop[fop[ch-1, 0], dot, DO],
  gammaPolCh[ch] hop[fop[ch-1, 0], dot]
];
gammaPol := gammaPolCh[1];
gammaPolch1 := gammaPolCh[1];
gammaPolch2 := gammaPolCh[2];
gammaPolch3 := gammaPolCh[3];

andersonDot[op_] := delta number[op] + U/2 isozsq[op];

(* The site-zero blocks of a chain read from chain_file (SEEDMATRIX): mode i of the file is spin seedModeSpin[i] of
   channel seedModeChannel[i]. The impurity side of V pairs mode i with the orbital of impuritybasis in that channel
   (entry k for channel k; entries past CHANNELS are side-coupled, without V) or with its only orbital; without
   impuritybasis, with d[] in every channel, as hybridizationTerm. One orbital for several channels takes no V
   between channels (seedSingleOrbital). *)
seedBath[i_] := fop[seedModeChannel[i], 0];
seedImpurities := If[ValueQ[impuritybasis], impuritybasis, {d[]}];
seedImpurity[list_, i_] := If[Length[list] == 1, Part[list, 1],
  If[Length[list] >= CHANNELS, Part[list, seedModeChannel[i] + 1],
    MyError["The impurity coupling V of chain_file needs impuritybasis with one impurity orbital, or at least one per channel"]]];
(* E 0 as sum_ij E_ij c_i^dag c_j minus the constant of HBANDonsite (tr E/2, spinless tr E); D 0 as
   1/2 sum_ij D_ij c_i^dag c_j^dag + h.c. *)
seedSiteZero := Sum[E0[i, i] (number[seedBath[i], seedModeSpin[i]] - If[SPINLESS, 1, 1/2]), {i, seedModes[]}]
  + Sum[withAdjoint[E0[i, j], hoppingElement[seedBath[i], seedBath[j], seedModeSpin[i], seedModeSpin[j]]],
        {i, seedModes[]}, {j, i + 1, seedModes[]}]
  + If[SUPERCONDUCTING,
       Sum[withAdjoint[D0[i, j], pairCreation[seedBath[i], seedBath[j], seedModeSpin[i], seedModeSpin[j]]],
           {i, seedModes[]}, {j, i + 1, seedModes[]}], 0];
(* V/sqrt(pi) as sum_ij hybV_ij d_i^dag f_0j + h.c. *)
seedHybridization := If[NRDOTS == 0, 0, With[{list = seedImpurities}, (
  If[Length[list] == 1 && CHANNELS > 1, seedSingleOrbital[]];
  Sum[withAdjoint[hybV[i, j], hoppingElement[seedImpurity[list, i], seedBath[j], seedModeSpin[i], seedModeSpin[j]]],
      {i, seedModes[]}, {j, seedModes[]}])]];

defNormalBand[channels_Integer, dots_Integer] := (
  declareModelOrbitals[channels, dots];
  CHANNELS = channels;
  NRDOTS = dots;
  If[SEEDMATRIX,
    H0 = seedSiteZero,
    H0 = Sum[HBANDonsite[ch, i], {ch, CHANNELS}, {i, 0, Ninit}]
       + Sum[HBANDhop[ch, i], {ch, CHANNELS}, {i, 1, Ninit}];
    If[SUPERCONDUCTING,
      H0 = H0 + Sum[pairingTerm[fop[ch-1, i], coefdelta[ch, i]], {ch, CHANNELS}, {i, 0, Ninit}]
        + Sum[singletPairingTerm[fop[ch-1, i-1], fop[ch-1, i], coefkappa[ch, i-1]], {ch, CHANNELS}, {i, 1, Ninit}]
    ]
  ];
  If[RUNGS,
    H0 = H0 + Sum[genhop[coefrung[rungChannel[1, spin], i], f[0, i], f[1, i], spin], {i, 0, Ninit}, {spin, 0, 1}]
      + Sum[genhop[coefxiR[rungChannel[ch, spin], i-1], f[ch-1, i-1], f[2-ch, i], spin], {ch, 2}, {i, 1, Ninit}, {spin, 0, 1}]
  ];
  H1 = If[NRDOTS > 0, andersonDot[d[]], 0];
  (* Hc is evaluated when it is used: a model with its own coupling to the bath does not need Gamma. *)
  If[SEEDMATRIX, Hc := seedHybridization, Hc := If[NRDOTS > 0, Sum[hybridizationTerm[ch], {ch, CHANNELS}], 0]];
  If[NRDOTS >= 2, Ha = andersonDot[a[]]];
  If[NRDOTS == 3, Hb = andersonDot[b[]]];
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
