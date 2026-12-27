(* Operator definitions adapted from nrginit/operators.m (Rok Zitko). *)
mtSingletOp["I", 1];
If[ValueQ[PHONONCUTOFF],
  Module[{displacement, projectorNames},
    displacement := phononx[PHONONCUTOFF];
    mtSingletOp["acr", phononplus[PHONONCUTOFF]];
    mtSingletOp["aan", phononminus[PHONONCUTOFF]];
    mtSingletOp["nph", phononnumber[PHONONCUTOFF]];
    mtSingletOp["nph^2", pow[phononnumber[PHONONCUTOFF], 2]];
    mtSingletOp["displ", displacement];
    mtSingletOp["displ^2", pow[displacement, 2]];
    projectorNames = {"ph0", "ph1", "ph2", "ph3", "ph4", "ph5", "ph6", "ph7", "ph8", "ph9"};
    Do[mtSingletOp[projectorNames[[i+1]], If[i <= PHONONCUTOFF, nc[ket[i], bra[i]], 0]], {i, 0, 9}];
    If[NRDOTS > 0,
      mtSingletOp["displq", nc[displacement, number[d[]] - 1]];
      mtSingletOp["displhop0", nc[displacement, hop[d[], f[0]]]];
    ];
    If[FERMIONBLOCKS == 1 && !ORBITALLABELS,
      If[NRDOTS > 0, mtDoubletOp["M_d", (nc[displacement, d[#1, #2]])&, If[ISOSPIN, nnop[d[]], 0]]];
      mtDoubletOp["N_d", (nc[displacement, f[#1, 0, #2]])&, If[ISOSPIN, nnop[f[0]], 0]];
    ];
  ];
];
If[ValueQ[params],
  If[!ValueQ[Himp], Himp = H1];
  If[!ValueQ[Hhyb], Hhyb := Hc];
  If[!ValueQ[Hpot], Hpot = 0];
  mtSingletOp["Himp", Himp /. params];
  mtSingletOp["Hhyb", Hhyb /. params];
  mtSingletOp["Hpot", Hpot /. params];
];
If[SYMTYPE == "QST", mtOrbTripletOp["orbsigma_F", F]];

hasFixedDoublets = If[SYMTYPE == "PP", False, FERMIONBLOCKS > 1];
hasLocalImpurityDoublets = If[MIRROREDCHANNELS, NRDOTS == 1, True];
anomalousDoublet[site_] := {-annihilation[site, DO], annihilation[site, UP]};
upFermion[site_] := If[ISOSPIN, {creation[site, UP], isospinSign[site] annihilation[site, DO]}, creation[site, UP]];
downFermion[site_] := If[ISOSPIN, {creation[site, DO], -isospinSign[site] annihilation[site, UP]}, creation[site, DO]];
(* For a single orbital the squares of the two transverse components agree. *)
transverseIsospinSquared[site_] := 2 pow[isospinx[site], 2];

mtSingletOp["n_f", number[f[0]]];
mtSingletOp["q_f", number[f[0]] - 1];
mtSingletOp["n_f^2", pow[number[f[0]], 2]];
mtSingletOp["q_f^2", pow[number[f[0]] - 1, 2]];
If[SUPERCONDUCTING,
  mtSingletOp["pair_f", isospinplus[f[0]]];
  mtSingletOp["pairing_f", transverseIsospinSquared[f[0]]];
  mtSingletOp["Ix_f", isospinx[f[0]]];
  mtSingletOp["Iy_f", isospiny[f[0]]];
  mtSingletOp["Iz_f", isospinz[f[0]]];
  mtSingletOp["Ix_f^2", pow[isospinx[f[0]], 2]];
  mtSingletOp["Iy_f^2", pow[isospiny[f[0]], 2]];
  mtSingletOp["Iz_f^2", pow[isospinz[f[0]], 2]];
];
If[MIRROREDCHANNELS, Null,
  If[FERMIONBLOCKS == 1,
    mtDoubletOp["A_f", f[0]];
    If[Ninit >= 1, mtDoubletOp["A_f_i1", f[0, 1]]];
    If[SUPERCONDUCTING, mtDoubletOp["Ac_f", anomalousDoublet[f[0]]]];
  ];
  If[SPINSU2, mtTripletOp["sigma_f", f[0]]];
];
If[hasFixedDoublets,
  mtDoubletOp["A_f_u", upFermion[f[0]]];
  mtDoubletOp["A_f_d", downFermion[f[0]]];
];
If[SYMTYPE == "SPU1",
  mtDoubletOp["A_f_u", f[0]];
  mtDoubletOp["A_f_d", f[0]];
];
If[SPINCOMPONENTS,
  mtSingletOp["SZf0", spinz[f[0]]];
  mtSingletOp["SZf", spinz[f[0]]];
  mtSingletOp["SZ2f0", pow[spinz[f[0]], 2]];
];

(* [S.s, f^dagger], the exchange part of the equation of motion. *)
exchangeCreationUp[spin_, pos_, site_] :=
  (nc[spinketbraZ[spin, pos], creation[site, UP]] + nc[spinketbraP[spin, pos], creation[site, DO]])/2;
exchangeCreationDown[spin_, pos_, site_] :=
  (nc[spinketbraM[spin, pos], creation[site, UP]] - nc[spinketbraZ[spin, pos], creation[site, DO]])/2;

If[MODEL == "SIAM" && VARIANT == "KONDO" && SYMTYPE == "ISO",
  Module[{exchange, sign},
    exchange = spinspin[f[0], d[]];
    sign = isospinSign[f[0]];
    mtDoubletOp["O_fxx", {
      komutator[exchange, creation[f[0], UP]],
      komutator[exchange, creation[f[0], DO]],
      sign komutator[exchange, annihilation[f[0], DO]],
      -sign komutator[exchange, annihilation[f[0], UP]]
    }];
  ];
];

If[HASTWOSPINKETS,
  mtSingletOp["S1S2", spinKetDot[SPINKET1, SPINKET2]];
  Module[{sz1, sz2, up, down},
    sz1 = spinketbraZ[SPINKET1, {1,0}];
    sz2 = spinketbraZ[SPINKET2, {0,1}];
    mtSingletOp["S1Z", sz1];
    mtSingletOp["S1Z2", pow[sz1, 2]];
    mtSingletOp["S2Z", sz2];
    mtSingletOp["S2Z2", pow[sz2, 2]];
    If[SYMTYPE == "U1",
      mtSingletOp["S1X", spinketbraX[SPINKET1, {1,0}]];
      mtSingletOp["S1P", spinketbraP[SPINKET1, {1,0}]];
      mtSingletOp["S1M", spinketbraM[SPINKET1, {1,0}]];
      mtSingletOp["S2X", spinketbraX[SPINKET2, {0,1}]];
    ];
    If[SYMTYPE == "SU2",
      up = exchangeCreationUp[SPINKET1, {1,0}, f[0]];
      down = exchangeCreationDown[SPINKET1, {1,0}, f[0]];
      mtDoubletOp["O_fS1_u", {up, -isospinSign[f[0]] conj[down]}];
      mtDoubletOp["O_fS1_d", {down, isospinSign[f[0]] conj[up]}];
    ];
  ];
];

If[HASSPINKET,
  If[SPINKETTOTALSPIN,
    mtTripletOp["S", MAKESPINKET],
    If[SYMTYPE == "SPU1LR", Null,
      Module[{sx, sy, sz, exchangeUp, exchangeDown, exchangeHoleUp, exchangeHoleDown},
        sx = spinketbraX[MAKESPINKET];
        sy = spinketbraY[MAKESPINKET];
        sz = spinketbraZ[MAKESPINKET];
        If[SPINMODULOFOUR,
          mtSingletOp["SZ", sz];
          mtSingletOp["SZ2", pow[sz, 2]];
          mtSingletOp["SX2", pow[sx, 2]];
          mtSingletOp["SY2", pow[sy, 2]];
          mtTripletOp["SX", sx];
          mtTripletOp["SY", sy];
          mtTripletOp["SP", spinketbraP[MAKESPINKET]];
          mtTripletOp["SM", spinketbraM[MAKESPINKET]],
          mtSingletOp["SX", sx];
          mtSingletOp["SX2", pow[sx, 2]];
          mtSingletOp["SY", sy];
          mtSingletOp["SY2", pow[sy, 2]];
          mtSingletOp["SZ", sz];
          mtSingletOp["SZ2", pow[sz, 2]];
          If[MODEL == "ONEKONDO2CH",
            mtSingletOp["S1X", sx];
            mtSingletOp["S1Y", sy];
            mtSingletOp["S1Z", sz];
            mtSingletOp["S1X2", pow[sx, 2]];
            mtSingletOp["S1Y2", pow[sy, 2]];
            mtSingletOp["S1Z2", pow[sz, 2]];
          ];
        ];

        If[KONDOEXCHANGEFERMION,
          exchangeUp = exchangeCreationUp[MAKESPINKET, {1}, f[0]];
          exchangeDown = exchangeCreationDown[MAKESPINKET, {1}, f[0]];
          If[ISOSPIN,
            exchangeHoleUp = -isospinSign[f[0]] conj[exchangeDown];
            exchangeHoleDown = isospinSign[f[0]] conj[exchangeUp];
            If[SYMTYPE == "SU2",
              mtDoubletOp["O_f_u", {exchangeUp, exchangeHoleUp}];
              mtDoubletOp["O_f_d", {exchangeDown, exchangeHoleDown}],
              mtDoubletOp["O_f", {exchangeUp, exchangeDown, exchangeHoleUp, exchangeHoleDown}]
            ],
            mtDoubletOp["O_f", {exchangeUp, exchangeDown}]
          ];
        ];
      ];
    ];
  ];
];

If[NRDOTS > 0,
  mtSingletOp["n_d", number[d[]]];
  mtSingletOp["q_d", number[d[]] - 1];
  If[SPINCOMPONENTS,
    mtSingletOp["n_d_up", number[d[], UP]];
    mtSingletOp["n_d_u", number[d[], UP]];
    mtSingletOp["n_d_down", number[d[], DO]];
    mtSingletOp["n_d_d", number[d[], DO]];
  ];
  mtSingletOp["n_d_ud", hubbard[d[]]];
  mtSingletOp["flm", projector1[d[]]];
  mtSingletOp["n_d^2", pow[number[d[]], 2]];
  If[MODEL == "ONE" && VARIANT == "SDS", mtSingletOp["jc2", jc2 /. params]];
  If[SPINCOMPONENTS,
    mtSingletOp["n_d_up^2", pow[number[d[], UP], 2]];
    mtSingletOp["n_d_down^2", pow[number[d[], DO], 2]];
  ];
  mtSingletOp["q_d^2", pow[number[d[]] - 1, 2]];
  mtSingletOp["hop0", hop[f[0], d[]]];
  If[CHANNELS >= 2, mtSingletOp["hop1", hop[f[1], d[]]]];
  mtSingletOp["hop0-n_d", nc[hop[f[0], d[]], number[d[]]]];
  If[SUPERCONDUCTING,
    mtSingletOp["pair_d", isospinplus[d[]]];
    mtSingletOp["Ix_d", isospinx[d[]]];
    mtSingletOp["Ix_d^2", pow[isospinx[d[]], 2]];
    mtSingletOp["Iy_d", isospiny[d[]]];
    mtSingletOp["Iy_d^2", pow[isospiny[d[]], 2]];
    mtSingletOp["Iz_d", isospinz[d[]]];
    mtSingletOp["Iz_d^2", pow[isospinz[d[]], 2]];
    mtSingletOp["Ixy_d^2", transverseIsospinSquared[d[]]];
  ];
  If[hasLocalImpurityDoublets,
    If[FERMIONBLOCKS == 1,
      mtDoubletOp["A_d", d[]];
      If[ValueQ[selfopd], mtDoubletOp["self_d", selfopd, nnop[d[]]]];
      If[SYMTYPE == "QS" && HASSPINKET && SPINKETTOTALSPIN,
        mtDoubletOp["O_d", {exchangeCreationUp[MAKESPINKET, {1}, d[]], exchangeCreationDown[MAKESPINKET, {1}, d[]]}];
      ];
      If[SUPERCONDUCTING, mtDoubletOp["Ac_d", anomalousDoublet[d[]]]];
      If[SYMTYPE == "SPU1",
        If[ValueQ[selfopd],
          mtDoubletOp["self_d_u", selfopd];
          mtDoubletOp["self_d_d", selfopd];
        ];
        If[ValueQ[selfopcd], mtDoubletOp["selfc_d", selfopcd]];
        mtDoubletOp["A_d_u", d[]];
        mtDoubletOp["A_d_d", d[]];
        mtDoubletOp["AC_d", {annihilation[d[], DO], annihilation[d[], UP]}];
        mtDoubletOp["U_d", {creation[d[], UP], 0}];
        mtDoubletOp["D_d", {0, creation[d[], DO]}];
        mtDoubletOp["CU_d", {creation[d[], UP], 0}];
        mtDoubletOp["CD_d", {0, creation[d[], DO]}];
        mtDoubletOp["AU_d", {0, annihilation[d[], UP]}];
        mtDoubletOp["AD_d", {annihilation[d[], DO], 0}];
        mtDoubletOp["nAc_d", {nc[number[d[], UP], annihilation[d[], DO]], nc[number[d[], DO], annihilation[d[], UP]]}];
      ];
      (* Composite fermion for the particle-hole symmetric self-energy. *)
      Module[{up, down},
        up = nc[creation[d[], UP], number[d[], DO] - 1/2];
        down = nc[creation[d[], DO], number[d[], UP] - 1/2];
        mtDoubletOp["B_d", If[ISOSPIN,
          {up, down, -isospinSign[d[]] conj[down], isospinSign[d[]] conj[up]}, {up, down}]];
      ];
    ];
    If[SPINSU2, mtTripletOp["sigma_d", d[]]];
  ];
  If[hasFixedDoublets,
    mtDoubletOp["A_d_u", upFermion[d[]]];
    mtDoubletOp["A_d_d", downFermion[d[]]];
    If[FERMIONBLOCKS == 4,
      mtDoubletOp["A_d_0", creation[d[], DO]];
      mtDoubletOp["A_d_1", creation[d[], UP]];
      mtDoubletOp["A_d_2", annihilation[d[], DO]];
      mtDoubletOp["A_d_3", annihilation[d[], UP]];
    ];
  ];
  If[SYMTYPE == "NONE",
    mtSingletOp["sA_d_u", annihilation[d[], UP]];
    mtSingletOp["sA_d_d", annihilation[d[], DO]];
    mtSingletOp["sAc_d_u", creation[d[], UP]];
    mtSingletOp["sAc_d_d", creation[d[], DO]];
  ];
];

If[CHANNELS >= 2,
  mtSingletOp["n_f1", number[f[1]]];
  mtSingletOp["n_f1^2", pow[number[f[1]], 2]];
  mtSingletOp["q_f1", number[f[1]] - 1];
  mtSingletOp["q_f1^2", pow[number[f[1]] - 1, 2]];
  mtSingletOp["q_f*q_f1", nc[number[f[0]] - 1, number[f[1]] - 1]];
  mtSingletOp["q_f^2*q_f1^2", nc[pow[number[f[0]] - 1, 2], pow[number[f[1]] - 1, 2]]];
  mtSingletOp["hop_f_f1", hop[f[0], f[1]]];
  If[SUPERCONDUCTING,
    mtSingletOp["Ix_f1", isospinx[f[1]]];
    mtSingletOp["Iy_f1", isospiny[f[1]]];
  ];
  If[MIRROREDCHANNELS, Null,
    If[FERMIONBLOCKS == 1,
      mtDoubletOp["A_f1", f[1]];
      If[SUPERCONDUCTING, mtDoubletOp["Ac_f1", anomalousDoublet[f[1]]]];
    ];
  ];
  If[hasFixedDoublets,
    mtDoubletOp["A_f1_u", upFermion[f[1]]];
    mtDoubletOp["A_f1_d", downFermion[f[1]]];
  ];
];

If[If[ORBITALLABELS, False, CHANNELS == 3],
  mtSingletOp["n_f2", number[f[2]]];
  mtSingletOp["n_f2^2", pow[number[f[2]], 2]];
  mtSingletOp["q_f2", number[f[2]] - 1];
  mtSingletOp["q_f2^2", pow[number[f[2]] - 1, 2]];
  mtSingletOp["q_f012", number[f[0]] + number[f[1]] + number[f[2]] - 3];
  If[FERMIONBLOCKS == 1, mtDoubletOp["A_f2", f[2]]];
];

If[NRDOTS > 0,
  mtSingletOp["P0", projector0[d[]]];
  mtSingletOp["P1", projector1[d[]]];
  mtSingletOp["P2", projector2[d[]]];
  If[SPINCOMPONENTS,
    mtSingletOp["Pu", projectorUP[d[]]];
    mtSingletOp["Pd", projectorDO[d[]]];
    mtSingletOp["SZd", spinz[d[]]];
    mtSingletOp["SZ2d", pow[spinz[d[]], 2]];
  ];
  If[SYMTYPE == "QSZ" || SYMTYPE == "SPU1",
    mtTripletOp["SPd", {spinplus[d[]], 0, 0}];
    mtTripletOp["SMd", {0, 0, spinminus[d[]]}];
  ];
  If[FERMIONBLOCKS > 1,
    mtSingletOp["SXd", spinx[d[]]];
    mtSingletOp["SYd", spiny[d[]]];
    mtSingletOp["SPd", spinplus[d[]]];
    mtSingletOp["SMd", spinminus[d[]]];
  ];
  If[SPINMODULOFOUR,
    mtTripletOp["SXd", spinx[d[]]];
    mtTripletOp["SYd", spiny[d[]]];
    mtTripletOp["SPd", spinplus[d[]]];
    mtTripletOp["SMd", spinminus[d[]]];
  ];
  mtSingletOp["SdSd", spinspin[d[], d[]]];
  mtSingletOp["SdSf", spinspin[d[], f[0]]];
  mtSingletOp["n_dn_f", nc[number[d[]], number[f[0]]]];
  mtSingletOp["q_dq_f", nc[number[d[]] - 1, number[f[0]] - 1]];
];

(* The total charge occupation and spin observables sum over the impurity orbitals. *)
ntot = If[NRDOTS > 0, number[d[]], 0];
spinsquared = If[NRDOTS > 0, spinspin[d[], d[]], 0];
If[NRDOTS >= 2,
  ntot = ntot + number[a[]];
  spinsquared = spinsquared + spinspin[a[], a[]] + 2 spinspin[a[], d[]];
];
If[NRDOTS == 3,
  ntot = ntot + number[b[]];
  spinsquared = spinsquared + spinspin[b[], b[]] + 2 (spinspin[b[], a[]] + spinspin[b[], d[]]);
];
mtSingletOp["ntot", ntot];
mtSingletOp["ntot^2", pow[ntot, 2]];
If[NRDOTS > 0,
  mtSingletOp["neven", (ntot + If[NRDOTS >= 2, hop[d[], a[]], 0]
    + If[NRDOTS == 3, hop[d[], b[]] + hop[a[], b[]], 0])/NRDOTS];
];
If[SPINCOMPONENTS,
  ntotUP = If[NRDOTS > 0, number[d[], UP], 0] + If[NRDOTS >= 2, number[a[], UP], 0] + If[NRDOTS == 3, number[b[], UP], 0];
  ntotDO = If[NRDOTS > 0, number[d[], DO], 0] + If[NRDOTS >= 2, number[a[], DO], 0] + If[NRDOTS == 3, number[b[], DO], 0];
  mtSingletOp["ntotUP", ntotUP];
  mtSingletOp["ntotDO", ntotDO];
  mtSingletOp["ntotUP^2", pow[ntotUP, 2]];
  mtSingletOp["ntotDO^2", pow[ntotDO, 2]];
];
mtSingletOp["s^2", spinsquared];

If[GLOBALSPINZ,
  totalSpinZ = Sum[spinz[f[ch-1, i]], {ch, CHANNELS}, {i, 0, Ninit}]
    + If[NRDOTS > 0, spinz[d[]], 0] + If[NRDOTS >= 2, spinz[a[]], 0] + If[NRDOTS == 3, spinz[b[]], 0];
  If[HASSPINKET, totalSpinZ = totalSpinZ + spinketbraZ[MAKESPINKET]];
  If[HASTWOSPINKETS, totalSpinZ = totalSpinZ + spinketbraZ[SPINKET1, {1,0}] + spinketbraZ[SPINKET2, {0,1}]];
  mtGlobalOp["SZtot", totalSpinZ];
];

If[SYMTYPE == "QS" || SYMTYPE == "SPU1" || SYMTYPE == "SPSU2",
  wilsonNumber[ch_] := Sum[number[f[ch, i]], {i, 0, Ninit}];
  totalCharge = ntot - NRDOTS + Sum[wilsonNumber[ch-1] - (Ninit+1), {ch, CHANNELS}];
  mtGlobalOp["Qtot", totalCharge];
  mtGlobalOp["Q1", wilsonNumber[0]];
  If[CHANNELS >= 2, mtGlobalOp["Q2", wilsonNumber[1]]];
];

If[SYMTYPE == "SPU1" || SYMTYPE == "SPSU2",
  staggeredIsospinPlus[op_] := isospinplus[op, nnop[op]];
  totalIsospinPlus = Sum[staggeredIsospinPlus[f[ch-1, i]], {ch, CHANNELS}, {i, 0, Ninit}];
  If[NRDOTS > 0, totalIsospinPlus = totalIsospinPlus + staggeredIsospinPlus[d[]]];
  If[NRDOTS >= 2, totalIsospinPlus = totalIsospinPlus + staggeredIsospinPlus[a[]]];
  If[NRDOTS == 3, totalIsospinPlus = totalIsospinPlus + staggeredIsospinPlus[b[]]];
  totalIsospinMinus = conj[totalIsospinPlus];
  mtGlobalOp["Iztot", totalCharge/2];
  mtGlobalOp["Ixtot", (totalIsospinPlus + totalIsospinMinus)/2];
  mtGlobalOp["Iptot", totalIsospinPlus];
  mtGlobalOp["Imtot", totalIsospinMinus];
];

If[SPINLESS,
  wilsonCharge[ch_] := Sum[number[f[ch, i]] - 1, {i, 0, Ninit}];
  mtGlobalOp["Qtot", ntot - NRDOTS + Sum[wilsonCharge[ch-1], {ch, CHANNELS}]];
  mtGlobalOp["N1", wilsonCharge[0]];
  If[CHANNELS >= 2,
    mtGlobalOp["N2", wilsonCharge[1]];
    If[SYMTYPE == "SL", mtGlobalOp["Qdiff", wilsonCharge[1] - wilsonCharge[0]]];
  ];
  If[CHANNELS == 3, mtGlobalOp["N3", wilsonCharge[2]]];
];

If[NRDOTS == 3, mtSingletOp["n_b", number[b[]]]];
If[NRDOTS >= 2,
  mtSingletOp["n_a", number[a[]]];
  mtSingletOp["n_a^2", pow[number[a[]], 2]];
  mtSingletOp["q_a", number[a[]] - 1];
  mtSingletOp["q_a^2", pow[number[a[]] - 1, 2]];
  If[SPINCOMPONENTS, mtSingletOp["SZa", spinz[a[]]]];
  mtSingletOp["n_an_d", nc[number[a[]], number[d[]]]];
  mtSingletOp["q_aq_d", nc[number[a[]] - 1, number[d[]] - 1]];
  mtSingletOp["SaSd", spinspin[a[], d[]]];
  mtSingletOp["nodd", (number[d[]] + number[a[]] - hop[d[], a[]])/2];
  If[SUPERCONDUCTING, mtSingletOp["pair_a", isospinplus[a[]]]];
  If[hasLocalImpurityDoublets && SPINSU2, mtTripletOp["sigma_a", a[]]];
  If[hasLocalImpurityDoublets && FERMIONBLOCKS == 1, mtDoubletOp["A_a", a[]]];
  If[SYMTYPE == "SPU1",
    If[ValueQ[selfopa],
      mtDoubletOp["self_a", selfopa];
      mtDoubletOp["self_a_u", selfopa];
      mtDoubletOp["self_a_d", selfopa];
    ];
    If[ValueQ[selfopca], mtDoubletOp["selfc_a", selfopca]];
    mtDoubletOp["A_even", ((d[#1, #2] + a[#1, #2])/Sqrt[2])&];
    mtDoubletOp["A_odd", ((d[#1, #2] - a[#1, #2])/Sqrt[2])&];
  ];
  If[SYMTYPE == "QSZ" || SYMTYPE == "QSZLR" || SYMTYPE == "ISOSZ" || SYMTYPE == "ISOSZLR" || SYMTYPE == "DBLQSZ" || SYMTYPE == "DBLISOSZ",
    mtSingletOp["Ppar", nc[projectorUP[d[]], projectorUP[a[]]] + nc[projectorDO[d[]], projectorDO[a[]]]];
    mtSingletOp["Pperp", nc[projectorUP[d[]], projectorDO[a[]]] + nc[projectorDO[d[]], projectorUP[a[]]]];
    longitudinal = nc[spinz[d[]], spinz[a[]]];
    mtSingletOp["Sz", longitudinal];
    mtSingletOp["Sxy", spinspin[d[], a[]] - longitudinal];
  ];
  If[MIRROREDCHANNELS,
    lrCreation[spin_] := (creation[d[], spin] + creation[a[], spin])/Sqrt[2];
    lrAnnihilation[spin_] := (isospinSign[d[]] annihilation[d[], spin] + isospinSign[a[]] annihilation[a[], spin])/Sqrt[2];
    mtDoubletOp["A_lr", If[ISOSPIN,
      {lrCreation[UP], lrCreation[DO], lrAnnihilation[DO], -lrAnnihilation[UP]},
      {lrCreation[UP], lrCreation[DO]}]];
  ];
];
