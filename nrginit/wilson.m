MyPrint["Wilson chain"];

ClearAll[thetaCh]; (* Bug honey-pot *)

HARDGAP = paramdefaultbool["hardgap", False];
If[HARDGAP && !paramexists["boundary"],
  MyError["hardgap=true requires boundary, the edge of the gap in units of the half-bandwidth."];
];
HARDGAPBOUNDARY = If[HARDGAP, paramnum["boundary"], 0];
If[HARDGAP && !TrueQ[Quiet[0 <= HARDGAPBOUNDARY < 1]],
  MyError["boundary must be a finite real in [0,1) when hardgap=true."];
];
If[HARDGAP && HARDGAPBOUNDARY > 0 && (BAND != "asymode" || paramdefaultbool["adapt", False]),
  MyError["Scalar hard-gap initializer input requires band=asymode and adapt=false, with complete FSOL tables."];
];

(* ---- Tridiagonalisation approach (parameter "tri" in param file):
old - direct use of the recursion relations
rkpw - unsquared Rutishauser/Gragg-Harrod scalar reconstruction (machine arithmetic)
cpp - tridiagonalisation performed in the C++ part of the code
none - don't output the coeffcient table
manual - load the discretization tables from a file
manual_nambu, manual_nambu_new - as above, for the superconducting case
*)

literalParamZeroQ[key_] := StringMatchQ[StringTrim[data["param"][key]],
  RegularExpression["[+-]?(0+(\\.0*)?|\\.0+)([eE][+-]?[0-9]+)?"]];
(* Numbered constants name physical channels, not spin-resolved slots.
   Check unused suffixes even with a scalar gap; never evaluate padding. *)
bcsGapKeys = Module[{physical, numbered, supplied},
  physical = Table["bcsgap" <> ToString[a], {a, CHANNELS}];
  numbered = Select[listkeywords["param"], StringMatchQ[#, RegularExpression["bcsgap[0-9]+"]] &];
  Do[If[!literalParamZeroQ[key],
    MyError[key, " is not a physical channel for CHANNELS=", CHANNELS, "; omit it or supply a literal numeric zero."]],
    {key, Complement[numbered, physical]}];
  supplied = Select[physical, paramexists];
  If[paramexists["bcsgap"] && supplied =!= {},
    MyError["Specify either bcsgap or bcsgap1, bcsgap2, ..., not both."]];
  If[supplied =!= {} && supplied =!= physical,
    MyError["Specify bcsgap or channel-complete bcsgap1, bcsgap2, ... (one per physical channel)."]];
  If[paramexists["bcsgap"], {"bcsgap"}, supplied]
];
(* Fields and gaps that the calculation would ignore. A literal zero is harmless. *)
requireUsed[used_, key_, condition__] := If[!TrueQ[used] && paramexists[key] && !literalParamZeroQ[key],
  MyError[key, " has no effect. It requires ", condition, "."]];
Do[requireUsed[isSC[], key, "a symmetry type with pairing, such as SPSU2 or SPU1"],
  {key, Select[listkeywords["param"], StringStartsQ[#, "bcsgap"] &]}];
requireUsed[POLARIZED && (isQSZ[] || isQSZ4[] || isU1[]), "globalB", "polarized=true and symtype=QSZ, QSZ4 or U1"];
requireUsed[POLARIZED && (isSPU1[] || isSPZ4[] || isP[] || isPP[] || isNONE[]), "globalh",
  "polarized=true and symtype=SPU1, SPZ4, P, PP or NONE"];
requireUsed[BAND == "flat_with_bulk_field", "bulkh", "band=flat_with_bulk_field"];
(* Evaluate !expressions once: the checked values are the ones applied below. *)
constantBCSGaps[] := constantBCSGaps[] = paramnum /@ bcsGapKeys;
(* RKPW reconstructs real scalar chains. It is the default where it is supported. Matrix, Nambu and rung chains, clipped
   output, and pairing other than explicit constant gaps of a flat band need the recursion in high precision. *)
scalarChainQ = !POL2x2 && !RUNGS && BAND != "nambu" && paramdefault["wilsonchain", "legacy"] == "legacy" &&
  !option["CHOP"] && !option["EPSCLIP"];
constantPairingQ[] := BAND == "flat" && MemberQ[{"SPSU2", "SPU1", "SPU1LR", "SPZ4", "P", "PP", "NONE"}, SYMTYPE] &&
  MatchQ[Quiet[N[constantBCSGaps[]]], {_Real..}];
TRI = paramdefault["tri", If[scalarChainQ && (!isSC[] || constantPairingQ[]), "rkpw", "old"]];
If[!MemberQ[{"old", "rkpw", "cpp", "none",
    "manual", "manual_nambu", "manual_nambu_new"}, TRI],
  MyError["Unknown tri backend: ", TRI];
];
TRIDIAGMETHOD = paramdefault["tridiag_method", If[scalarChainQ && !isSC[], "rkpw", "lanczos"]];
If[!MemberQ[{"lanczos", "rkpw"}, TRIDIAGMETHOD],
  MyError["Unknown tridiag_method backend: ", TRIDIAGMETHOD, "; expected lanczos or rkpw."];
];
If[TRI == "cpp",
  (* The star handoff cannot encode corrections applied to every chain site.
     Require literal zero without floating conversion, also in the C++ reader. *)
  Module[{keys = {"gap"}},
    If[POLARIZED && MemberQ[{"SPU1", "SPZ4", "P", "PP", "NONE"}, SYMTYPE], AppendTo[keys, "globalh"]];
    Do[
      If[paramexists[key] && !literalParamZeroQ[key],
        MyError["tri=cpp does not carry all-site onsite corrections: ", key,
          " must be omitted or a literal numeric zero. Use full initializer reconstruction and regenerate data."];
      ], {key, keys}];
  ];
];
RKPW = TRI == "rkpw" || (MemberQ[{"cpp", "none"}, TRI] && TRIDIAGMETHOD == "rkpw");
defaultprec = If[TRI == "old", 1000, 30]; (* Upstream discretization still uses arbitrary precision. *)
dothelanczos = Which[
  RKPW, dothelanczosrkpw,
  MemberQ[{"manual", "manual_nambu", "manual_nambu_new"}, TRI], loaddiscretizationtables,
  True, dothelanczosold
];
If[option["GENERATE_TEMPLATE"],
  dothelanczos = None;
  Nmax = 0;
];

(* If not specified: determine the interface type according to the current implementation in the C++ part of the code,
as encoded in defaultchaintype[] *)
(* legacy = enforce legacy interface *)
(* matrix = enforce matrix interface *)
defaultchaintype[_] := "legacy";
WILSONCHAIN = paramdefault["wilsonchain", defaultchaintype[SYMTYPE]];
If[TrueQ[requireSDSGaps],
  (* cpp writes only the seed prefix here. Do not mix it with an external
     pairing source that need not use the same signs on subsequent sites. *)
  If[MemberQ[{"cpp", "none", "manual_nambu", "manual_nambu_new"}, TRI] || WILSONCHAIN != "legacy" ||
      paramdefault["chain_file", ""] =!= "" || paramdefault["hook_bcs", ""] =!= "",
    MyError[MODEL, "/", VARIANT, " requires full legacy output with constant bcsgap parameters; do not supply chain_file, a pairing hook or manual pairing tables."]];
  With[{gaps = constantBCSGaps[]},
    If[gaps =!= {},
      If[!MatchQ[Quiet[N[gaps]], {_Real..}] || !TrueQ[Sign[First[gaps] + Last[gaps]] == 0],
        MyError[MODEL, "/", VARIANT, " requires real, opposite gaps. Set bcsgap2 = -bcsgap1 (scalar bcsgap is only valid at zero)."]];
      If[Sign[First[gaps]] != 0 && (!isSC[] || !MatchQ[Quiet[N[bandrescale]], _Real]),
        MyError[MODEL, "/", VARIANT, " requires a pairing symmetry and real bandrescale for nonzero bcsgap1 and bcsgap2."]];
    ];
  ];
];
If[RKPW && (POL2x2 || RUNGS || BAND == "nambu" || WILSONCHAIN != "legacy"),
  MyError["rkpw requires scalar chains; matrix, Nambu and rung chains are not supported."];
];
If[RKPW && isSC[],
  (* Only reconstruct the normal scalar chain; prescribed constant pairing
     tables are added below. Runtime star handoff does not carry those tables. *)
  If[TRI != "rkpw" || !constantPairingQ[],
    MyError["rkpw superconducting-symmetry support requires full tri=rkpw, an audited scalar flat-band symmetry, ",
      "and explicit finite constant bcsgap or channel-complete bcsgap1, bcsgap2, ...; cpp/none pairing-table handoff is unsupported."];
  ];
];
If[RKPW,
  rkpwBandscale = Quiet[N[bandrescale, MachinePrecision], {General::munfl, General::ovfl}];
  If[!TrueQ[Head[rkpwBandscale] === Real && MachineNumberQ[rkpwBandscale] && rkpwBandscale > 0.],
    MyError["rkpw: bandrescale must be a finite positive machine real."];
  ];
];

(* Use arbitrary precision arithmetics *)
PREC = paramdefaultnum["prec", defaultprec];
MyVPrint[2,"PREC=", PREC];
setpr[expr_] := SetPrecision[expr, PREC];

LAMBDA = setpr @ lambda;
Z = setpr @ z;

If[paramexists["Nmax"] && paramexists["Tmin"],
  MyError["Specify either Nmax or Tmin, not both!"]; ];

If[paramexists["Nmax"],
  Nmax = ToExpression @ param["Nmax"];
];

Tmin = 0;

If[paramexists["Tmin"],
  Tmin = paramnum["Tmin"];
  If[!positiveFiniteRealNumberQ[Tmin],
    MyError["Tmin must be finite and greater than 0."];
  ];
  MyPrint["Tmin=", Tmin],
(* else *)
  If[paramexists["T"] && paramexists["Tmin_ratio"],
    TforTmin = paramnum["T"];
    TminRatio = paramnum["Tmin_ratio"];
    If[!finiteRealNumberQ[TforTmin] || !finiteRealNumberQ[TminRatio],
      MyError["T and Tmin_ratio must be finite real numbers when supplied together."];
    ];
    If[TrueQ[TforTmin > 0 && TminRatio > 0],
      Tmin = TforTmin * TminRatio;
      If[!positiveFiniteRealNumberQ[Tmin],
        MyError["Derived Tmin must be finite and greater than 0."];
      ];
      If[paramexists["Nmax"], MyError["Specify either Nmax or Tmin_ratio, not both!"]; ];
      MyPrint["Tmin_ratio ==> Tmin=", Tmin];
    ];
  ];
];

If[Tmin > 0,
  Nmax = 0;
  While[True,
    nextScale = SCALE[Nmax+1];
    If[!positiveFiniteRealNumberQ[nextScale],
      MyError["Invalid Wilson-chain scale while deriving Nmax."];
    ];
    If[!TrueQ[nextScale >= Tmin], Break[]];
    If[Nmax >= 998,
      MyError["Automatic Nmax exceeds the maximum supported value of 998."];
    ];
    Nmax++;
  ];
  MyPrint["Tmin=", Tmin, " ==> Nmax=", Nmax];
];

(* Full reconstruction follows Nmax. An adaptive probe reuses the parent chain length. *)
DISCNMAX = Nmax;
If[AssociationQ[NRGAdaptiveProbe],
  Nmax = NRGAdaptiveProbe["Nmax"];
  DISCNMAX = NRGAdaptiveProbe["DISCNMAX"];
];

MyPrint["DISCNMAX=", DISCNMAX];
If[DISCNMAX < 0 || DISCNMAX >= 999, MyError["Error"] ];

(* mMAX is the number of u(..., m) values used in the Lanczos calculation.
   Note that an equal number of the hybridization function integrals must
   be computed! *)
mMAX = Max[{80, 2 DISCNMAX}]; (* **** WAS: DISCNMAX + 40 **** *)
If[paramexists["mMAX"], mMAX = ToExpression @ param["mMAX"]];
If[AssociationQ[NRGAdaptiveProbe], mMAX = NRGAdaptiveProbe["mMAX"]];
MyVPrint[2,"mMAX=", mMAX];
If[mMAX <= 0 || mMAX >= 999, MyError["Error."]];

(* cpp/none need only the initial-cluster prefix: Ninit + 1 coefficient
   entries (indices 0 through Ninit), still using the full star set by mMAX. *)
If[TRI == "cpp" || TRI == "none",
  TRUEDISCNMAX = DISCNMAX;
  DISCNMAX = Ninit;
];

(**********************************)

(* df[a, m] are the integrals over energy of the hybridisation form
function. They are also often denoted as \gamma_m (see Eq. (60) in the
Campo-Oliveira paper). a is the channel index: 1, ..., COEFCHANNELS and m=0,...
the interval number. The coefficients depend only on the dispersion and on
the discretization points. For constant density of states,
df[m]=eps[m]-eps[m+1], i.e. the interval width. *)

(* theta is the energy integral of the hybridisation form function over all
discretization intervals, i.e. a sum over all df and dfminus. *)

If[BAND == "flat",
  eps[a_, 0] = 1;
  eps[a_, m_] = LAMBDA^(-Z-m+1);
  df[a_, m_] := eps[a,m] - eps[a,m+1];
  dfminus = df; (* p-h symmetric *)
  thetaCh[a_] = 2; (* Denoted as {\bar \gamma} in Campo,Oliveira paper. *)
];

If[BAND == "cosine",
  df[a_, 0] = (-(Sqrt[-1 + LAMBDA^(2*Z)]/LAMBDA^(2*Z)) +
    ArcSec[LAMBDA^Z])/2;

  df[a_, m_] = (LAMBDA^(-m - Z)*(LAMBDA*Sqrt[1 - LAMBDA^(-2*(-1 + m +
    Z))] - Sqrt[1 - LAMBDA^(-2*(m + Z))] + LAMBDA^(m +
    Z)*(ArcCsc[LAMBDA^(-1 + m + Z)] - ArcCsc[LAMBDA^(m + Z)])))/2;

  dfminus = df; (* p-h symmetric *)
  thetaCh[a_] = Pi/2;

  (* NOTE: what enters the expression for the operator f_0 are the
  combinations df[]/thetaCh. Thus the normalization of the density of states
  is automatically taken care of. *)
];

(* xx *)
MyImport[fn_String, opts___] := Module[{l},
  l = Import[fn, opts];
  If[l === $Failed, MyError["Failed importing file ", fn]];
  l
];

(* A number for messages: -2.9e-6 rather than -2.9*^-6, and 20 rather than 20. *)
numbertext[x_] := StringReplace[ToString[N[x], CForm], "." ~~ EndOfString -> ""];

(* Tables FSOL.dat and FSOLNEG.dat. The first line, written by adapt, gives the parameters of the calculation:
   # Lambda=2 bandrescale=1 adapt=false boundary=0 *)
importMeshTable[filename_] := Module[{tab, header, values, required},
  tab = MyImport[filename, "Table"];
  If[!ListQ[tab], Return[tab]];
  header = Select[tab, StringMatchQ[ToString[First[#, ""]], "#*"]&];
  tab = DeleteCases[Select[tab, !StringMatchQ[ToString[First[#, ""]], "#*"]&], {}];
  values = Association @ Flatten @ StringCases[ToString /@ Flatten[header],
    StartOfString ~~ key:("Lambda" | "bandrescale" | "adapt" | "boundary") ~~ "=" ~~ value__ ~~ EndOfString :> (key -> value)];
  If[Length[values] == 0,
    MyPrint[filename, " does not give the parameters of the calculation of the mesh; they are not checked."];
    Return[tab]];
  If[Lookup[values, "adapt", "false"] == "true",
    MyError[filename, " was calculated with adapt=true, but the mesh of nrginit is not adapted. Run adapt again with adapt=false."]];
  required = <|"Lambda" -> lambda, "bandrescale" -> bandrescale, "boundary" -> HARDGAPBOUNDARY|>;
  KeyValueMap[
    If[KeyExistsQ[values, #1] && Abs[ImportString[values[#1], "Table"][[1, 1]] - #2] > 10^-10 Max[1, Abs[#2]],
      MyError[filename, " was calculated with ", #1, "=", values[#1], ", but ", #1, "=", ToString[N[#2], InputForm],
        " now. Run adapt again for both signs of the energy."]]&, required];
  tab
];

(* A gap-edge f grows exponentially. Interpolate the energies within the
   supplied table instead, and never continue a last f towards zero. *)
hardGapEnergyTable[filename_] := Module[{tab, xs},
  tab = importMeshTable[filename];
  If[!MatrixQ[tab] || Length[tab] < 2 || Last[Dimensions[tab]] != 2 ||
      !And @@ (MatchQ[Quiet[N[#]], _Real] & /@ Flatten[tab]),
    MyError[filename, ": expected a finite two-column hard-gap table."]];
  tab = setpr @ tab;
  xs = tab[[All, 1]];
  If[!TrueQ[Min[Differences[xs]] > 0 && Min[tab[[All, 2]]] > 0],
    MyError[filename, ": hard-gap table requires increasing abscissas and positive coefficients."]];
  If[!TrueQ[First[xs] <= setpr[1 + z] && Last[xs] >= setpr[1 + mMAX + z]],
    MyError[filename, ": does not cover all hard-gap representative queries; extend the table or reduce mMAX."]];
  tab = Map[{#[[1]], #[[2]] LAMBDA^(2 - #[[1]])} &, tab];
  Interpolation[tab, InterpolationOrder -> 1]
];

ImportTable[fn_String] := Module[{l, dim},
  l = MyImport[fn];
  dim = Dimensions[l];
  If[Length[dim] == 2 && dim[[2]] == 2,
    (* Array of complex numbers masquerading as a matrix *)
    l = Map[First[#]+I Last[#]&, l];
  ];
  l
];

If[BAND == "dmft",   (* Run an external module! *)
  timestart["dmft"];
  loadmodule["dmft.m", True]; (* Must supply df, dfminus and thetaCh. *)
  timeadd["dmft"];
];

(*
   If band=manual, we handle the discretization manually outside initial.m.
   This should be performed before running nrginit, since some of the
   Wilson chain parameters are needed to define the initial NRG cluster.
   To be used with tri=none.
*)
If[BAND == "manual",
  Print["band=manual, importing theta, COEFCHANNELS=", COEFCHANNELS];
  Module[{fn, th},
    If[COEFCHANNELS == 1,
      fn = "theta.dat";
      th = Flatten[ImportTable[fn]] [[1]];
      thetaCh[a_] = th;
      Print["thetaCh[1]=", thetaCh[1]];
    ];
    If[COEFCHANNELS > 1,
      Do[
        fn = "theta" <> ToString[nrch] <> ".dat";
        th = Flatten[ImportTable[fn]] [[1]];
        thetaCh[nrch] = th;
        Print["thetaCh["<>ToString[nrch]<>"]=", thetaCh[nrch]],
          {nrch, COEFCHANNELS}];
      If[CHANNELS == 1 && POL2x2,
        Module[{th, th2},
          (* Special handling for matrix strucure in spin space! *)
          (* We need to take a matrix square root! *)
          th2 = {{thetaCh[1], thetaCh[3]}, {thetaCh[4], thetaCh[2]}};
          th = MatrixPower[th2, 1/2];
          thetaCh[1] = th[[1,1]]^2; (* Raise to power 2, because Sqrt is taken! *)
          thetaCh[2] = th[[2,2]]^2;
          thetaCh[3] = th[[1,2]]^2;
          thetaCh[4] = th[[2,1]]^2;
          Do[
            Print["thetaCh_fixed["<>ToString[nrch]<>"]=", thetaCh[nrch]],
            {nrch, COEFCHANNELS}];
        ];
      ];
    ];
  ];
];

(* A new version, where we deal directly with the hoppings between the impurity
   cluster and the first shell of the Wilson chain(s). *)
If[BAND == "manual_V",
  Print["band=manual_V, importing V, VDIM=", VDIM];
  Module[{fn, Vnn},
    If[VDIM == 1,
      fn = "V.dat";
      Vnn = Flatten[ImportTable[fn]] [[1]];
      V[_,_] = Chop[Vnn]; (* Chop[] is safe here, since Vnn is order 1 *)
      thetaCh[_] = Vnn^2; (* For backward compatibility - DO NOT USE! *)
      Print["V11=", V[1,1], " thetaCh[1]=", thetaCh[1]];
    ];
    If[VDIM > 1,
      Do[
        fn = "V" <> ToString[nrch1] <> ToString[nrch2] <> ".dat";
        Vnn = Flatten[ImportTable[fn]] [[1]];
        V[nrch1, nrch2] = Chop[Vnn];
        If[nrch1 == nrch2,
          thetaCh[nrch1] = Vnn^2; (* For backward compatibility - DO NOT USE! *)
        ];
        Print["V["<>ToString[nrch1]<>","<>ToString[nrch2]<>"]=", V[nrch1,nrch2]],
          {nrch1, VDIM},{nrch2, VDIM}];
    ];
  ];
];

hook[BAND];

(* Integral of the hybridization form function over the band in energy units.
   The weights of the bands defined on [-1,1] acquire one factor of bandrescale.
   Tabulated (asymode) and imported weights are already in energy units. *)
bandWeight[a_] := If[MemberQ[{"asymode", "manual", "manual_V"}, BAND], thetaCh[a], bandrescale thetaCh[a]];

(* This is called from maketable[]. *)
inittheta0ch[] := Module[{},
  (* Without Gamma, theta0Ch is an error where it is used, in the Hamiltonian or in an operator. *)
  If[missingGamma === True, Return[]]; (* makedata[] can be called repeatedly *)
  If[DownValues[theta0Ch] === {} && !paramexists["Gamma", "extra"],
    missingGamma = True;
    theta0Ch[a_] := MyError["band=", BAND, " requires Gamma in [extra]. It ",
      If[MemberQ[{"dmft", "manual", "manual_V"}, BAND],
        "multiplies the integrated weight of the band; set Gamma=1 if this is the physical hybridization.",
        "is the strength of the hybridization."]];
    MyPrintForm["thetaCh=``", cstr10 /@ Array[thetaCh, COEFCHANNELS] ];
    theta0 := theta0Ch[1];
    Return[];
  ];

  (* Here we take into account the overall hybridization strength. *)
  If[DownValues[theta0Ch] === {} && realGamma >= 0,
    theta0Ch[a_] := bandWeight[a] realGamma; (* YYY *)
  ];
  If[DownValues[theta0Ch] === {} && realGamma < 0,
    theta0Ch[a_] := bandWeight[a]; (* YYY *)
  ];

  MyPrintForm["thetaCh=``", cstr10 /@ Array[thetaCh, COEFCHANNELS] ];
  MyPrintForm["theta0Ch=``", cstr10 /@ Array[theta0Ch, COEFCHANNELS] ];
  MyPrintForm["gammaPolCh=``", cstr10 /@ (Array[gammaPolCh, COEFCHANNELS] /. params) ];

  (* Backward compatibility for single-channel models. *)
  theta0 = theta0Ch[1];

  (* Bug trap *)
  Scan[ If[Negative @ theta0Ch[#], MyError["thetaCh negative"]]&, Range[COEFCHANNELS]];
];

(* COMMON CODE: initialize the scalar star for both reconstruction backends.
de[] and deminus[] must be defined on input. For Yoshida discretization,
de[a, m] is the energy-weighted hybridisation integral of channel 'a' in
shell m divided by its mass: see Eq. (21) in Bulla et al. JPCM 9 10463 (1997). (Also denoted as
\Epsilon_n!) See also M. Sindel, PhD dissertation (2004), Appendix A:
"Derivation of the NRG-Equations" and Eqs. (15)-(17) in R. Bulla, Th.
Pruschke, A. C. Hewson, "Anderson impurity in pseudo-gap Fermi systems",
JPCM 9 10463 (1997). *)

lanczosinit[] := Module[{},
  (* The legacy recursion below follows the procedure described by Kan
  Chen and C. Jayaprakash in "X-ray-edge singularities with nonconstant
  density of states: A renormalization-group approach", Phys. Rev. B 52,
  14436 (1995). Hereafter referenced as CJ. *)

  (* The signed star energies are de[a, m] and -deminus[a, m]. Their decay
     with shell index is already included; no Lambda rescaling is applied here. *)

  demem[a_, m_]      := demem[a, m]      = setpr @ de[a, m];
  deminusmem[a_, m_] := deminusmem[a, m] = setpr @ deminus[a, m];

  ClearAll[dzeta, xi2, xi, du, dv];

  (* Definition: f_n=\sum_m (u_{nm} a_m + v_{nm} b_m). Eq. (12) in CJ. *)

  (* Initialize amplitudes from shell masses, independently of the energy
     discretization scheme. *)

  du[a_][-1, m_] = 0;
  dv[a_][-1, m_] = 0;

  du0[a_][0, m_] := Module[{fval},
    fval = df[a, m];
    If[fval < 0, MyError["negative hyb. integral df ", a, " ", m]];
    Sqrt[fval]/Sqrt[thetaCh[a]]
  ];
  dv0[a_][0, m_] := Module[{fval},
    fval = dfminus[a, m];
    If[fval < 0, MyError["negative hyb. integral dfminus ", a, " ", m]];
    Sqrt[fval]/Sqrt[thetaCh[a]]
  ];

  (* RECALL: du[0], dv[0] are essentially square roots of the hybridization
  function integrals. *)

  (* Useful test to see if df[], dfminus[] and thetaCh[] are self-consistently
     defined. We also rescale exactly to one! *)
  Module[{a, checksum},
    For[a = 1, a <= COEFCHANNELS, a++,
      checksum = Sum[du0[a][0,m]^2+dv0[a][0,m]^2, {m, 0, mMAX}];
      MyPrintForm["Discretization checksum [-1] (channel ``): ``",
            a, N[1-checksum, 10]];
      uvrescalefactor[a] = checksum;

      du[a_][0, m_] := du[a][0,m] = du0[a][0,m]/Sqrt[uvrescalefactor[a]];
      dv[a_][0, m_] := dv[a][0,m] = dv0[a][0,m]/Sqrt[uvrescalefactor[a]];

      (* Increase parameter DISCCHECKSUM in DMFT, since the effective
      hybridization will be somewhat oscillatory! *)
      DISCCHECKSUM = 10^-10;
      If[paramexists["discchecksum", "dmft"],
        DISCCHECKSUM = ToExpression @ param["discchecksum", "dmft"];
      ];
      If[Abs[checksum-1] > DISCCHECKSUM,
        MyError["Oops. Check your discretization code."];
      ];

    ];
    uvrescalefactor[a_] := MyError["Unknown band index."]; (* bug trap *)
  ];
];

dothelanczosold[] := Module[{},
  (* Eq. (18) in CJ. *)
  dzeta[a_][n_] :=
    dzeta[a][n] = Sum[(demem[a, m] du[a][n, m]^2 - deminusmem[a, m] dv[a][n, m]^2),
      {m, 0, mMAX}];

  (* Eq. (17) in CJ. *)
  xi[a_][n_] := xi[a][n] = Sqrt[xi2[a][n]];
  xi2[a_][-1] := 0;
  xi2[a_][n_] :=
    xi2[a][n] = Sum[(demem[a, m]^2 du[a][n, m]^2 + deminusmem[a, m]^2 dv[a][n, m]^2),
    {m, 0, mMAX}] - xi2[a][n - 1] - dzeta[a][n]^2;

  (* Eq. (15) in CJ. *)
  du[a_][n_, m_] :=
    du[a][n, m] = ((demem[a, m] - dzeta[a][n - 1]) du[a][n - 1, m] -
    xi[a][n - 2] du[a][n - 2, m])/xi[a][n - 1];

  (* Eq. (16) in CJ. *)
  dv[a_][n_, m_] :=
  dv[a][n, m] = ((-deminusmem[a, m] - dzeta[a][n - 1]) dv[a][n - 1, m] -
    xi[a][n - 2] dv[a][n - 2, m])/xi[a][n - 1];
];

(* Gragg and Harrod, Numer. Math. 44 (1984), equations (7)-(14), UNSQUARED.
   Compile keeps intermediates in machine arithmetic, including gradual
   underflow, without Mathematica's arbitrary-precision fallback. Overflow
   is a failure, not a reason to rerun the recurrence in the evaluator. *)
rkpwHypot[] := rkpwHypot[] = Compile[{{x, _Real}, {y, _Real}},
  Module[{hi = Max[Abs[x], Abs[y]], lo = Min[Abs[x], Abs[y]], q = 0.},
    (* Compile implements division via a reciprocal: scale subnormal
       denominators before taking ratios, even when the ratio is order one. *)
    If[hi == 0., 0.,
      q = If[hi < 2.2250738585072014*^-308, (lo 2.^512)/(hi 2.^512), lo/hi];
      hi Sqrt[1. + q q]]
  ], RuntimeOptions -> {"CatchMachineOverflow" -> True, "CompareWithTolerance" -> False,
    "EvaluateSymbolically" -> False, "RuntimeErrorHandler" -> Function[$Failed], "WarningMessages" -> False}];

rkpwSweep[] := rkpwSweep[] = With[{hypot = rkpwHypot[]},
  Compile[{{poles, _Real, 2}, {cap, _Integer}},
    Module[{a = Table[0., {cap}], b = Table[0., {cap}], node = 0., pi = 0.,
        cold = 1., sold = 0., tauold = 0., oldb = 0., rho = 0., nextb = 0.,
        c = 1., s = 0., scale = 1., rotationNorm = 0., nextpi = 0., nexttau = 0., i = 0, k = 0},
      a[[1]] = poles[[1, 1]]; b[[1]] = poles[[1, 2]];
      For[i = 2, i <= Length[poles], i++,
        node = poles[[i, 1]];
        If[i <= cap, a[[i]] = node; b[[i]] = 0.];
        pi = poles[[i, 2]]; cold = 1.; sold = 0.; tauold = 0.;
        For[k = 1, k <= Min[i, cap], k++,
          oldb = b[[k]];
          rho = hypot[oldb, pi];
          nextb = cold rho;
          If[rho == 0., c = 1.; s = 0.,
            If[rho < 2.2250738585072014*^-308,
              (* Recover the rotation direction before subnormal norm rounding;
                 retain physical rho for nextb. The power of two also keeps
                 Compile's reciprocal-based divisions in the normal range. *)
              scale = Max[Abs[oldb], Abs[pi]] 2.^512;
              c = (oldb 2.^512)/scale; s = -(pi 2.^512)/scale;
              rotationNorm = hypot[c, s];
              c = c/rotationNorm; s = s/rotationNorm,
              c = oldb/rho; s = -pi/rho
            ];
          ];
          nextpi = s (a[[k]] - node) + c sold oldb;
          nexttau = s nextpi;
          a[[k]] = a[[k]] - (nexttau - tauold);
          b[[k]] = nextb;
          pi = nextpi; cold = c; sold = s; tauold = nexttau;
        ];
      ];
      {a, b}
    ], CompilationOptions -> {"InlineCompiledFunctions" -> True},
    RuntimeOptions -> {"CatchMachineOverflow" -> True, "CompareWithTolerance" -> False,
      "EvaluateSymbolically" -> False, "RuntimeErrorHandler" -> Function[$Failed], "WarningMessages" -> False}]
];

(* Input rows are {signed energy, nonnegative amplitude}, in insertion order.
   Return count onsite and hopping entries; only exhausted support terminates
   with zero. Even a short prefix must incorporate every input pole. *)
rkpwScalar[poles_, count_] := Module[{machine, amplitudes, maxAmplitude, shift, groups, support, r, cap, result, onsite, hopping},
  If[!IntegerQ[count] || count < 1,
    MyError["rkpw: requested coefficient count must be a positive integer."]; Return[$Failed]];
  If[!MatrixQ[poles] || Length[poles] == 0 || Last[Dimensions[poles]] != 2,
    MyError["rkpw: expected nonempty {energy, amplitude} rows."]; Return[$Failed]];
  machine = Quiet[N[poles, MachinePrecision], {General::munfl, General::ovfl}];
  If[!MatrixQ[machine, (Head[#] === Real && MachineNumberQ[#]) &] ||
      !And @@ MapThread[(#2 != 0. || TrueQ[#1 == 0]) &, {Flatten[poles], Flatten[machine]}],
    MyError["rkpw: input is not a finite representable machine real (or a nonzero input rounded to zero)."]; Return[$Failed]];
  If[Min[machine[[All, 2]]] < 0.,
    MyError["rkpw: amplitudes must be nonnegative."]; Return[$Failed]];
  maxAmplitude = Max[machine[[All, 2]]];
  If[maxAmplitude > 0.,
    (* Equivalent to frexp(max,&exp), then scalbn(amp,1-exp). Use exact
       binary preprocessing so even the least subnormal can be scaled up
       without first rounding a norm or overflowing the scale factor. *)
    shift = 1 - Last[MantissaExponent[SetPrecision[maxAmplitude, Infinity], 2]];
    amplitudes = Quiet[N[SetPrecision[machine[[All, 2]], Infinity] 2^shift, MachinePrecision], General::munfl];
    If[!VectorQ[amplitudes, (Head[#] === Real && MachineNumberQ[#]) &] ||
        !And @@ MapThread[(#2 != 0. || #1 == 0.) &, {machine[[All, 2]], amplitudes}],
      MyError["rkpw: nonrepresentable amplitude during common power-of-two scaling (nonzero rounded to zero)."]; Return[$Failed]];
    machine[[All, 2]] = amplitudes;
  ];
  (* Exact binary keys avoid Mathematica SameQ's tolerance for nearby reals.
     GatherBy preserves the first occurrence, including shell interleaving. *)
  groups = GatherBy[Select[machine, #[[2]] != 0. &], SetPrecision[First[#], Infinity] &];
  r = Length[groups];
  If[count > r,
    MyError["rkpw: requested ", count, " coefficients but effective nonzero support is ", r, "."]; Return[$Failed]];
  support = Map[{#[[1, 1]], Fold[rkpwHypot[], 0., #[[All, 2]]]} &, groups];
  If[!MatrixQ[support, (Head[#] === Real && MachineNumberQ[#]) &] ||
      !And @@ Thread[support[[All, 2]] > 0.],
    MyError["rkpw: merged amplitudes are not representable in machine arithmetic."]; Return[$Failed]];
  cap = Min[r, count + 1];
  result = rkpwSweep[][support, cap];
  If[!MatrixQ[result, (Head[#] === Real && MachineNumberQ[#]) &] || Dimensions[result] != {2, cap},
    MyError["rkpw: numerical breakdown or nonrepresentable coefficient in machine recurrence."]; Return[$Failed]];
  onsite = Take[result[[1]], count];
  hopping = Take[Rest[result[[2]]], Min[count, r - 1]];
  If[!And @@ Thread[hopping > 0.],
    MyError["rkpw: numerical breakdown (nonpositive or underflowed hopping before support exhaustion)."]; Return[$Failed]];
  If[count == r, AppendTo[hopping, 0.]];
  {onsite, hopping}
];

dothelanczosrkpw[] := Module[{a, poles, coefficients, symmetric, n},
  For[a = 1, a <= COEFCHANNELS, a++,
    poles = Flatten[Table[{{de[a, m], du[a][0, m]}, {-deminus[a, m], dv[a][0, m]}}, {m, 0, mMAX}], 1];
    coefficients = rkpwScalar[poles, DISCNMAX + 1];
    (* Preserve exact particle-hole symmetry, not a small-number cutoff:
       spurious onsite terms can rotate degenerate initial-cluster states.
       Exact representations avoid SameQ's tolerance for approximate reals. *)
    symmetric = And @@ Table[
      SetPrecision[poles[[2 m + 1]], Infinity] === SetPrecision[{-poles[[2 m + 2, 1]], poles[[2 m + 2, 2]]}, Infinity],
      {m, 0, mMAX}];
    If[symmetric, coefficients[[1]] = ConstantArray[0., DISCNMAX + 1]];
    Do[
      dzeta[a][n] = coefficients[[1, n + 1]];
      xi[a][n] = coefficients[[2, n + 1]],
      {n, 0, DISCNMAX}];
  ];
  (* No higher Lanczos vectors or squared tail hoppings are needed. du/dv[0]
     remain the high-precision normalized amplitudes used by star output. *)
];

(* Added 12.9.2012 *)
(* Removed discfaktor[n] on 21 Sep 2016 *)
(* Coefficient files are in energy units, as written by nrgchain and mixchain.
   The arrays xi, zeta, xiR, zetaR, scdelta and sckappa are in units of
   bandrescale, which is applied once, on output. *)
ImportCoefficients[fn_] := Module[{l = Flatten[ImportTable[fn]]},
  If[!option["COMPLEX"] && !FreeQ[l, _Complex],
    MyError[fn, " has two numbers per line. Write one coefficient per line, without an index column. ",
      "The real and the imaginary part of a coefficient require options=COMPLEX."]];
  l/bandrescale
];

loaddiscretizationtables[] := Module[{imp1,imp2},
  MyPrint["Loading discretization data from files."];
  If[COEFCHANNELS == 1,
    (* Load xi[a], dzeta[a]. *)
    imp1=ImportCoefficients["xi.dat"];
    Print["xi=", Table[ xi[_][n] = imp1[[n+1]], {n,0,DISCNMAX} ]];
    (* Attention: zeta vs. dzeta ! *)
    imp2=ImportCoefficients["zeta.dat"];
    Print["zeta=", Table[ dzeta[_][n] = imp2[[n+1]], {n,0,DISCNMAX} ]];
  ];
  If[COEFCHANNELS > 1,
    Do[
      Print["nrch=", nrch];
      imp1=ImportCoefficients["xi" <> ToString[nrch] <> ".dat"];
      Print["xi=", Table[ xi[nrch][n] = imp1[[n+1]], {n,0,DISCNMAX} ]];
      imp2=ImportCoefficients["zeta" <> ToString[nrch] <> ".dat"];
      Print["zeta=", Table[ dzeta[nrch][n] = imp2[[n+1]], {n,0,DISCNMAX} ]],
      {nrch, COEFCHANNELS}];
    If[RUNGS,
      Do[
        Print["nrch=", nrch];
        imp1=ImportCoefficients["xiR" <> ToString[nrch] <> ".dat"];
        Print["xiR=", Table[ xiR[nrch][n] = imp1[[n+1]], {n,0,DISCNMAX} ]];
        imp2=ImportCoefficients["zetaR" <> ToString[nrch] <> ".dat"];
        Print["zetaR=", Table[ zetaR[nrch][n] = imp2[[n+1]], {n,0,DISCNMAX} ]],
        {nrch, COEFCHANNELS}];
    ];
  ];
];

loadtablescdelta[] := Module[{imp1,imp2},
  MyPrint["Loading scdelta from a file."];
  If[COEFCHANNELS == 1,
    imp1=ImportCoefficients["scdelta.dat"];
    Print["scdelta=", Table[ scdelta[_][n] = imp1[[n+1]], {n,0,DISCNMAX} ]];
  ];
  If[COEFCHANNELS > 1,
    Do[
      imp1=ImportCoefficients["scdelta" <> ToString[nrch] <> ".dat"];
      Print["scdelta=", Table[ scdelta[nrch][n] = imp1[[n+1]], {n,0,DISCNMAX} ]],
      {nrch, COEFCHANNELS}];
  ];
];

loadtablesckappa[] := Module[{imp1,imp2},
  MyPrint["Loading sckappa from a file."];
  If[COEFCHANNELS == 1,
    imp1=ImportCoefficients["sckappa.dat"];
    Print["sckappa=", Table[ sckappa[_][n] = imp1[[n+1]], {n,0,DISCNMAX} ]];
  ];
  If[COEFCHANNELS > 1,
    Do[
      imp1=ImportCoefficients["sckappa" <> ToString[nrch] <> ".dat"];
      Print["sckappa=", Table[ sckappa[nrch][n] = imp1[[n+1]], {n,0,DISCNMAX} ]],
      {nrch, COEFCHANNELS}];
  ];
];

(* Use the following for debugging purposes. *)
discretizationChecks[] := Module[{a, norm, mean, width},
  If[RKPW,
    Do[
      norm = Sum[du[a][0, m]^2 + dv[a][0, m]^2, {m, 0, mMAX}];
      mean = Sum[de[a, m] du[a][0, m]^2 - deminus[a, m] dv[a][0, m]^2, {m, 0, mMAX}]/norm;
      width = Sqrt[Sum[((de[a, m] - mean) du[a][0, m])^2 +
        ((-deminus[a, m] - mean) dv[a][0, m])^2, {m, 0, mMAX}]/norm];
      MyPrintForm["rkpw check (channel ``): 1-norm=``; first moment error=``; sqrt(variance) error=``",
        a, N[1 - norm, 10], N[SetPrecision[dzeta[a][0], PREC] - mean, 10],
        N[SetPrecision[xi[a][0], PREC] - width, 10]],
      {a, COEFCHANNELS}];
    Return[];
  ];
  normalizationcheck[a_] := Module[{tab},
    tab = Table[1-Sum[du[a][n,m]^2, {n, 0, DISCNMAX}], {m, 0, mMAX}];
    MyPrintForm["Normalization: 1-sums_n u_{nm}^2 (channel ``)", a];
    MyPrint[cstr10[#]] & /@ tab;
  ];

  (* This orthogonality relation is non-trivial, in particular for
     the cases with a gap in the DOS !! *)
  orthscalar[a_][n_, j_] := Sum[du[a][n, m] du[a][j, m], {m, 0, mMAX}]  +
                            Sum[dv[a][n, m] dv[a][j, m], {m, 0, mMAX}];

  orthogonalitycheck[a_] := Module[{eq, tab, unknowns},
    MyPrint["Orthogonality (channel ``)", a];
    tab = Table[orthscalar[a][10, j], {j, 0, 10}];
    MyPrintForm["Orthogonality: sums_m u_{nm} u_{jm}+v_{nm} v_{jm} (channel ``)", a];
    MyPrint[cstr10[#]] & /@ tab;
  ];

  normalizationcheck[1];
  orthogonalitycheck[1];
];


(* See Yoshida, Whitaker, Oliveira, "Renormalization-group calculation of
excitation properties for impurity models", PRB 41 9403 (1990). Hereafter
referenced as YWO. *)

If[DY,
  (* Evaluated in lanczos-Yoshida.nb *)
  If[BAND == "flat",
    de[a_, 0] = (1 + LAMBDA^-Z)/2;
    de[a_, m_] = (1 + LAMBDA^-1)/2 LAMBDA^(1-Z-m);
    deminus = de; (* p-h symmetric *)
  ];

  (* Evaluated in lanczos-Yoshida.nb *)
  If[BAND == "cosine",
     de[a_, 0] = (-2*(-1 + LAMBDA^(2*Z))^(3/2))/(3*
       LAMBDA^Z*(Sqrt[-1 + LAMBDA^(2*Z)] - LAMBDA^(2*Z)*ArcSec[LAMBDA^Z]));

     de[a_, m_] = (2*LAMBDA^(m + Z)*((1 - LAMBDA^(-2*(-1 + m + Z)))^(3/2)
       - (1 - LAMBDA^(-2*(m + Z)))^(3/2)))/(3*(-(LAMBDA* Sqrt[1 -
       LAMBDA^(-2*(-1 + m + Z))]) + Sqrt[1 - LAMBDA^(-2*(m + Z))] +
       LAMBDA^(m + Z)*(-ArcCsc[LAMBDA^(-1 + m + Z)] + ArcCsc[LAMBDA^(m +
       Z)])));

     deminus = de; (* p-h symmetric *)
  ];
];

(* See Campo, Oliveira, "Alternative discretization in the numerical
renormalization-group method", PRB 72 104432 (2005). Hereafter referenced as
CO. *)

If[DC,
  (* Evaluated in lanczos-CampoOliveira.nb *)
  If[BAND == "flat",
    de[a_, m_] := (eps[a, m] - eps[a, m+1]) / Log[eps[a, m]/eps[a, m+1]];
    deminus = de; (* p-h symmetric *)
  ];

  (* Evaluated in lanczos-CampoOliveira.nb *)
  If[BAND == "cosine",
    de[a_, 0] = (Sqrt[-1 + LAMBDA^(2*Z)]/LAMBDA^(2*Z) -
     ArcSec[LAMBDA^Z])/(2*Sqrt[1 - LAMBDA^(-2*Z)] -
      2*(Z*Log[LAMBDA] + Log[1 + Sqrt[1 - LAMBDA^(-2*Z)]]));

    de[a_, m_] = -(LAMBDA^(-m - Z)*(-(LAMBDA*Sqrt[1 - LAMBDA^(-2*(-1 + m
      + Z))]) + Sqrt[1 - LAMBDA^(-2*(m + Z))] + LAMBDA^(m +
      Z)*(-ArcCsc[LAMBDA^(-1 + m + Z)] + ArcCsc[LAMBDA^(m + Z)])))/(2*(Sqrt[
      1 - LAMBDA^(-2*(-1 + m + Z))] - Sqrt[1 - LAMBDA^(-2*(m + Z))] +
      Log[LAMBDA] - Log[1 + Sqrt[1 - LAMBDA^(-2*(-1 + m + Z))]] + Log[1 +
      Sqrt[1 - LAMBDA^(-2*(m + Z))]]));

    deminus = de; (* p-h symmetric *)
  ];
];

(* New discretization scheme. See Zitko, Pruschke: "Energy resolution
and discretization artefacts in numerical renormalization group", (2008). *)
If[DZ,
  (* The case of constant density of states can be handled analytically. *)
  If[BAND == "flat",
    de[a_, 0] = (1-LAMBDA^-Z+Log[LAMBDA]-Z Log[LAMBDA])/Log[LAMBDA];
    de[a_, m_] = (eps[a, m] - eps[a, m+1]) / Log[eps[a, m]/eps[a, m+1]];
    deminus = de; (* p-h symmetric *)
  ]; (* BAND == "flat" *)

  (* Coside band, i.e. semi-circular DOS. Calculation handled by initial.m
     by numerically solving the discretization ODE using NDSolve. *)
  If[BAND == "cosine",
    Module[{z, rho0, norm, rho, in, omega,
            zmax, zfaktor, eqs, sol, fsol, g, tab},

      rho0[omega_] = Sqrt[1-omega^2];
      norm = NIntegrate[rho0[omega], {omega, -1, 1}];
      rho[omega_] = rho0[omega]/norm;
      in[omega_] = Integrate[rho[omega], omega];
      e[z_] := If[z<2, 1, lambda^(2-z)];
      alpha[z_] = -(in[e[z]]-in[e[z+1]]);

      rho0[omega_] := Sqrt[Abs[1-omega^2]] + 10^-5;
      (* THE NORMALIZATION IS IMPORTANT HERE! *)
      norm = NIntegrate[rho0[omega], {omega, -1, 1}];
      (* MyPrint["norm=", norm]; *)
      rho[omega_] := rho0[omega]/norm;

      zmax = 30; (* ideally mMAX+2 *)
      zfaktor = (1-lambda^-1)/Log[lambda];

      diff[z_] := -alpha[z]/lambda^(2-z) / (rho[f[z] lambda^(2-z)]);
      eqs = {f'[z] == Log[lambda] f[z] - diff[z], f[1] == 1/lambda};
      eqs = SetPrecision[eqs, 32];
      (* MyPrint[eqs]; *)

      sol = NDSolve[eqs, f, {z, 1, zmax}, WorkingPrecision -> 32];
      sol = sol[[1]];
      fsol = f /. sol;

      tab = Table[fsol[j], {j, 1, zmax}];
      (* Scan[MyPrint, tab]; *)

      (* Perform an extrapolation to smaller values! *)
      Eps[z_] := If[z<=zmax, fsol[z], fsol[zmax]] lambda^(2-z);

      MyPrint["Eps(zmax)/SCALE=", Eps[zmax]/(zfaktor lambda^(2-zmax))];
      tab = Table[Eps[j+1.0]/(zfaktor lambda^(2-j-1)), {j, 1, zmax}];
      (* Scan[MyPrint, tab]; *)
    ];
    de[a_, m_] := de[a, m] = Eps[1+m+z];
    deminus = de;
  ]; (* BAND == "cosine" *)

  (* Arbitrary asymmetric DOS, coefficients obtained by solving the discretization ODE
     using an external tool. This one supports multiple different conduction channels. *)
  If[BAND == "asymode",
    Module[{a, lfn, l, omega,
            rho0, xmax, tab, tabneg, rho, rhoneg,
            zfaktor, fsol, fsolneg},
     (* GLOBAL: intrho, intrhoneg *)

     For[a = 1, a <= COEFCHANNELS, a++,

      lfn = paramdefault["dos", "Delta.dat"];
      (* Multichannel support: append a channel number! *)
      If[a > 1, lfn = lfn <> ToString[a]];
      l = MyImport[lfn, "Table"];
      If[!MatrixQ[l], MyError["Loading DOS failed: not a matrix. ", lfn]];
      (* Rescaling [21 Sep 2016] *)
      l = Map[{First[#]/bandrescale, bandrescale Last[#]}&, l]; (* YYY *)
      (* Linear interpolation!! *)
      rho0 = Interpolation[l, InterpolationOrder -> 1];
      MyPrint["rho[0]=", rho0[0]];

      xmax = N @ paramdefaultnum["xmax", 30];

      tab = Select[l, Positive[ #[[1]] ]& ];
      tab = Sort[tab];
      tab = Prepend[tab, {0, tab[[1, 2]]}];
      tab = setpr @ tab;
      If[tab[[-1,1]] < 1.0, tab = Append[tab, {1, tab[[-1,2]]}]; ]; (* fix boundary *)
      rho = Interpolation[tab, InterpolationOrder -> 1]; (* Linear interpolation!! *)
      intrho[a][omega_] = Integrate[rho[omega], omega];

      eps[_, 0] = 1;
      (* Rescale here! *)
      If[!HARDGAP,
        eps[_, m_] = LAMBDA^(-Z-m+1),
      (* else *)
        boundary = SetPrecision[HARDGAPBOUNDARY, PREC];
        eps[_, m_] = (1-boundary) LAMBDA^(-Z-m+1) + boundary;
      ];

      df[a_, m_] := df[a, m] =
        setpr[ intrho[a][eps[a,m]] - intrho[a][eps[a,m+1]] ];

      tabneg = Select[l, Negative[ #[[1]] ]& ];
      tabneg[[All,1]] = -tabneg[[All,1]]; (* Change sign! *)
      tabneg = Sort[tabneg];
      tabneg = Prepend[tabneg, {0, tabneg[[1,2]]}];
      tabneg = setpr @ tabneg;
      If[tabneg[[-1,1]] < 1.0, tabneg = Append[tabneg, {1, tabneg[[-1,2]]}]; ]; (* fix boundary *)
      rhoneg = Interpolation[tabneg, InterpolationOrder -> 1]; (* Linear interpolation!! *)
      intrhoneg[a][omega_] = Integrate[rhoneg[omega], omega];

      MyPrint["pos=", intrho[a][0.1]];
      MyPrint["neg=", intrhoneg[a][0.1]];

      dfminus[a_, m_] := dfminus[a, m] =
        setpr[ intrhoneg[a][eps[a,m]] - intrhoneg[a][eps[a,m+1]] ];

      thetaCh[a] = setpr[Integrate[   rho[x], {x, 0, 1}] +
                         Integrate[rhoneg[x], {x, 0, 1}]];
      MyPrint["theta=", thetaCh[a]];

      theta0Ch[a] = N @ thetaCh[a]; (* For DMFT only! *)

      solpath = paramdefault["solpath", ".."];
      lfn = solpath <> "/FSOL.dat";
      If[a > 1, lfn = lfn <> ToString[a]];
      If[HARDGAPBOUNDARY > 0,
        fsol[a] = hardGapEnergyTable[lfn],
        fsol[a] = importMeshTable[lfn];
        fsol[a] = Interpolation[fsol[a], InterpolationOrder -> 1]
      ];

      (* Perform an extrapolation to larger arguments x! *)
      Eps[a_, x_] := If[HARDGAPBOUNDARY > 0, fsol[a][x],
        If[x <= xmax-1, fsol[a][x], fsol[a][xmax-1]] lambda^(2-x)];

      zfaktor = (1-lambda^-1)/Log[lambda];

      (* Show results for error checking. *)
      tab = Table[{j, Eps[a, j+z]/(zfaktor lambda^(2-j-z))}, {j, 1, If[HARDGAPBOUNDARY > 0, mMAX+1, xmax]}];
      Scan[MyPrint, tab];

      lfn = solpath <> "/FSOLNEG.dat";
      If[a > 1, lfn = lfn <> ToString[a]];
      If[HARDGAPBOUNDARY > 0,
        fsolneg[a] = hardGapEnergyTable[lfn],
        fsolneg[a] = importMeshTable[lfn];
        fsolneg[a] = Interpolation[fsolneg[a], InterpolationOrder -> 1]
      ];

      (* Perform an extrapolation to larger arguments x! *)
      Epsneg[a_, x_] := If[HARDGAPBOUNDARY > 0, fsolneg[a][x],
        If[x <= xmax-1, fsolneg[a][x], fsolneg[a][xmax-1]] lambda^(2-x)];

      (* Show results for error checking. *)
      tabneg = Table[{j, Epsneg[a, j+z]/(zfaktor lambda^(2-j-z))}, {j, 1, If[HARDGAPBOUNDARY > 0, mMAX+1, xmax]}];
      Scan[MyPrint, tabneg];

      de[a_, m_] := de[a, m] = setpr @ Eps[a, 1+m+z];
      deminus[a_, m_] := deminus[a, m] = setpr @ Epsneg[a, 1+m+z];
      (* The error of the ODE method of adapt grows as Lambda^x and can change the sign of f(x). *)
      Do[
        If[!TrueQ[First[branch][a, m] > 0],
          MyError["Representative energies must be positive and finite: ", Last[branch], If[a > 1, ToString[a], ""],
            " gives E=", numbertext[First[branch][a, m]], " at x=", numbertext[Min[1+m+z, xmax-1]],
            ". Calculate the tables with adapt --integral."]],
        {m, 0, mMAX}, {branch, {{de, "FSOL.dat"}, {deminus, "FSOLNEG.dat"}}}];
      If[HARDGAPBOUNDARY > 0,
        Do[With[{lo = eps[a, m+1], hi = eps[a, m], ep = de[a, m], em = deminus[a, m]},
          If[!TrueQ[HARDGAPBOUNDARY < lo < hi <= 1],
            MyError["Hard-gap interval collapsed or unordered at m=", m, "; reduce mMAX."]];
          If[!TrueQ[If[df[a, m] > 0, lo < ep < hi, lo <= ep <= hi]] ||
              !TrueQ[If[dfminus[a, m] > 0, lo < em < hi, lo <= em <= hi]],
            MyError["Representative energy outside its hard-gap shell at m=", m,
              "; refine/regenerate FSOL tables or reduce mMAX."]]
        ], {m, 0, mMAX}];
        (* As in nrgchain, normalize the finite retained star, not discarded tails. *)
        thetaCh[a] = intrho[a][eps[a, 0]] - intrho[a][eps[a, mMAX+1]] +
          intrhoneg[a][eps[a, 0]] - intrhoneg[a][eps[a, mMAX+1]];
        If[!TrueQ[thetaCh[a] > 0], MyError["Retained hard-gap hybridization weight must be positive."]];
        theta0Ch[a] = N @ thetaCh[a];
        MyPrint["retained hard-gap theta=", thetaCh[a]];
      ];
    ]; (* loop over channels *)
   ]; (* Module *)
  ]; (* BAND == "asymode" *)

  (* See Hoeck and Schnack, Phys. Rev. B 87, 184408 (2014), Appendix A. *)
  (* See Eqs. (A12) and (A13). Added 15 Jun 2016. *)

  (* When we add local field in NRG Ljubljana, we typically write B spinz[d].
     The Hamiltonian term is g_imp mu_B B S_z = g_imp mu_B B (1/2) sigma,
     with sigma = +-1.
     Factor (1/2) is taken into account in spinz[]. Thus B corresponds to
     g_imp mu_B B. *)

  (* In Hoeck & Schnack, \epsilon_{k\sigma} = \epsilon_k + \sigma g_bulk mu_B B
     where, importantly, sigma = +-(1/2). Also mu = +-(1/2) in their equations.
     h is defined as h=g_bulk mu_B B, which is consistent with our convention for
     impurity B. *)

  (* In other words: both B and bulkh in NRG Ljubljana are defined as Zeeman energy.
     bulkh is thus the splitting between the bottom band edges for spin up and
     spin down electrons. For decoupled band, computing SZf0 we should thus find
     S_z(f0) = 1/2 (n_up - n_down). n_up = rho (W-h/2), n_down = rho (W+h/2).
     Thus S_z(f0) = -1/2 rho W h = -h/4, since rho=1/(2W). *)

  If[BAND == "flat_with_bulk_field",
    MyAssert[POLARIZED == True];
    MyAssert[MemberQ[{"SPU1", "QSZ", "SPZ4", "QSZ4"}, SYMTYPE]];

    (* Suffix denotes the h=0 values. *)
    eps0[a_, 0] = 1;
    eps0[a_, m_] = LAMBDA^(-Z-m+1);
    df0[a_, m_] := eps0[a,m] - eps0[a,m+1];
    dfminus0 = df0; (* p-h symmetric *)
    de0[a_, 0] = (1-LAMBDA^-Z+Log[LAMBDA]-Z Log[LAMBDA])/Log[LAMBDA];
    de0[a_, m_] = (eps0[a, m] - eps0[a, m+1]) / Log[eps0[a, m]/eps0[a, m+1]];
    deminus0 = de0; (* p-h symmetric *)

    If[!paramexists["bulkh"],
      MyError["band=flat_with_bulk_field requires bulkh, the field in units of the half-bandwidth."]];
    bulkh = paramnum["bulkh"]; (* Bulk magnetic field in units of W. *)
    MyPrint["bulkh=", bulkh];
    bulkh = setpr @ bulkh; (* Important! *)

    rescalep[1] := 1 + bulkh/2; (* Important: we divide by 2! *)
    rescalep[2] := 1 - bulkh/2;
    rescalep[_] := MyError["oops"];
    rescalem[1] := 1 - bulkh/2;
    rescalem[2] := 1 + bulkh/2;
    rescalem[_] := MyError["oops"];

    df[a_, m_]      := setpr[ rescalep[a] df0[a,m] ]; (* \gamma^2 *)
    dfminus[a_, m_] := setpr[ rescalem[a] dfminus0[a,m] ];
    de[a_, m_]      := setpr[ rescalep[a] de0[a,m] ]; (* \Epsilon *)
    deminus[a_, m_] := setpr[ rescalem[a] deminus0[a,m] ];

    (* This remains the same, because the band only shifts, while its total
       spectral weight remains the same. *)
    thetaCh[a_] = 2; (* Denoted as {\bar \gamma} in Campo,Oliveira paper. *)
  ]; (* BAND == "flat" *)

];

timestart["xi"];

hookfile["hook_pre_lanczosinit"];
If[TRI != "manual" && TRI != "manual_nambu" && TRI != "manual_nambu_new" && !option["GENERATE_TEMPLATE"],
  lanczosinit[];
];
hookfile["hook_post_lanczosinit"];

dothelanczos[];

(* Handle exceptions *)
If[TRI == "manual_nambu",
  If[SYMTYPE == "SPU1",
    sckappa[a_][n_] := 0;
    scdelta[a_][n_] := 1(zetaR[a][n]); (* on-site 'rung' term is the same as pairing *)
    (* zetaR is loaded only if RUNGS=True. Beware: not tested, implementation not complete. *)
  ];
  If[SYMTYPE == "SPSU2",
    sckappa[a_][n_] := 0; (* zero for problems without energy-dependence of phases *)
    loadtablescdelta[]; (* loaded from scdelta.dat *)
  ];
  If[SYMTYPE == "P" || SYMTYPE == "PP",
    sckappa[a_][n_] := 0;
    loadtablescdelta[];
  ];
];

If[TRI == "manual_nambu_new",
  If[SYMTYPE == "SPSU2" || SYMTYPE == "SPU1" || SYMTYPE == "SPZ4",
    loadtablescdelta[]; (* loaded from scdelta.dat *)
    loadtablesckappa[]; (* loaded from sckappa.dat *)
  ];
];

If[paramexists["disccheck"],
  discretizationChecks[];
];

(* TRAP: At this point, thetaCh should be known. *)
If[!ValueQ[ thetaCh[1] ],
  MyError["Unknown BAND type."];
];

MyPrintForm["BAND=`` thetaCh=``", BAND,
  cstr10 /@ Array[thetaCh, COEFCHANNELS] ];

(* Staggered potential in the Wilson chain for problems with hard gap or
with BCS gap (after suitable p-h and Bogoljubov transformations). NOTE: we
add it to dzeta[] determined by the energy-dependent hybridisation function!
See Yoshioka, Ohashi, J. Phys. Soc. Japan, 69 1812 (2002), Eq. (2.19). Note
that zeta[a][0] = -Delta. This is multiplied by faktor to obtain
-Deltatilde.  See Eq. (2.19) with N=-1 and factor out Lambda^(-1/2) to
obtain H=Himp + Sqrt[Gamma] hop - Delta (n-1). *)

zeta[a_][n_] := dzeta[a][n] +
  If[paramexists["gap"], - (-1)^n paramnum["gap"], 0];

gapdefined = False;

hookfile["hook_bcs"];
SetAttributes[pairingDefinedQ, HoldFirst];
pairingDefinedQ[s_] := OwnValues[s] =!= {} || DownValues[s] =!= {} || SubValues[s] =!= {};
Module[{custom, gaps},
  (* A site-specific definition takes precedence over a constant pattern, even
     if the model or hook did not set gapdefined. *)
  custom = gapdefined || pairingDefinedQ[scdelta] || pairingDefinedQ[sckappa];
  If[(TrueQ[requireSDSGaps] || (RKPW && isSC[])) && (custom || pairingDefinedQ[coefdelta] || pairingDefinedQ[coefkappa]),
    MyError[If[TrueQ[requireSDSGaps], MODEL <> "/" <> VARIANT, "rkpw"],
      " does not support hook-defined pairing tables; use explicit constant bcsgap parameters",
      If[TrueQ[requireSDSGaps], ".", " or tri=old."]]];
  If[bcsGapKeys =!= {} && (custom || StringStartsQ[TRI, "manual_nambu"]),
    MyError["The bcsgap parameters conflict with the pairing tables of ",
      If[StringStartsQ[TRI, "manual_nambu"], "tri=" <> TRI, "hook_bcs"], "."]];
  If[!gapdefined,
    gaps = constantBCSGaps[];
    If[gaps === {} && isSC[] && !custom,
      (* Without the gap the bath would silently be a normal metal. *)
      If[MemberQ[{"SPSU2", "SPSU2LR", "SPU1", "SPU1LR"}, SYMTYPE] && !StringStartsQ[TRI, "manual_nambu"] && !option["GENERATE_TEMPLATE"],
        MyError["symtype=", SYMTYPE, " requires bcsgap, or bcsgap1, bcsgap2, ... for each channel. Set bcsgap=0 for a bath without pairing."]];
      gaps = {0}];
    If[gaps =!= {},
      If[Length[gaps] == 1, scdelta[_][_] = First[gaps],
        Do[scdelta[a][_] = gaps[[1 + Mod[a - 1, CHANNELS]]], {a, COEFCHANNELS}]];
      sckappa[_][_] = 0;
      gapdefined = True;
    ];
  ];
];

(* *** Bulk magnetic field support. *** *)

If[POLARIZED && (isQSZ[] || isQSZ4[]) && paramexists["globalB"],
  For[i = 1, i <= CHANNELS, i++,
    zeta[i][0] = zeta[i][0] + (1/2) paramnum["globalB"];
    zeta[i+CHANNELS][0] = zeta[i+CHANNELS][0] - (1/2) paramnum["globalB"];
  ];
];

If[POLARIZED && isU1[] && paramexists["globalB"],
  For[i = 1, i <= CHANNELS, i++,
    zeta[i][0] = zeta[i][0] - (1/2) paramnum["globalB"];
    zeta[i+CHANNELS][0] = zeta[i+CHANNELS][0] + (1/2) paramnum["globalB"];
  ];
];

(* Compare with globalB! This one modifies all coefficients. *)
If[POLARIZED && (isSPU1[] || isSPZ4[] || isP[] || isPP[] || isNONE[]) && paramexists["globalh"],
  For[i = 1, i <= CHANNELS, i++,
    For[m = 0, m <= mMAX, m++,
      zeta[i][m] = zeta[i][m] + (1/2) paramnum["globalh"];
      zeta[i+CHANNELS][m] = zeta[i+CHANNELS][m] - (1/2) paramnum["globalh"];
    ];
  ];
];


showtable[name_, channel_, table_] := Module[{},
  MyPrintForm["`` (channel ``)", name, channel];
  MyPrint[cstr10[First[#]]]& /@ table;
  (* XXX
  If[(And @@ Map[Element[#, Reals]&, table]) != True,
    MyError["showtable: Coefficients must be real numbers."];
  ];
  *)
];

OUTPREC = 20;

(* Legacy interface for building Wilson chain coefficient tables *)
Module[{a, precxi, preczeta, raw, scaled},
  For[a = 1, a <= COEFCHANNELS, a++,
      MyPrintForm["Discretization (channel ``)", a];

      If[RKPW && !option["GENERATE_TEMPLATE"], (* a template contains no chain *)
        (* Validate the physical onsite terms as well as the reconstructed
           chain. Exact binary products give one checked machine rounding,
           including subnormals, without evaluator overflow fallback. *)
        raw = Quiet[Table[{xi[a][i], zeta[a][i]}, {i, 0, DISCNMAX}], {General::munfl, General::ovfl}];
        scaled = Quiet[N[SetPrecision[rkpwBandscale, Infinity] SetPrecision[raw, Infinity], MachinePrecision],
          {General::munfl, General::ovfl}];
        If[!MatrixQ[scaled, (Head[#] === Real && MachineNumberQ[#]) &] ||
            !And @@ MapThread[(#2 != 0. || TrueQ[#1 == 0]) &, {Flatten[raw], Flatten[scaled]}],
          MyError["rkpw: nonrepresentable final scaled coefficient (nonfinite or nonzero rounded to zero), channel ", a, "."];
        ];
        xitable[a] = List /@ scaled[[All, 1]];
        zetatable[a] = List /@ scaled[[All, 2]],
        xitable[a]   = Table[{N[bandrescale xi[a][i],   OUTPREC]}, {i, 0, DISCNMAX}];
        zetatable[a] = Table[{N[bandrescale zeta[a][i], OUTPREC]}, {i, 0, DISCNMAX}];
      ];

      showtable["xitable", a, xitable[a]];
      showtable["zetatable", a, zetatable[a]];
      MyPrint["Precision last xi:", precxi = Precision[xi[a][DISCNMAX]] ];
      MyPrint["Precision last zeta: ", preczeta = Precision[zeta[a][DISCNMAX]] ];

      If[RUNGS,
        xiRtable[a]   = Table[{N[bandrescale xiR[a][i],   OUTPREC]}, {i, 0, DISCNMAX}];
        zetaRtable[a] = Table[{N[bandrescale zetaR[a][i], OUTPREC]}, {i, 0, DISCNMAX}];

        showtable["xiRtable", a, xiRtable[a]];
        showtable["zetaRtable", a, zetaRtable[a]];
      ];

      If[isSC[],  (* Superconducting host *)
        scdeltatable[a] = Table[{N[bandrescale scdelta[a][i], OUTPREC]}, {i, 0, DISCNMAX}];
        sckappatable[a] = Table[{N[bandrescale sckappa[a][i], OUTPREC]}, {i, 0, DISCNMAX}];

        showtable["scdeltatable", a, scdeltatable[a]];
        showtable["sckappatable", a, sckappatable[a]];
      ];

      eptable[a]  = Table[{N[de[a, m], OUTPREC]},      {m, 0, mMAX}];
      emtable[a]  = Table[{N[deminus[a, m], OUTPREC]}, {m, 0, mMAX}];
      u0ptable[a] = Table[{N[du[a][0, m], OUTPREC]},   {m, 0, mMAX}];
      u0mtable[a] = Table[{N[dv[a][0, m], OUTPREC]},   {m, 0, mMAX}];
    ];
];

MyPrint["Discretization done."];
timeadd["xi"];
