(* Highest-weight (Q, 2J+1) basis for p-like orbital triplets with spin-1/2, labelled by the total angular momentum
   J = L + S. Each triplet {o[1], o[0], o[-1]} has orbital projections m_l = +1, 0, -1; L_+ = Sqrt[2] Sum_sigma
   (o[1]^dag o[0] + o[0]^dag o[-1]) for each triplet (Condon-Shortley phases), S_+ the total spin raising operator.
   Q is measured from half filling. The representative states have J_z = J; any orthonormal basis of the highest
   weights of a (Q, J) subspace is valid. Loading this file outside SYMTYPE="QJ" only defines the constructor. *)
qjbasisvc::triplets = "Supply a list of orbital triplets {o[1], o[0], o[-1]} that covers the operator list exactly once.";
qjbasisvc::dimension = "The QJ basis does not span the fermionic Hilbert space.";

qjbasisvc[ops_List, triplets_List] := Module[{b, n, occ, twojz, q, jplus, sectors, result, ml},
  If[!MatchQ[triplets, {{_, _, _} ...}] || Sort[Flatten[triplets]] =!= Sort[ops],
    Message[qjbasisvc::triplets]; Return[$Failed]
  ];
  b = makebasis[ops];
  n = Length[b];
  ml = Flatten[Map[Thread[# -> {1, 0, -1}]&, triplets]];
  (* 2 J_z of each creation operator in the basis *)
  twojz = b /. op_?fermionQ[CR, j___, sp_] :> 2 (op[j] /. ml) + If[sp == UP, 1, -1];
  jplus =Sum[Sqrt[2] (nc[t[[1]] /. o_[k___] :> o[CR, k, s], t[[2]] /. o_[k___] :> o[AN, k, s]] +
                       nc[t[[2]] /. o_[k___] :> o[CR, k, s], t[[3]] /. o_[k___] :> o[AN, k, s]]), {t, triplets}, {s, {UP, DO}}] +
          Sum[spinplus[o], {o, ops}];
  occ = Table[IntegerDigits[i, 2, n], {i, 0, 2^n - 1}];
  sectors = GatherBy[occ, {Total[#] - n/2, twojz . #}&];
  sectors = Association[Map[({Total[First[#]] - n/2, twojz . First[#]} -> (vc @@@ #))&, sectors]];
  result = {};
  Do[
    With[{qq = key[[1]], tjz = key[[2]]},
      If[tjz >= 0,
        Module[{basis = sectors[key], target, m, null},
          target = Lookup[sectors, Key[{qq, tjz + 2}], {}];
          null = If[target === {}, IdentityMatrix[Length[basis]],
                   m = matrixrepresentationvc[jplus, target, basis];
                   NullSpace[m]];
          If[null =!= {},
            null = Orthogonalize[null];
            AppendTo[result, {{qq, tjz + 1}, Map[Expand[# . basis]&, null]}]
          ]
        ]
      ]
    ],
    {key, Keys[sectors]}
  ];
  result = mergebasis[result];
  If[Total[(#[[1, 2]] Length[#[[2]]]) & /@ result] =!= 4^Length[ops],
    Message[qjbasisvc::dimension]; Return[$Failed]
  ];
  result
];

(* The bath orbitals are f[1], f[0], f[-1] (m_l = +1, 0, -1); models must use these labels in H. Impurity orbitals
   form triplets given in qjImpurityTriplets ({} for a bath-only model). *)
If[SYMTYPE === "QJ", Module[{},
  If[!TrueQ[CHANNELS == 3],
    MyError["QJ requires exactly three channels."]; Return[$Failed]
  ];
  If[!TrueQ[Ninit == 0],
    MyError["QJ supports only Ninit=0."]; Return[$Failed]
  ];
  If[option["READBASIS"],
    MyError["QJ does not support READBASIS; generate the basis instead."]; Return[$Failed]
  ];
  If[{MAKESPINKET, MAKEORBKET, MAKEPHONON, MAKEPHONONTENSOR, MAKEFLOQUET} =!= {Null, Null, Null, Null, Null},
    MyError["QJ does not support auxiliary spin, orbital, phonon, or Floquet kets."]; Return[$Failed]
  ];
  If[!ValueQ[qjImpurityTriplets], qjImpurityTriplets = {}];
  If[Sort[Flatten[qjImpurityTriplets]] =!= Sort[basopsdot],
    MyError["QJ requires qjImpurityTriplets covering exactly basopsdot ({} for a bath-only model)."]; Return[$Failed]
  ];
  basopsch = {f[1], f[0], f[-1]};
  basisops = basops = Sort[Join[basopsdot, basopsch]];
  NROPS = Length[basisops];
  bvc = qjbasisvc[basisops, Append[qjImpurityTriplets, basopsch]];
  If[bvc === $Failed, MyError["QJ basis construction failed."]; Return[$Failed]];
  vak = vacuum[];
  bz = bzvc2bzop[bvc];
  degnr[{q_, jj_Integer, rest___}] := jj;
]];
