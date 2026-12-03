Module[{t = {}, floquetKets},
  If[ValueQ[bvc],
    floquetKets = Cases[bvc, state_ket :> Apply[List, state], Infinity];
    If[floquetKets === {} ||
       !Apply[And, Map[Length[#] == 3 && Take[#, 2] === {0, 0} &&
                        MemberQ[Range[-ncut, ncut], Last[#]]&, floquetKets]],
      MyError["Floquet coordinate is not the final basis coordinate."]
    ];
  ];
  t = Join[t, mtSingletOp["m", opm]];
  t = Join[t, mtSingletOp["m^2", opm2]];
  t
]
