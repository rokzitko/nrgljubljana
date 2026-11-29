(* Mirror-even doublet (d + a)/Sqrt[2]. For the isospin symmetry types, the Nambu component (#1 = AN) of a combination
   of sites on opposite sublattices carries the relative sign of the sublattices: it is given explicitly, with the
   sublattice index nnop[d[]] = -1 of the whole operator. *)
Module[{t, even},
  even = If[#1 === CR, d[#1, #2] + a[#1, #2], d[#1, #2] - a[#1, #2]]/Sqrt[2] &;
  t = mtDoubletOp["A_lr", even, -1];
  texportable = t;
];

texportable
