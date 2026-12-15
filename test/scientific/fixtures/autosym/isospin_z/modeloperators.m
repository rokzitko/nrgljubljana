(* nrginit already read customoperators.m. *)
If[ValueQ[autoSymLegacy], {},
Join[{},
  mtDoubletOp["asA_d", d[#1, #2]&, -1],
  mtSingletOp["asQsq_d", isozsq[d[]]],
  mtSingletOp["asSz_d", spinz[d[]]],
  {}
]]
