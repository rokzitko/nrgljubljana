(* nrginit already read customoperators.m. *)
If[ValueQ[autoSymLegacy], {},
Join[{},
  mtDoubletOp["asA_d_u", {d[CR, UP], -d[AN, DO]}],
  mtDoubletOp["asA_d_d", {d[CR, DO], d[AN, UP]}],
  mtSingletOp["asQsq_d", isozsq[d[]]],
  mtSingletOp["asSz_d", spinz[d[]]],
  {}
]]
