(* nrginit already read customoperators.m. *)
If[ValueQ[autoSymLegacy], {},
Join[{},
  mtDoubletOp["asA_d_u", d[CR, UP]],
  mtDoubletOp["asA_d_d", d[CR, DO]],
  mtSingletOp["asn_d", number[d[]]],
  mtSingletOp["asQsq_d", isozsq[d[]]],
  mtSingletOp["asSz_d", spinz[d[]]],
  mtDoubletOp["asHole_d_u", d[AN, DO]],
  mtDoubletOp["asHole_d_d", -d[AN, UP]],
  {}
]]
