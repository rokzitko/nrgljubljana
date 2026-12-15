(* nrginit already read customoperators.m. *)
If[ValueQ[autoSymLegacy], {},
Join[{},
  mtDoubletOp["asA_d", If[#2 == UP, d[CR, UP], d[CR, DO]]&],
  mtSingletOp["asn_d", number[d[]]],
  mtSingletOp["asQsq_d", isozsq[d[]]],
  mtSingletOp["asSz_d", spinz[d[]]],
  mtDoubletOp["asHole_d", If[#2 == UP, d[AN, DO], -d[AN, UP]]&],
  {}
]]
