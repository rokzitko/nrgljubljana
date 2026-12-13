(* nrginit already read customoperators.m. *)
If[ValueQ[autoSymLegacy], {},
Join[{},
  mtDoubletOp["asA_d", If[#2 == UP, d[CR, UP], d[CR, DO]]&],
  mtSingletOp["asn_d", number[d[]]],
  mtSingletOp["asQsq_d", isozsq[d[]]],
  mtTripletOp["asSz_d", d[]],
  mtDoubletOp["asA_a", If[#2 == UP, a[CR, UP], a[CR, DO]]&],
  mtSingletOp["asn_a", number[a[]]],
  mtSingletOp["asQsq_a", isozsq[a[]]],
  mtTripletOp["asSz_a", a[]],
  {}
]]
