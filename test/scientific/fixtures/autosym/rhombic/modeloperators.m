(* nrginit already read customoperators.m. *)
If[ValueQ[autoSymLegacy], {},
Join[{},
  mtDoubletOp["asA", If[#2 == UP, d[CR, UP], d[CR, DO]]&],
  mtTripletOp["asX", (1/2) * nc[d[CR, DO], d[AN, UP]] +
    (1/2) * nc[d[CR, UP], d[AN, DO]]],
  {}
]]
