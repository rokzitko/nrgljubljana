(* nrginit already read customoperators.m. *)
If[ValueQ[autoSymLegacy], {},
Join[{},
  mtDoubletOp["asA", If[#2 == UP, d[CR, UP], d[CR, DO]]&],
  mtDoubletOp["asB", If[#2 == UP, (-1/2*I) * d[CR, UP] +
    (-I) * nc[d[CR, DO], d[CR, UP], d[AN, DO]], (-1/2*I) * d[CR, DO] +
    (I) * nc[d[CR, DO], d[CR, UP], d[AN, UP]]]&],
  {}
]]
