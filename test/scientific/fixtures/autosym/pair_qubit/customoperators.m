autoSymLegacy = True;
Join[{},
  mtDoubletOp["asA_d_u", (d[CR, UP])&, 1],
  mtDoubletOp["asA_d_d", (d[CR, DO])&, 0],
  mtSingletOp["asn_d", number[d[]]],
  mtSingletOp["asQsq_d", isozsq[d[]]],
  mtSingletOp["asSz_d", spinz[d[]]],
  mtDoubletOp["asHole_d_u", (d[AN, DO])&, 1],
  mtDoubletOp["asHole_d_d", (-d[AN, UP])&, 0],
  {}
]
