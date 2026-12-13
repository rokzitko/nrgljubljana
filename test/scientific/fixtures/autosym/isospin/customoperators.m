autoSymLegacy = True;
Join[{},
  mtDoubletOp["asA_d_u", d[#1, #2]&, 1],
  mtDoubletOp["asA_d_d", d[#1, #2]&, 0],
  mtSingletOp["asQsq_d", isozsq[d[]]],
  mtSingletOp["asSz_d", spinz[d[]]],
  {}
]
