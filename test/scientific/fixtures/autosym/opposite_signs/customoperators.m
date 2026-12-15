autoSymLegacy = True;
Join[{},
  mtDoubletOp["asA", f[#1, 0, #2]&, 0],
  mtSingletOp["asQ", isozsq[f[1]]],
  {}
]
