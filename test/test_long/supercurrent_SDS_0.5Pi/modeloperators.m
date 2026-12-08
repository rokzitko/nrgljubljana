(* ONE/SDS: jc2 = 2 dHc/dphi. The phi/4 weights leave a factor of 1/2. *)
mtSingletOp["jc2",
  (gammaPol/2) (Cos[phi/4] hop[f[1], d[]] - Sin[phi/4] hop[f[0], d[]]) /. params]
