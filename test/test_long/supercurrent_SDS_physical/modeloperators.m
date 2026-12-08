(* For the local model and Mathematica ONE/SDS. Native ONE/SDS exports its own jc2. *)
mtSingletOp["jc2",
  (gammaPol/2) (Cos[phi/4] hop[f[1], d[]] - Sin[phi/4] hop[f[0], d[]]) /. params]
