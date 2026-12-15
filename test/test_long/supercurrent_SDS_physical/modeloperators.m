(* For the local model. Both initializers export jc2 for ONE/SDS. *)
mtSingletOp["jc2",
  (gammaPol/2) (Cos[phi/4] hop[f[1], d[]] - Sin[phi/4] hop[f[0], d[]]) /. params]
