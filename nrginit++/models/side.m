(* Side-coupled quantum dots from nrginit/models.m. *)
def1ch[2];
nnop[a[]] = 0;
H1a = t hop[d[], a[]];
If[VARIANT == "MAGFIELD", H1 = H1 + B (spinz[d[]] + spinz[a[]])];
H = H0 + H1 + Hc + Ha + H1a;
