(* AutoSym: literal impurity + site-zero cluster, Ninit=0. *)
def1ch[1];

H1 = (3/2) * isozsq[d[]] +
    (1/2) * spinz[d[]];
Hsite0 = bcs[(1/5 - I/7), f[0]];
Hc = hop[d[], f[0]];
H = H1 + Hsite0 + Hc;
