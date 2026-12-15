(* AutoSym: literal impurity + site-zero cluster, Ninit=0. *)
def1ch[1];
nnop[d[]] = -1;
nnop[f[0]] = 0;

H1 = (3/2) * isozsq[d[]] +
    (1/4) * spinz[d[]];
Hsite0 = 0;
Hc = hop[d[], f[0]];
H = H1 + Hsite0 + Hc;
