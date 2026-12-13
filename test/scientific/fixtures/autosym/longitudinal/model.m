(* AutoSym: literal impurity + site-zero cluster, Ninit=0. *)
def1ch[1];

H1 = ((1/2)*extraasu) * isozsq[d[]] +
    extraasx * number[d[]] + (1/4) * spinz[d[]] +
    (-1*extraasx);
Hsite0 = 0;
Hc = Sqrt[2*1.5*extraasGammav/Pi] * hop[d[], f[0]];
H = H1 + Hsite0 + Hc;
