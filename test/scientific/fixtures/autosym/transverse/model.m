(* AutoSym: literal impurity + site-zero cluster, Ninit=0. *)
def1ch[1];

H1 = (3/2) * isozsq[d[]] +
    (I/8) * nc[d[CR, DO], d[AN, UP]] +
    (-1/8*I) * nc[d[CR, UP], d[AN, DO]];
Hsite0 = 0;
Hc = hop[d[], f[0]];
H = H1 + Hsite0 + Hc;
