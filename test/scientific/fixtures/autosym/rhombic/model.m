(* AutoSym: literal impurity + site-zero cluster, Ninit=0. *)
def1ch[1];

H1 = (3/2) * isozsq[d[]] +
    (1/5) * number[d[]] +
    (-1/5);
Hsite0 = 0;
Hc = hop[d[], f[0]] +
    -nc[d[CR, DO], f[CR, 0, DO], d[AN, UP], f[AN, 0, UP]] +
    -nc[d[CR, UP], f[CR, 0, UP], d[AN, DO], f[AN, 0, DO]];
H = H1 + Hsite0 + Hc;
