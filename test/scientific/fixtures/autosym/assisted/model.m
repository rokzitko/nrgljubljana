(* AutoSym: literal impurity + site-zero cluster, Ninit=0. *)
def1ch[1];

H1 = (3/2) * isozsq[d[]];
Hsite0 = 0;
Hc = hop[d[], f[0]] +
    (1/3) * nc[d[CR, DO], d[CR, UP], d[AN, DO], f[AN, 0, UP]] +
    (-1/3) * nc[d[CR, DO], d[CR, UP], d[AN, UP], f[AN, 0, DO]] +
    (1/3) * nc[d[CR, DO], f[CR, 0, UP], d[AN, DO], d[AN, UP]] +
    (-1/3) * nc[d[CR, UP], f[CR, 0, DO], d[AN, DO], d[AN, UP]];
H = H1 + Hsite0 + Hc;
