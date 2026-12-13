(* AutoSym: literal impurity + site-zero cluster, Ninit=0. *)
def2ch[1];

H1 = isozsq[d[]];
Hsite0 = bcs[((-1/4)*Exp[((-1/4*I)*Pi)]), f[0]] +
    bcs[((-1/4)*Exp[((I/4)*Pi)]), f[1]] +
    (1/50) * hop[f[0], f[1]];
Hc = (2/15) * hop[d[], f[0]] +
    (2/15) * hop[d[], f[1]] +
    (-1/15*I) * nc[d[CR, DO], f[AN, 0, UP]] +
    (I/15) * nc[d[CR, DO], f[AN, 1, UP]] +
    (-1/15*I) * nc[d[CR, UP], f[AN, 0, DO]] +
    (I/15) * nc[d[CR, UP], f[AN, 1, DO]] +
    (I/15) * nc[f[CR, 0, DO], d[AN, UP]] +
    (I/15) * nc[f[CR, 0, UP], d[AN, DO]] +
    (-1/15*I) * nc[f[CR, 1, DO], d[AN, UP]] +
    (-1/15*I) * nc[f[CR, 1, UP], d[AN, DO]];
H = H1 + Hsite0 + Hc;
