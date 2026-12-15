(* AutoSym: literal impurity + site-zero cluster, Ninit=0. *)
def2ch[2];

H1 = (3/2) * isozsq[d[]] +
    (1/7) * number[d[]] +
    (3/2) * isozsq[a[]] +
    (-1/9) * number[a[]] +
    (-2/63) +
    (1/8) * nc[a[CR, DO], d[CR, DO], a[AN, DO], d[AN, DO]] +
    (-1/8) * nc[a[CR, DO], d[CR, UP], a[AN, DO], d[AN, UP]] +
    (1/4) * nc[a[CR, DO], d[CR, UP], a[AN, UP], d[AN, DO]] +
    (1/4) * nc[a[CR, UP], d[CR, DO], a[AN, DO], d[AN, UP]] +
    (-1/8) * nc[a[CR, UP], d[CR, DO], a[AN, UP], d[AN, DO]] +
    (1/8) * nc[a[CR, UP], d[CR, UP], a[AN, UP], d[AN, UP]];
Hsite0 = 0;
Hc = (1/5) * hop[d[], f[1]] +
    (1/5) * hop[a[], f[0]];
H = H1 + Hsite0 + Hc;
