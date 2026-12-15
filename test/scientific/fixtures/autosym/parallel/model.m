(* AutoSym: literal impurity + site-zero cluster, Ninit=0. *)
def1ch[2];

H1 = 2 * isozsq[d[]] +
    (-1/3) * number[d[]] +
    2 * isozsq[a[]] +
    (-1/3) * number[a[]] +
    (-1/3) +
    -nc[a[CR, DO], d[CR, DO], a[AN, DO], d[AN, DO]] +
    -nc[a[CR, DO], d[CR, UP], a[AN, DO], d[AN, UP]] +
    -nc[a[CR, UP], d[CR, DO], a[AN, UP], d[AN, DO]] +
    -nc[a[CR, UP], d[CR, UP], a[AN, UP], d[AN, UP]];
Hsite0 = 0;
Hc = hop[d[], f[0]] +
    hop[a[], f[0]];
H = H1 + Hsite0 + Hc;
