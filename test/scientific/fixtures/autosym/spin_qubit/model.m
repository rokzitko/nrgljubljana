(* AutoSym: literal impurity + site-zero cluster, Ninit=0. *)
def2ch[1];

H1 = isozsq[d[]];
Hsite0 = bcs[(-1/4), f[0]] +
    bcs[(-1/4), f[1]] +
    ((1/9 - I/7)*Exp[((-1/4*I)*Pi)]) * nc[f[CR, 0, DO], f[AN, 1, DO]] +
    ((1/9 + I/7)*Exp[((-1/4*I)*Pi)]) * nc[f[CR, 0, UP], f[AN, 1, UP]] +
    ((1/9 + I/7)*Exp[((I/4)*Pi)]) * nc[f[CR, 1, DO], f[AN, 0, DO]] +
    ((1/9 - I/7)*Exp[((I/4)*Pi)]) * nc[f[CR, 1, UP], f[AN, 0, UP]];
Hc = genhop[((1/5)*(1/Sqrt[2])*Exp[((I/8)*Pi)]), d[], f[0]] +
    genhop[((1/5)*(1/Sqrt[2])*Exp[((-1/8*I)*Pi)]), d[], f[1]];
H = H1 + Hsite0 + Hc;
