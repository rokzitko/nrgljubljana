(* AutoSym: literal impurity + site-zero cluster, Ninit=0. *)
def2ch[0];
nnop[f[0]] = 0;
nnop[f[1]] = -1;

H1 = 0;
Hsite0 = hop[f[0], f[1]];
Hc = 0;
H = H1 + Hsite0 + Hc;
