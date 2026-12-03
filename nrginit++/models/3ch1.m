(* Three-channel projected Kondo model adapted from nrginit/models.m (Rok Zitko). *)
def3ch[1];
nnop[d[]] = -1;
projectedKondo[Jkondo1 spinspin[f[0], d[]] + Jkondo2 spinspin[f[1], d[]] + Jkondo3 spinspin[f[2], d[]]];
H = H0 + H1 + Hc;
