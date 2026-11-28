(* Impurity orbital with an index, orbital charge Tz=-1, coupled to the Tz=-1 bath orbital *)
def3ch[1];
impuritybasis = {d[1]};
qsztzImpurityCharges = {d[1] -> -1};
snegrealconstants[eps, U, V, B];
H0 = H0 /. f[ca_, ch_, sp_] :> f[ca, 1 - ch, sp];
Himp = H1 = eps number[d[1]] + U hubbard[d[1]] + B spinz[d[1]];
Hhyb = Hc = V hop[f[-1], d[1]];
H = Expand[H0 + Himp + Hc];
