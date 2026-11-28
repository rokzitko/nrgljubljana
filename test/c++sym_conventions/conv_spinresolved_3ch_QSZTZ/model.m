def3ch[1];
qsztzImpurityCharges = {d[] -> 0};
snegrealconstants[eps, U, V, B];
H0 = H0 /. f[ca_, ch_, sp_] :> f[ca, 1 - ch, sp];
Himp = H1 = eps number[d[]] + U hubbard[d[]] + B spinz[d[]];
Hhyb = Hc = V hop[f[0], d[]];
H = Expand[H0 + Himp + Hc];
