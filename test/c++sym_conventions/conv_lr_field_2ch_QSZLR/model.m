def2ch[1];
snegrealconstants[U, V, B];
nnop[d[]] = -1;
lrchain = {f[0], d[], f[1]};
Himp = H1 = -U/2 number[d[]] + U hubbard[d[]] + B spinz[d[]];
Hhyb = Hc = V hop[f[0], d[]] + V hop[f[1], d[]];
H = Expand[H0 + Himp + Hc];
