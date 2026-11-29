def2ch[2];
snegrealconstants[U, V, t];
nnop[d[]] = -1;
nnop[a[]] = -2;
lrchain = {f[0], d[], a[], f[1]};
Himp = H1 = -U/2 number[d[]] + U hubbard[d[]] - U/2 number[a[]] + U hubbard[a[]] + t hop[d[], a[]];
Hhyb = Hc = V hop[f[0], d[]] + V hop[f[1], a[]];
H = Expand[H0 + Himp + Hc];
