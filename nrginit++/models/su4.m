(* Two-orbital charging model from nrginit/models.m. *)
def2ch[2];
Hc = hybridizationTerm[1, d[]] + hybridizationTerm[2, a[]];
H1 = (delta-Borb) number[d[]] + B spinz[d[]];
Ha = (delta+Borb) number[a[]] + B spinz[a[]];
Had = U/2 pow[number[d[]] + number[a[]] - phi, 2];
Himp = H1 + Ha + Had;
H = H0 + Hc + Himp;
lrchain = {f[0], d[], a[], f[1]};
