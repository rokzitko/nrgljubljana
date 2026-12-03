(* Two-orbital charging model from nrginit/models.m. *)
def2ch[2];
Hc = gammaPolCh[1] hop[f[0], d[]] + gammaPolCh[2] hop[f[1], a[]];
H1 = (delta-Borb) number[d[]] + B spinz[d[]];
Ha = (delta+Borb) number[a[]] + B spinz[a[]];
Had = U/2 pow[number[d[]] + number[a[]] - phi, 2];
H = H0 + H1 + Ha + Hc + Had;
lrchain = {f[0], d[], a[], f[1]};
