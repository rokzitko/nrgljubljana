def3ch[0];
qstzImpurityCharges = {};
H0 = H0 /. {f[t_, 0, s_] :> f[t, -1, s], f[t_, 1, s_] :> f[t, 0, s], f[t_, 2, s_] :> f[t, +1, s]};
H = H0;
