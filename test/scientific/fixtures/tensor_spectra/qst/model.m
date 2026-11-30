def3ch[0];
H0 = H0 /. {f[t_, 0, s_] :> f[t, -1, s], f[t_, 1, s_] :> f[t, 0, s], f[t_, 2, s_] :> f[t, +1, s]};
H = H0;
orbmomentz[F] = number[f[1]] - number[f[-1]];
orbmomentplus[F] = Sqrt[2] Sum[
  nc[f[CR, 1, spin], f[AN, 0, spin]] + nc[f[CR, 0, spin], f[AN, -1, spin]],
  {spin, {UP, DO}}];
orbmomentminus[F] = conj[orbmomentplus[F]];
