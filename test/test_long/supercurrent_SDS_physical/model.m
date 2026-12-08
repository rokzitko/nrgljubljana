(* Symmetric SDS: bcsgap2 = -bcsgap1 on every site, including zero.
   Karrasch et al., Phys. Rev. B 77, 024517 (2008), Appendix A, Eqs. (44),(46). *)
def2ch[1];
sdsgapcheck[];
Hc = gammaPol (Cos[phi/4] hop[f[0], d[]] + Sin[phi/4] hop[f[1], d[]]);
H = H0 + H1 + Hc;
