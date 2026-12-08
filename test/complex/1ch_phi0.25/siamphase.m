def1ch[1];

(* Single lead with hybridization Gamma1 and gap bcsgap1. The Nambu phase
   rotation puts phi/2 in the hopping to the impurity. *)
Hc = gammaPolch1 hopphi[f[0], d[], phi/2];

H = H0 + H1 + Hc;
