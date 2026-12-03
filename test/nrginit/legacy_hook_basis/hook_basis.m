(* Tensor the QSZ basis with an uncoupled spin-1/2. *)
bvc = basistensorproduct[spinbasis[1/2], bvc, {#2[[1]], #2[[2]] + 2 First[#1]} &];
bz = bzvc2bzop[bvc];
