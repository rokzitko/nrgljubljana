sp2k 1 1
# Two spin-1/2 moments, -0.24 S1.S2 + 0.2 S1.s0.
sector s 0 1 0 1  0.18
sector t 2 1 0 1 -0.06
tensor S1 2 1 0
block S1 t t 0  0.7071067811865476
block S1 t s 0  0.5
block S1 s t 0 -0.8660254037844386
spin_exchange S1 0.2
