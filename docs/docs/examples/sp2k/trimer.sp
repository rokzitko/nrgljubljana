sp2k 1 1
# 0.2 S1.S2 + 0.12 S2.S3 + 0.23 S3.s0.
# Doublets ordered by S12=0,1. The second ket has an extra phase i.
sector D 1 1 0 2 -0.15 (0,0.05196152422706632) (0,-0.05196152422706632) -0.01
sector Q 3 1 0 1 0.08
tensor S3 2 1 0
block S3 D D 0 0.8660254037844386 0 0 -0.2886751345948129
block S3 Q Q 0 0.6454972243679028
block S3 Q D 0 0 (0,-0.5773502691896258)
block S3 D Q 0 0 (0,-0.816496580927726)
spin_exchange S3 0.23
