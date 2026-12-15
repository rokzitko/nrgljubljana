sp2k 1 1
# H = U (n_up - 1/2)(n_down - 1/2), U = 0.4
sector spin   1 -1 0 1 -0.1
sector charge 0  1 1 1  0.1
tensor d 1 -1 1
block d charge spin 0 -1.4142135623730951
block d spin charge 0  1.4142135623730951
hybridize d 0.16
# Charge pseudospin: I_z = (n-1)/2.
tensor I 0 1 2
block I charge charge 0 0.8660254037844386
