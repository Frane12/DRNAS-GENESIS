# Particular radial qJ vs full and projected Fourier transport: numerical result
Run [51852245027](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51852245027) completed actual native field t=.5615 N192 K41. Frozen protocol 2a264938a5780e28cc97637220cd9b3243d3a219. Full unprojected C(M)=½∫W′qJ exactly in continuum; with receiver projection C(M)=C(T)+C(M−T), not C(T) alone. Numerical comparisons:

| Fourier grid | full C(M) | projected C(T) | complementary C(M−T) | partition residual |
|--|--:|--:|--:|--:|
| 180 | 1.5282103643 | 2.1775883218 | -0.64937795756 | 8.882e-16 |
| 250 | 1.5282103310 | 2.1775882697 | -0.64937793867 | -1.110e-16 |

| x/z grid | direct total radial | low q | high q | partition residual |
|--|--:|--:|--:|--:|
| 96/48 | 1.3481253124 | 2.1373743198 | -0.78924900741 | -2.109e-15 |
| 128/64 | 1.5797675006 | 2.3442826058 | -0.76451510520 | 5.107e-15 |

Direct spatial quadrature changes +1.3481→+1.5798; stable Fourier reference +1.528210331. Fine direct difference .05155717; no sign/magnitude certification of low/high radial partition, only exact discrete partition and measured refinement. Receiver complement is negative and substantial at same sample in independent spectral quadrature; adding raw qJ to projected C(T) would double-count. No inferred uniform bound or matched R_rem claim. ¾D₃ untouched.
