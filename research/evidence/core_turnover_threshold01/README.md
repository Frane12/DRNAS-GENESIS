# CORE turnover threshold 01 — isolated finite test
Pinned parent 929639c1344fe4ce7d5698148d682b3fd16fcf85. No production solver or registry changes.
For the conditional Riccati inequality z'<=-z^2-z+c, z>=0,
integration and Jensen imply m^2+m<=mean(c)+z(0)/S.
The six queries encode finite rational grids and exact fixed averages, with an
independent enumeration and native CORE run.py certificate verification.
At mean c=2, m=1 is feasible in this relaxation; below 2 it is not.
For the synthetic pulse average 67/48 and z(0)<=1, the prefix S=3
does not rule out m>=0.9; S=6 does. These are not physical PDE examples.
The question of a sufficient uniform long-time bound from the full
Navier-Stokes dynamics remains UNKNOWN. No new proof-memory promotion.
