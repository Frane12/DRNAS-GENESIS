# NS-GLOBAL-SYSTEM-09 — joint weighted energy barrier
Research candidate; no general regularity claim. Based on GLOBAL-08, same unforced periodic PDE, viscosity 1, reference and exact residual.
For v=u-U let L=||v||2, X=||grad v||2, Y=||Delta v||2. On X<q the previous bounds give
L L'+X² <= s L²+F0 L,
X X'+dY² <= a X²+H L X+F1 X.
For lambda>0, W=X²+lambda L², y=sqrt(W), adding these inequalities retains the negative lambda X² term.
For any rational r>=0, Y²>=2r X²-r² L² by integration by parts in ||Delta v+r v||².
Thus y y' <= (a-lambda-2dr)X²+(lambda s+dr²)L²+H LX+F1 X+lambda F0 L.
In (X,sqrt(lambda)L), this is a symmetric matrix with A=a-lambda-2dr, B=s+dr²/lambda, offdiagonal H/(2sqrt(lambda)).
The exact outward upper eigenvalue g=(A+B+sqrt((A-B)²+H²/lambda))/2 gives y'<=g y+F1+sqrt(lambda)F0.
The old rational linear comparison is applied to y, with strict peak<q. This closes the bootstrap without assuming regularity. Carry each accepted weighted norm independently, and intersect with independent bounds from GLOBAL-08. For failed joint candidates use the independent bounds only if verified. No candidate is trusted before exact arithmetic.
Run controls and original/reversed cases using unchanged residual helper. Compare horizons with GLOBAL-08. A tail gate is mandatory for any datum-specific all-time conclusion. Universal regularity remains UNKNOWN. Independent review and NHC registration are required.
