# Actual combined signed I_b on all first100 native P4 slabs, exact correlated moment source
[52132288287](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/52132288287) success. Artifact17985266531 SHA256 adcd7024766448d02d0847d93cf65c6a3cefb0823e9b69565864f7d37ede0396. All 5 original degree4 coefficient hashes checked, actual2213 state/signed-chain/full first100 archive pinned. Exact dependency and record status for each original slab. 384 adaptive rational subintervals (depth<=3); no restart. Same original initial datum, not extreme .08865 witness. 
## Actual full PDE derivative and error transfer, no higher derivative assumption
Let v be exact original degree4 Fourier center, u actual solution, e=u-v. Independent GENESIS anchored proof 7d7bf347c6e3795fdec09c3b01945af4361b967d gives e3<=268800 t^5,e4<=1275000t^5 on [0,.01]; use minimum with inherited historical full polynomial radius for e0..e3, no pointwise H4 inference from H3. H5 bound is available there but not needed. Mean-zero periodic Fourier sums imply ||e||∞<=8e2, ||grad e||∞<=8e3 (sum |k|^-4<64). Exact residual r(t)=v_t-N(v)+nu Lv, coefficient R0/R1 bounds and exact support Kr verified with first four zero. Thus ||r||H2<=2Kr||r||H1 and ||r_t||2 <= Σ_{j=4}^8 j R0_j t^(j-1), no differentiation of approximation error inferred from H3 alone.
True equation e_t=N(u,e)+N(e,v)-nuLe-r with bilinear N(a,b)=-P(a·grad b). Direct H1 product rule and Leray contraction:
 Et1≤||grad u||∞e1+||u||∞e2+8e3||v||H1+8e2||v||H2+nu e3+r1.
 Fourier weighted convolution gives Et2≤32(u3+v3)e3+nu e4+r2. Then e_tt=N(u,e_t)+N(e_t,u)+N(e,v_t)+N(v_t,e)-nuLe_t-r_t and
 Ett0≤||u||∞Et1+8Et2||u||H1+8e2||v_t||H1+||v_t||∞e1+nuEt2+r_t0.
No independent pressure source discarded: full solenoidal Leray dynamics. The divergence-free pressure cancellation is legitimate only in these combined global moments. This does not certify individual pressure/deformation contributions; separately audited physical split required.
Y=<(grad u),(grad u_t)>=(1/2)Z′, Y′=||grad u_t||²+<Lu,u_tt>. Exact center polynomials Z_v, U_v, Y_v=Z_v′/2, Y′_v=Z_v″/2. Error 
 dY≤e1||v_t||H1+(||v||H1+e1)Et1,
 dY′≤(2||v_t||H1+Et1)Et1+e2||v_tt||2+(||v||H2+e2)Ett0.
Before bounding Tα, form exact common center polynomial N_v=Z_vY′_v−4Y_v². Actual numerator error ≤dZ|Y′_v|+(||v||H1²+dZ)dY′+4(2|Y_v|dY+dY²). Divide by true Z and intersect direct signed Tα=Y′−4Y²/Z. Polynomial evaluation uses exact midpoint binomial expansion intersect monomial interval, no decimal arithmetic.
Fixed b=1: chi=UY/(nu Z²), xi=(chi−1)_+/chi when chi>1, activation classified before division. d0=U²/(2nu² Z³), Ib,s=xi d0 Tα, ds/dt=2nu Z/U, Ib,t=xi U/(nu Z²)Tα. Intersect both algebraically identical complete signed expressions. Adaptive subdivision when activation/sign undecided or interval width substantial. Actual 384 subcells integrate signed intervals exactly; unresolved if present would be included in both signs, but here all positive. No additional J_E/A or D3 expenditure.
## Exact origin
Y(0)=7781/16000, Y′(0)=355879781/48000000, Tα(0)=9605800493/1315200000, chi(0)=770319/18769, Ib,s(0)=595587247242417375/2741054583941, matching the independent origin calculation.
## Exact rigorous directed outward rounded display (denominator 10^12)
Original unrounded rational endpoints (including all subcells, error terms, cumulative numerators) are preserved in artifact. Display intervals below independently rounded outward using exact integer floor/ceil, not binary float.
- Y: [486312499996/1000000000000, 565054169471/1000000000000], strict positive on all100.
- Yprime: [6428600160692/1000000000000, 8232395315569/1000000000000], strict positive on all100.
- Talpha: [6279626379505/1000000000000, 8088710160625/1000000000000], strict positive on all100.
- chi: [41041146222985/1000000000000, 47569945428600/1000000000000], strict positive on all100.
- xi: [975634208787/1000000000000, 978978323583/1000000000000], strict positive on all100.
- I_b_s: [186689508889030484/1000000000000, 240567974008593063/1000000000000], strict positive on all100.
- I_b_t: [517342069335205/1000000000000, 666645449446154/1000000000000], strict positive on all100.
- Signed ∫Ib,t dt =∫Ib,s ds: [5840353138005/1000000000000, 6095823925762/1000000000000]; positive integral same; negative magnitude exactly zero.
- First slab signed integral [60126318044/1000000000000, 60139468354/1000000000000]; last [51897366308/1000000000000, 66510191274/1000000000000].
All original 100 active and Y,Y′,Tα,chi,xi,Ib,s,Ib,t strictly positive across each slab. No sign-change observed or assumed beyond interval. Combined source not universal; this periodic trace cannot establish full R³ endpoint, nor individual physical pressure or viscosity split, nor global regularity. Existing reserve unchanged.
