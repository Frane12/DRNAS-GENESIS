# NS-DB02 — projected symmetric Fourier estimate and exact cyclic bridge

Scope: mean-zero smooth unforced incompressible Navier–Stokes on the 2π-periodic 3-torus, ν>0. Fourier coefficients are volume normalized, Euclidean complex vector norm. No claim about novelty or arbitrary-data regularity.

## 1. Analytic small-data criterion
Define X_s(u)=Σ_{k≠0}|k|^s |û_k|. Let B(a,b)=-P(a·∇b), with P the Leray projection. Solenoidality permits replacing q by k=p+q in û_p·q. For e=k/|k|, P_k=I-ee^T, and any complex vectors a,b,
|P_k[(a·e)b+(b·e)a]| ≤ |a·e||P_k b|+|b·e||P_k a| ≤ |a||b|.
The last bound is ordinary Cauchy–Schwarz on the two nonnegative pairs, using the orthogonal decomposition of each vector. Symmetrize ordered convolution pairs, obtaining X_-1(B(u,u)) ≤ (1/2) X_0(u)^2. More generally X_-1(B(v,w)+B(w,v)) ≤ X_0(v)X_0(w). The zero mode is zero. These estimates include all Fourier modes.

By weighted Cauchy–Schwarz, X_0²≤X_-1 X_1. Taking the upper right norm derivative in the smooth equation gives
D⁺X_-1+(ν-X_-1/2)X_1≤0.
The inequalities may equivalently be integrated on compact subintervals of smooth existence; smooth Fourier sums justify them, including zero individual coefficients. If x0=X_-1(t0)<2ν, the strict invariant barrier gives X_-1(t)≤x0 and ∫X_1≤x0/(ν-x0/2). Since ||curl u||∞≤X_1, the standard vorticity continuation criterion excludes finite maximal smooth time after t0. This is a sufficient small-data criterion, not necessity. It is not a claim that m=Z/E is monotone.

## 2. DB04: Taylor–Green
u0=(a sin x cos y cos z, -a cos x sin y cos z,0), a=2/5, ν=1/5. Eight Fourier modes, each of norm a√2/8 and |k|=√3. Thus X_-1²=2a²/3=8/75<4/25=(2ν)². Hence global smoothness for this exact datum. No numerical bridge needed.

## 3. DB03: cyclic datum starts ABOVE even the improved barrier
u0=a(sin z,sin x,sin y), a=3/20, ν=1/5, X_-1(0)=9/20>2ν. Use the full-space heat solution v(t)=exp(-νt)u0. Put V=X_0(v)=3a exp(-νt). The heat residual is R=-B(v,v). Its nonlinear term consists, up to sign, of the three components a² exp(-2νt) sin y cos z, sin z cos x, sin x cos y; the pressure projection does not alter it since each component is independent of its own coordinate. Exactly twelve Fourier modes of length √2 and magnitude a² exp(-2νt)/4 give r=X_-1(R)=V²/(3√2)≤(71/300)V².

For w=u-v, y=X_-1(w), z=X_1(w), y(0)=0. Apply the symmetric cross estimate:
D⁺y+(ν-y/2)z≤V√(yz)+r.
Under the bootstrap cap y<1/10, ν-y/2≥d=3/20, so Young gives D⁺y≤(V²/(4d))y+r. The full inequality also yields D⁺y+(d/2)z≤(V²/(2d))y+r; hence once the cap is maintained, ∫z is bounded on any time interval of length ≤2. The standard continuation criterion (||curl u||∞≤z+X_1(v), X_1(v)=V) then ensures the smooth solution reaches t=2. This avoids assuming existence through the bridge in advance.

For h=1/100, define rational V_0=9/20, Y_0=0, V_{i+1}=ceil_1e-9(V_i/(1+νh)); since exp(-νh)≤1/(1+νh), V_i bounds V on step i. q_i=V_i²/(4d), r_i=(71/300)V_i², Y_{i+1}=ceil_1e-9((Y_i+h r_i)/(1-h q_i)). Check hq_i<1, Y_{i+1}≥Y_i, Y_{i+1}<1/10. The straight line from Y_i to Y_{i+1} has slope ≥q_i Y_{i+1}+r_i≥q_i Y(t)+r_i and is a supersolution on the entire step. Comparison, with a first-exit bootstrap, proves the cap for every time, not just at endpoints. The separate dissipation estimate prevents a finite maximal time within the bridge. All rounding is upward with exact fractions.

At t=2: V≤0.301764627; y≤0.084358176. X_-1(u)≤V+y≤0.386122803<0.4, margin 0.013877197. The invariant small-data criterion applies thereafter. This establishes global smoothness for the specified cyclic datum by a finite rational arithmetic check and the analytic lemmas above, without Fourier truncation or a computed Navier–Stokes trajectory.

The code checks exact Fourier coefficients, divergence, real conjugacy, the norm squares, each rational supersolution step and final strict inequality. It is not a formal proof-assistant verification of the analytic lemmas, and no new NHC certificate is registered. Universal regularity remains UNKNOWN; independent mathematical review and literature comparison are needed before any novelty claim.
