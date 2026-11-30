# NS-DB01 — dissipative barrier and conditional continuum bridge

On the 2π-periodic torus, zero-mean incompressible unforced flow with ν>0.
Define X_s(u)=Σ_{k≠0}|k|^s |û_k| (Euclidean norm of complex vector).
The Leray projector is contractive; p·û_p=0 implies q·û_p=k·û_p when k=p+q. Hence X_-1(B(u,u))≤X_0(u)^2≤X_-1(u)X_1(u) by weighted Cauchy–Schwarz. The upper Dini derivative obeys

    d⁺X_-1/dt + ν X_1 ≤ X_-1 X_1.

If X_-1(t0)<ν, continuity and the differential inequality give invariant monotone decay and ∫_{t0}^t X_1≤X_-1(t0)/(ν-X_-1(t0)) for all smooth continuation times. The sup norm of curl is at most X_1; the standard BKM continuation criterion then rules out a finite singularity after a *verified* entry. This is the known critical Fourier small-data mechanism, not a new unconditional proof. It need not imply m=Z/E is monotone. Separately X_0<ν gives enstrophy monotonicity via |<Au,B>|≤||u||∞ ||∇u||₂ ||Au||₂≤X_0||Au||₂² and Poincaré (minimum |k|=1).

To turn a numerical crossing into a verified entry, let v(t) be a differentiable divergence-free approximate trajectory including time reconstruction, and R=v_t+νAv−B(v,v), in the full Fourier space including omitted modes. With e=u−v and y=X_-1(e), z=X_1(e), V=X_0(v), the bilinear estimate gives y'+νz≤2V√(yz)+yz+X_-1(R). While y≤ν/4, Young's inequality with δ=ν/4 gives y'≤(4V²/ν)y+X_-1(R), retaining at least ν/2 of dissipation. A rigorous integral upper envelope L(t), e.g. via Gronwall with outward-rounded bounds on V and R and certified initial error, must remain below ν/4 on the full bridge; entry follows if X_-1(v(t0))+L(t0)<ν. The current module does not compute such an enclosure. Approximate norm crossings, tail energy and sampled balance residuals do not certify it.

Eight numerical cases: analytic shear, small cyclic, above-threshold cyclic, Taylor–Green, OSC04 oscillator, low-viscosity cyclic, random phase, coherent stress. Independent space and time refinement, full retained-mode Fourier norms, nonlinear bound and energy/enstrophy checks. A 0.9ν candidate threshold leaves a diagnostic margin but is not a certificate. No assumed universal negative feedback; failure to cross is not evidence of singularity. UNKNOWN is mandatory for general regularity.
