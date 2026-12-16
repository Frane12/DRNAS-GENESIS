# CORE HIGH-RESERVOIR42 — exact recharge-duration law for high-only critical transfer

Base main observed 3d87e0b4788982ceabf794092a1df0ee84dd8b59. Uses ABSORPTION40, EXPOSURE41 and the conditional 6.51R/FLUX38 criterion. Not an independent closure premise; no bibliographic novelty claim. Smooth decaying incompressible unforced R3 prefix; rho,nu>0. Fix M>0, P=P_{|xi|>=M}, h=Pu, l=(I-P)u. E_h=rho||h||_2^2/2, Y_h=||grad h||_2^2. The cutoff is time independent. By orthogonality and divergence-free transport,
 E_h' = I_M-rho nu Y_h,
 I_M=-rho <h,(l.grad)l> -rho <h,(h.grad)l>.
The hhh and l-advecting-h terms vanish in the UNWEIGHTED h energy; they need not vanish in the weighted K budget. The pressure projection vanishes against h. Only h frequencies M<=|xi|<2M can pair with (l.grad)l. Stretching term = -rho int h^T S_l h, S_l=sym grad l; sign not universal. Consequently |I_M|<=2 E_h ||S_l||_infty+sqrt(2rho E_h)||P(l.grad l)||_2. Finite time integrable for fixed M by compact low Fourier support and energy bound. This is a true exchange law, not an assertion that the full weighted high field is autonomous.

## Quantified recharge-duration law
Use Gaussian weight v_K, Phi_h and instantaneous d_h of ABSORPTION40, F_K=Phi_h/d_h, zero when denominator zero. Sobolev and interpolation imply
 |F_K|^4 <= (C_S^4/nu^4)||h||_3^4 <= (2 C_S^6/(rho nu^4)) E_h Y_h.
This holds simultaneously for all K. Squaring the exact reservoir balance yields
 (E_h^2)' = 2 E_h I_M - 2rho nu E_h Y_h,
 hence (E_h^2)' + (rho^2 nu^5/C_S^6)|F_K|^4 <= 2 E_h I_M.
Integrate on any smooth interval [a,b]:
 (rho^2 nu^5/C_S^6) int_a^b |F_K|^4 dt <= E_h(a)^2-E_h(b)^2+2 int_a^b E_h I_M dt.
Also valid for sup_K |F_K| with measurable supremum (continuous K or countable sequence), using same pointwise majorant. In particular for an interval where F_K>=theta>0 throughout,
 E_h(b)^2 + (rho^2 nu^5 theta^4/C_S^6)(b-a) <= E_h(a)^2+2 int_a^b E_h I_M dt.
If no net weighted recharge (int E_h I_M<=0) the duration is at most C_S^6 E_h(a)^2/(rho^2 nu^5 theta^4). If reservoir returns to same energy at end, a sustained event requires weighted signed recharge at least rho^2 nu^5 theta^4 (b-a)/(2 C_S^6). For arbitrary bad set B={sup_K F_K>theta}, total measure <= C_S^6/(rho^2 nu^5 theta^4) [E_h(s)^2+2 int_s^T E_h (I_M)_+ dt]. This follows by integrating the nonnegative majorant over the whole interval, not by dropping endpoint contributions on arbitrary disconnected sets. Units: rho^2 nu^5 is energy squared per time in physical 3D; F_K dimensionless. No monotone Q or V assumption.

## Remaining obstacle, not a proof of global regularity
This controls duration and the actual external-to-h reservoir input. It does NOT control the critical dissipative exposure X_eta=K/(rho nu^2) int [F_K-(1-eta)]_+ d_h dt: the L4(time) bound for F_K does not control its product with d_h (only L1(time) available from total energy). Explicitly even with F_K>=theta on short intervals the energy squared cost can vanish at the critical scaling E_h~rho nu^2/K, dt~1/(nu K^2); weighted recharge can be summable in ordinary energy. This is a scaling obstruction, not an NS singular trajectory. The exact unresolved task is to bound time correlation of positive flux excess with d_h using the signed I_M transfer dynamics, or show the critical normalized input cannot recur. Fixed-M estimates cannot be used with M=K without uniformity/diagonal control. No global proof. No new DNS or numerical measurement this turn. Existing 30 sampled M8 panels from INCREMENT39 are only pointwise evidence; they do not measure I_M or time integral. Next priority: time-resolved I_M and d_h on same path, preferably existing dense states, and a scale-resolved signed input/duration estimate; avoid another static diagnostic if no new information.
