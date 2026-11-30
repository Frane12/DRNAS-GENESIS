# NS-DB03 — adaptive two-term Duhamel bridge

Scope: zero-mean unforced incompressible flow on the 2π-periodic 3-torus. Reuse the projected symmetric Fourier estimate and continuation argument from DRNAS_NS_DB02.md. Not a formal proof-assistant certificate or a novelty claim.

Rescale physical time by s=νt and velocity by u/ν. The dimensionless viscosity is one. Let U=(sin z,sin x,sin y), r=a/ν≥0 and initial dimensionless velocity rU. Write B(v,w)=-P(v·∇w), A=-Δ, Q=B(U,U), S=B(U,Q)+B(Q,U), W=B(Q,Q). Since AU=U and AQ=2Q, the explicit divergence-free reference v(s)=r exp(-s)U+r² s exp(-2s)Q satisfies v(0)=rU and v_s+Av=r² exp(-2s)Q. Thus its residual is exactly
R=v_s+Av-B(v,v)=-r³ s exp(-3s)S-r⁴ s² exp(-4s)W.

The finite Fourier coefficients of these trigonometric polynomials are computed with exact fractions without dropping modes. U has six modes of length 1 and magnitude 1/2. Q has twelve modes of length √2 and magnitude 1/4. The squared weighted coefficient norms |S_k|²/|k|² are 1/320 (12 modes) and 1/16 (6 modes); for W they are 1/1152 (24 modes). Hence
X_0(v)≤3r exp(-s)+3r² s exp(-2s),
X_-1(v)≤3r exp(-s)+2.122 r² s exp(-2s),
X_-1(R)≤2.171 r³ s exp(-3s)+0.708 r⁴ s² exp(-4s).
All decimals in these bounds are exact upper rational constants.

Let y=X_-1(u/ν-v) and z=X_1(u/ν-v) in dimensionless time. The DB02 estimate gives
D⁺y+(1-y/2)z≤X_0(v)√(yz)+X_-1(R).
For each interval [ih,(i+1)h], h=1/1000, let e_i≥exp(-ih), t_i=(i+1)h. Bound the reference and residual on that entire interval by V_i=3r e_i+3r² t_i e_i² and R_i=2.171r³ t_i e_i³+0.708r⁴ t_i² e_i⁴. Use e_{i+1}=ceil_1e-12(e_i/(1+h)), valid since exp(-h)≤1/(1+h).

With y(ih)≤Y_i, take adaptive cap c_i=Y_i+1/100, d_i=1-c_i/2>0. As long as y<c_i, Young gives D⁺y≤q_i y+R_i, q_i=V_i²/(4d_i). Choose Y_{i+1}=ceil_1e-12((Y_i+h R_i)/(1-h q_i)). Check hq_i<1, Y_i≤Y_{i+1}<c_i<2. The straight-line envelope is a supersolution throughout the step because its slope is at least q_i Y_{i+1}+R_i. The strict cap and comparison exclude a first exit; no sample-only bound is used. Retaining half of d_i in Young also gives D⁺y+(d_i/2)z≤(V_i²/(2d_i))y+R_i. Thus z is integrable on each interval and the BKM continuation criterion excludes any premature end of the smooth solution during this finite bridge.

For r=27/25, 3000 steps give an exact rational upper bound X_-1(u/ν at s=3)<1.651<2. The same envelope applies uniformly to every 0≤r≤27/25, since all upper bounds V_i, R_i and the final reference norm are nonnegative and nondecreasing in r. In physical variables this proves a strict entry into X_-1(u)<2ν at t=3/ν for this family and therefore global smoothness by DB02. This is a sufficient family-specific bound; the true threshold may be much larger, and the bound does not establish anything for arbitrary data.

The script checks coefficient groups, rational constants, each adaptive cap, supersolution and strict final entry. Independent mathematical review remains necessary; no general regularity certificate is claimed.
