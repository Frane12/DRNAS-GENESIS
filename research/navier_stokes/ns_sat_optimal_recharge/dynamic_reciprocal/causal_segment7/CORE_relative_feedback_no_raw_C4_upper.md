# CORE addendum: no-raw-C4 one-sided relative-feedback law

This addendum strengthens the ratio audit f5d1706c7422f341aa6ceae590f911fe97fca993. Same notation. For smooth true u,

G'=2U GA−4ZP−2νF, F'=2U GB−2AP−2ZGA−2ν(U C4−A²), GB=⟨N,L³u⟩.
Since pi=(ell Z−A)/U, the exact Schur complement gives

U||R||²=U C4−A²−F²/G.

Hence the *combined* viscous contribution from F'/F−G'/G is −2νU||R||²/F; no raw C4 upper needed. The exact law is

r'=−GA'/(ell P)+(1−r)[P'/P+(2U GB−2AP−2ZGA)/F−(2U GA−4ZP)/G−2νU||R||²/F].

On ell P>0, GA≥0 (r≤1), the final term is nonpositive. Dropping that term alone provides an upper bound on r' without assuming C4 or ||R||² bounded to T*. It is not a lower bound or evidence r rises. On r>1 the source GA is already nonpositive; the sign of this particular derivative term reverses. The residual is diagnostic; no extra reservation or dissipation debit.

No-C4 terms: P'=∫|Sω|²−ω·Kω −2νΣ_j∫(∂jω)·S(∂jω)−4νΣ_j∫(∂jω)·(∂jS)ω (exact integration by parts of the prior material representation). GA=−∫ cubic in Du,D²u; apply material derivative replacement rules from preceding note, then the three viscous products satisfy
 Δ(fgh)=(Δf)gh+f(Δg)h+fgΔh+2[(∇f·∇g)h+(∇f·∇h)g+(∇g·∇h)f].
 Integral of Δ vanishes. The remaining paired viscous contractions each contains at most D³u, not D⁴u. Pressure derivatives at most ∇³p by Poisson −Δp=tr((Du)²); L² multiplier and H³ u suffice (no L∞ Leray). All transport commutators remain. GB=−Σ_{abc}Σ_{∅≠S⊆{a,b,c}}∫ D_S u·∇D_{S^c}u·D_{abc}u, interpreting repeated derivative positions as distinct; term S=∅ integrates away. Thus GB uses at most D³u. These are exact local-in-smooth-time expressions; denominators G,F,P can degenerate, H³ not uniformly bounded from prior finite clocks. No global closure.
