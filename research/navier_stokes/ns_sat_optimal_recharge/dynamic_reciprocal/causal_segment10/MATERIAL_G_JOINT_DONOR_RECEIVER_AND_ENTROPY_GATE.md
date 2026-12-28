# Material G: joint acceleration donor / receiving gate, with one optional entropy fraction
28 Dec 2026. **PROVED partial finite sectors, independently audited by CORE.** Full signed extreme complement upper OPEN. Uses ordinary kinetic energy, and in the second alternative a single explicitly tracked fraction of the existing G entropy dissipation. Neither alternative spends 3/4 D3. The first is absolute with no entropy fraction.

Notation from MATERIAL_G_LOG_ENTROPY_GEOMETRIC_DEFECT_AND_CONTINUATION.md: g=|G|, psi=D Phi(G), W=D_G psi, H=P G, grad p=−(I−P)G, A=grad u. The pressure-transport tensor is the linear-in-G map
  T_{pt}[Y]=−(I−P)Y tensor u+u tensor P Y.
T_G=T_{pt}[G]+2nu A A^T exactly. For any positive F define actual radial acceleration clip G_l(F)=min(g,F)G/g, continuous at g=0. Clipped G need not be solenoidal; projection is applied to the full clipped vector in the exact linear split. No assertion that projected donors remain spatially supported in the clipping set.

## 1. Absolute bounded-test-derivative refinement
Let B={|grad psi|≤Lambda0}, and Hc=H0(1+Z/Z0)^(3/8) the previous receiving threshold. Put F2=F0(1+Z/Z0)^(1/2) (dimensional fixed F0>0). The true low acceleration donor satisfies
  ||G_l(F2)||_(6/5) ≤ F2^(1/6)||G||1^(5/6)
                    ≤ F2^(1/6) U^(5/12) Z^(5/12).
Use L6/5 Calderón-Zygmund of both projections, ||u||6≤C sqrt Z, on any subregion of B:
  int_B |T_pt[G_l(F2)]:grad psi| ≤ C_data Lambda0 F2^(1/6) U^(5/12) Z^(11/12)
                                  ≤ C_data(1+Z).
This pays low acceleration donors at bounded test derivative even at arbitrarily large receiving speeds. Mixed viscous tensor on all B costs at most Cnu Lambda0 Z. To avoid overlap with previously paid E=B cap {s≤Hc}, claim first its exact payment, then on B\E only pay this low-acceleration donor and the mixed term, once. The new bounded-derivative remaining source is precisely the projected high-acceleration input maintained at a high actual receiving speed. Projection is nonlocal: this is not physical intersection of their spatial supports. On B^c keep the full tensor. Negative D_ang remains intact everywhere.

A general adaptive product gate Lambda F2^(1/6)≤C_data(1+Z)^1/12 pays the low donor on its test-derivative gate, while pressure receiving gate from previous report requires Lambda Hc^(2/3)≤C_data(1+Z)^1/4. The mixed term without other conditions uses bounded Lambda. All are alternative exact ownership partitions, not duplicate savings.

## 2. Stronger all-test-gradient low donor gate (optional single epsilon in G ledger)
Choose F1=F0(1+Z/Z0)^(1/5). On ANY receiving region, including arbitrarily large test derivative:
  ||G_l(F1)||6 ≤ F1^(5/6)||G||1^(1/6);
  ||T_pt[G_l(F1)]||2² ≤ C||u||3²||G_l(F1)||6²
                     ≤ C F1^(5/3) U^(2/3) Z^(2/3)
                     ≤ C_data(1+Z).
Thus its squared tensor norm is time integrable on the original kinetic clock. Also for any fixed physical gradient cap K0, the actual low mixed tensor V_l=2nu 1_{|A|≤K0} A A^T satisfies ||V_l||2²≤4nu² K0² Z. These are pointwise splits of the tensor flux; no PDE for the clipped quantities is asserted.
Use ONE combined paid tensor T_l=T_pt[G_l(F1)]+V_l, with time-integrated ||T_l||2² finite by the two estimates. Keep the two terms together in the entropy contraction. Since W is PSD and W≤I/b, grad psi=W grad G, for each fixed 0<eps<1
  int T_l:grad psi ≤ eps nu int grad G:W grad G
                      + (4eps nu b)^(-1)||T_l||2²
                   = eps(D_rad+D_ang)+C_eps ||T_l||2².
This spends only this single actual G-entropy fraction, using no D3 term. With T_rem=T_G−T_l and J_rem^eps=int T_rem:grad psi−(1−eps)int D_ang, the exact identity gives
  J ≤ C_data,eps + eps int D_rad + J_rem^eps.
As int D_rad=Phi_G(0)+J−Phi_G(t)≤Phi_G(0)+J,
  (1−eps)J ≤ C_data,eps + J_rem^eps.
Therefore J_rem^eps=o(nu²(logX)^(1/3)) on any unbounded record subsequence would suffice. On a hypothetical singular path its normalized liminf must be at least (1−eps)4*9^(1/3)/(C_P C_S³). This is an explicit necessary/sufficient transfer; not a new independent reserve. If using the angular square in the original entropy, track its residual coefficient 1−eps, never use the full angular term again.

## 3. Combine disjoint gates WITHOUT double counting (after selecting option 2)
F2≥F1 with the same dimensional base. Globally remove T_l as above once. Then the remaining pressure-transport high donor is T_pt[G−G_l(F1)], and actual high mixed tensor 2nu 1_{|A|>K0} AA^T. On B:
- Pay all high mixed tensor there from bounded grad psi and int Z.
- On s≤Hc pay the high donor pressure-transport by the previous low receiving estimate (||G−G_l(F1)||6/5≤||G||6/5).
- On s>Hc, pay only the additional intermediate donor T_pt[G_l(F2)−G_l(F1)] with the bound in section 1; its length is at most min(g,F2).
No contributions overlap the global removed low tensor; these are partitions of its exact complement. Thus define actual signed extreme source
  T_ext:grad psi =
    1_{B^c} [T_pt[G−G_l(F1)]+2nu 1_{|A|>K0} AA^T]:grad psi
    +1_{B cap {s>Hc}} T_pt[G−G_l(F2)]:grad psi.
There is no sign presumption on either. The exact combined inequality is
  (1−eps)J ≤ C_data,eps + int T_ext:grad psi − (1−eps) int D_ang.
All integrals through the same actual time t, no resets, endpoints or masks that secretly create budget. This is a joint residual, not an upper bound yet: unbounded test-gradient receiving points can host all high donor and high mixed deformation terms; bounded test-gradient points require both high speed receiver and high acceleration input. Compare actual pressure Hessian and deformation evolution before replacing this joint residual by separate positive upper norms. Global regularity remains OPEN.
