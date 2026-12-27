# PHYSICS FIRST — causal record kernel and plateau recharge cancellation
24 December 2026. **Exact identities and negative controls. Not a global regularity proof.** This is the same direct record coefficient C, not a new unrelated bound.

## Physical time, not an independently chosen record history
On the actual smooth, unforced NS solution use Z=||omega||², H=P-D=Z'/2, M=max Z, L=log(M/Z0), E'=-νZ. Define A=H_+/(2M²)>=0 on ALL times, including off-record time. On advancing enstrophy records A=F=H/(2Z²) and J_r'=A L'. Since M is locally AC and H_+ is AC,
    A' + 2 L' A = S_phys,
    S_phys = 1_{H>0} H'/(2M²).
Use the true signed H'=P'−D' from the full dynamics:
    P' = ∫ |S_u omega|² − omega·Hess(p) omega
         +ν∫(omega·ΔS_u omega+2 Δomega·S_u omega),
    D' = 2ν⟨−Δu,−Δu_t⟩.
All are computed from the same u. No unphysical time reversal or independent pressure/tensor is introduced. There is no division by H at zero. Integrate forward:
    A(t)=exp(−2L(t)) A(0)
           +∫_0^t exp(−2[L(t)−L(s)]) S_phys(s) ds .
Thus exactly, by Fubini on a smooth prefix,
    J_r(t) = (A(0)/2)(1−exp(−2L(t)))
            + (1/2)∫_0^t (1−exp(−2[L(t)−L(s)])) S_phys(s) ds .
Equivalently 2J_r=A(0)−A(t)+∫S_phys. The kernel lies in [0,1] and is determined by the actual future record advance up to the evaluation time. C is exactly this expression divided by 1+L(t)². This identity retains signed cancellation and does not silently discard recharges occurring off records. It is not a bound on the signed source.

## Exact, genuinely causal restriction on the compensation
If a plateau [s1,s2] has no record advance (L constant), its contribution to the integral at any later t is exactly the common kernel factor times
    [H_+(s2)−H_+(s1)]/(2M²).
Thus all complete internal positive-growth pulses which return H_+ to the old value during that plateau cancel exactly, irrespective of how many there are or how violently they evolve. The actual dissipated energy during the plateau remains spent. These cycles can still change the geometry and future evolution: we do NOT conclude they have no indirect effect. Reentry with H_+(s2)>H_+(s1) is a real residual supply and must be controlled, not discarded.
A negative response AFTER the last accumulated record has kernel zero until new records; it cannot retroactively reduce J_r (which is nondecreasing). It can instead prevent future records. This is the precise physical distinction: either the same fluid never produces another record, or its delayed signed negative response must offset subsequent record supply. The kernel prohibits arbitrary attribution of late energy dissipation to already accumulated record action. No energy is spent twice.

## Physical vs normalization derivative on actual advancing records
For H>0 on advancing records,
    dF/dL = H'/(4HZ) − 2F .
The four physical contributions H'/(4HZ) are strain, pressure, mixed viscosity and −D' from the exact H' balance; −2F is record normalization and NOT physical dissipation. This equation is only on advancing records: off-record reentry is handled by the nonsingular A equation above. The scalar derivative is not enough to prove the required sign and we do not require it pointwise.

## Same-field negative control and actual low-ν chronology
Source: accepted low-primary/half rank3 rows and earlier Euler diagnostic from exactly the same initial rank3 field. No new integrations. On low-half:
- t=.05: physical strain .00388650, pressure .000586194, viscosity −.00000672407, normalization −.00348417, dF/dL=.000981804. H'>0.
- t=.06: physical strain .00321253, pressure .000375263, viscosity −.00000759051, normalization −.00356555, dF/dL=.0000146568.
- t=.10: physical strain .00193698, pressure .0000187953, viscosity −.0000150518, normalization −.00291283, dF/dL=−.000972101. H itself grows from 5239.49 to 12671.14; H' rises from 114778 to 205159. Physical signed viscosity debit grows about 2.24× relative to record derivative units; share of positive physical feeding rises from 0.1503% to 0.7696%. Pressure is still positive, not a sink. Numerical values are conditional on true advancing record, not certified continuum maxima.
- Euler ν=0 control to .05: normalized common stock S_C decreases 19.5986% while raw eta grows 29.6229%, E constant to numerical precision. At ν=67/116700 the same normalized stock decreases 19.5930% while raw eta grows 29.5774%; E decreases slightly. The nearly identical decline is NOT evidence of a uniquely viscous brake. Physical cancellation requires independently observing actual negative viscous/pressure/geometry balance and checking its cumulative signed effect. The joint raw pressure term at .05 is positive in both cases.
These are numerical diagnostic facts, not extrapolated to all data. The intended physical mechanism is possible, but it has not been shown to dominate in the extreme trajectory through arbitrary future reentries. The next accepted N256 trajectory is required to evaluate genuine delayed response; no negative time, interpolation beyond gate, or forced unphysical field evolution.

## Status
Exact: causal kernel, zero direct record-action contribution of completed no-record pulses, and forward-time restriction on how a delayed negative response can contribute. Remaining: actual signed high-sector and net reentry supply through arbitrarily many advancing records. The record coefficient still unbounded by proven dynamics. A physical explanation of general regularity cannot be based on the near-Euler normalization effect.
