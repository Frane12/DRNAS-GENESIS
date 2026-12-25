# Exact original axial high-order H1 carry

Run 51843798793 completed 4/4. Full exact signed Fourier residuals, not truncated, to degree 8 and 10. For order 4 and 5, max coordinate frequency <=10 and <=12 respectively, no grid approximation.

|Order|sharp h=1e-4|sharp h=1e-5|crude h=1e-5|
|--|--:|--:|--:|
|2|0.011|0.01105|0.01053|
|3|0.0243|0.02432|0.02276|
|4|0.0384|0.03848|0.03573|
|5|0.0518|0.05187|0.04804|

All starts exact original axial initial field t=0. E=||u-v||_2, X=||∇(u-v)||_2, guard X<=ν/16−1e−9. At order 5 final t=.05187, E≤1.2857807357e−5 and X≤6.2469082008e−5. Next slab rejected by mathematical guard, not physical event. These are H1 bounds, not pointwise jet/pressure or event certificates. No new physical D3 expenditure.

Sharp α: S_v trace-free pointwise, -λmin≤sqrt(2/3)||S_v||F, Fourier mode solenoidal implies ||S_hat||F²=|k|²|v_hat|²/2. Hence α≤sum sqrt(|k|²|v_hat|²/3). Hessian B≤sum |k|²|v_hat|. All square roots outward rational ceil. For degree4 source attribution of the bound is R1 integral 87.712%, Hessian E 2.813%, strain amplification + rounding 9.475%; exact ledger JSON. No claim these are actual fluid energies.

Adaptive pilot uses own local exact Fourier coefficients, then selects conjugate mode pairs, dyadic-rounds and exact Leray projects the chosen center. Computes actual full jump from old polynomial endpoint, adds once to previous E/X. If compute cap or jump budget fail, stops without reset; all accepted full residual outputs retained. The next local approximation center is not asserted to be true solution.
