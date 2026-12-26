# Exact recenter and packed convolution audit, interim

All arithmetic certificates in this folder are periodic H1 bounds from the original axial exact rational initial datum, not R3 regularity or a pointwise event certificate. Prior E and X are always carried. No physical dissipation allocation is changed.

## Retained tail family (run 51845596785)

Threshold 1e-11: t=0,.01,.0193,.0243, E=1.665192631e-6, X=7.581103506e-6. All 684 represented modes were active, no heat-tail modes. Existing active support evolved by exact local Taylor recurrence; all exterior generated terms included in the full signed residual.

Threshold 1e-9: same three intervals, E=1.665778837e-6, X=7.585206581e-6. 620 active and 64 retained heat modes, H1 tail at first recenter about 2.8865e-9. All 684 endpoint modes retained by selection, zero omitted-tail jump. Tiny rounding remains charged; exponent evaluation remainder is charged separately. Integrated additional nonlinear exponential correction <3.77e-24 in H1 on the second interval, negligible against full polynomial residual 2.533e-6. The third interval was similarly dominated by exterior polynomial residual 2.402e-6. At threshold 1e-11 the tail is empty, so this is not a heat-tail test. Neither claims the complete nonlinear tail is heat-only: the difference is explicitly counted in residual, including all core/tail cross products.

No-drop reference and 1e-7 still running at this archive, not inferred. First attempt run 51845284534 failed before accepted segment due unbound accepted-slab variable; fixed and rerun without changes to mathematical gates.

## Whole-time packed convolution

Baseline Python p3/5: all raw time Fourier coefficients equal independent paired reconstruction, p3 4.016 s whole multiplication vs 0.915 s pair replay; p5 136.009 s vs 17.552 s. GMP p3: 0.431835571 s whole vs original backend pair replay 0.973902247 s. Same exact coefficients and mode counts, signed digit encoding unchanged; GMP p5 running at archive. These are elapsed times on different runner jobs and should not be represented as precise controlled hardware speedups, though the measured p3 improvement is large.
