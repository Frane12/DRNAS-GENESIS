# Same extreme witness: N160 from .051525 to genuine spectral gate

Continuation of commit 6e6c6c19d4758a61586be1fec746c7e989b6ab2b. Initial accepted full Fourier NPZ SHA256 9cae363a224f0fb44e390da53c9263dfaf94b079a4481697dcbab729c3ab89f6 at t=.051525. ν=10⁻⁸, periodic full three-component NS, same spherical Fourier Galerkin and normalized volume convention E=||u||²/2, Z=||ω||², H=P−D=Z′/2, J′=H₊²/Z³. No historical global J before t=.045 was reconstructed. All ledgers here are local segment ledgers.

Primary N160 fixed h=.000075, CFL guard .2, every RK stage and endpoint spectral D-tail guard 1e-4. Reached actual accepted t=.0597, step109, then next stage2 exceeded guard; accepted tail 9.9714090053e-5. H=24919.600950287357, Z=2640.949864125783, D=.0015195190138134244, E=50.00500694907092. H positive on every saved observation. Segment J=Jr=.0002731096303681849; ν∫Z dt=.000000200471277449. No physical gašenje inferred. Reference local temporal/spatial comparison anchor is original accepted step80 t=.057525 with SHA256 17ef2e93cdf359c2b4bdbad60c624b526f744f11983a70941f8eeafcaa97bc07. It is not a replay of the entire prior history.

## Raw geometry and pressure component observations, no normalizer claim

Fixed ε=δ=.1348250064. Both K20/grid128 and K26/grid160 are *filtered polynomial tangent* diagnostics, not the unfiltered continuum. At anchor .051525 and at gate .0597 on same N160 trajectory:
- K26 retained D 99.771% and 98.694%, respectively. Raw S′ 4588.113746 → 5161.462017.
- Vorticity inventory derivative 3283.710461 → 4140.419396 (~71.6% → 80.2% of S′). The active cutoff equals 1 at quadrature points; this is filtered H/6, not an independent pressure/geometric reservoir.
- Non-enstrophy geometry-pressure stock derivative (A+U+W)′ 1304.403285 → 1021.042620, still positive but **21.72% lower**. Pressure stock derivative 1105.413569 → 675.192742, still positive. Transverse derivative .931209 →235.352143. Axial derivative 198.058508 →110.497736.
- Signed exchange Q (pressure to transverse because Q<0) magnitude 379.789975→560.407328; X (transverse to axial because X>0) 378.858758→325.055174; Y (axial to vorticity inventory) 3283.710618→4140.419646. Material pressure source 1485.203546→1235.600070; plane source 3615.121230→4496.745389. Exact edge algebra; numerical directions observed, not enforced. The individual stocks remain NONNEGATIVE. These are geometric stock transfers, not added kinetic-energy transfers/dissipation.
- K20 gives similar decline 1308.266496→995.106694 in the non-enstrophy derivative though D retention drops 98.71%→95.22%; K26 is the stronger of these two checks. All four component algebra residuals ≲1e-12 absolute, seven general symbolic checks exactly zero (see symbolic_checks.txt).
- No physical discharge of non-enstrophy stock is confirmed yet. Raw stock growth and normalized stock decline are distinct.

The analytical proof in ../../SIGNED-GEOMETRIC-EXCHANGE-PATH.md isolates each component, establishes summable complete signed pressure-to-vorticity path cuts (also with actual causal kernel), separates V=Z/12−V_low, and compares closed store/path defect per record block to the proven energetic record cost. Generic HF source remains open. No double-counting or new assumptions.

The binary compact archive is lossless Hermitian half-array representation, validated by Fourier-byte SHA. Reconstruct the native NPZ using pack_checkpoint.py from previous causal_segment5, as documented there, and validate manifest parts in order. All actual snapshots' hashes/metadata are kept in accepted_state_manifests.json. Use paired exact NPZ and JSON when restarting.
