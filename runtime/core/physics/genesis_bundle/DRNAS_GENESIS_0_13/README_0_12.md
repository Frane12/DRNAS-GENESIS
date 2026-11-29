# DRNAS GENESIS 0.12.0 — proof-program synthesis, transfer and strong controls

Offline continuation of 0.11. The previous README, engines, evidence and results are retained. No native CORE integration or GitHub changes. The new proof engine concerns rational univariate polynomial nonnegativity on a bounded closed interval, and Hermitian 2x2 matrix positivity via two diagonal entries and determinant. It is not a general physics theorem prover. The user supplies a structured mathematical task. SymPy is used for square-free extraction and the Sturm reference; separate standard-library rational checkers verify certificates.

## Run

Install the pinned requirements and use Python without `-O` (older engines use assertions).

```sh
python -m pip install -r requirements.txt
python run_all.py proof examples_0_12/composition.json --seconds 10 --budget 120 > proof.json
python run_all.py proof examples_0_12/composition.json --audit proof.json --seconds 10
python run_all.py sturm examples_0_12/narrow_negative.json --seconds 10 --budget 120 > witness.json
python run_all.py sturm examples_0_12/narrow_negative.json --audit witness.json --seconds 10
```

Inputs: `kind=scalar`, `p` ascending rational coefficients, `interval=[l,u]`; or `kind=matrix2` with ascending coefficients `a,d,b,c` for [[a,b+ic],[b-ic,d]]. Exact rational strings recommended. `PROVED` means every required polynomial is nonnegative on the entire interval; `REFUTED` carries a rational counterexample for a principal minor; `UNKNOWN` means no verified result within permitted search. Audit the output independently. The dispatcher enforces an external wall-time bound; each search has an internal work cap counting attempted transforms/proof tests, not arithmetic instructions. This is research code, not a hardened public service.

## Generated proof programs

The search traverses residual polynomial states and composes square extraction, endpoint factors, Bernstein degree elevation and interval bisection. Bernstein terminal coefficients must all be nonnegative. Each certified leaf on [l,u] is an exact identity in normalized coordinate t:

```
p(l+(u-l)t) = square(t)^2 * t^a * (1-t)^b * sum_j b_j binomial(n,j) t^j (1-t)^(n-j)
```

The verifier uses a separate rational polynomial implementation, checks every coefficient and identity and requires gap-free coverage of the original interval. Negative witnesses must be inside the domain and exactly negative. The author supplied primitives, search rules, limits and test grammars; program combinations are generated, not invented elementary mathematical operations. No cross-task learned policy or unrestricted new theorem generation is claimed. Endpoint extraction was available but not selected in accepted initial leaves; that does not establish its usefulness. Matrix reduction uses principal minors, not tensor inference.

## Results (actually executed)

`benchmark_proof.py generate/run`: 60 tasks (54 synthetic; six physics controls). Expected labels removed before solving. Same work cap 120 and 10 s per task. Three application models: a toy radial stiffness, Hermitian quantum density matrices, normalized two-component electromagnetic energy. The Schwarzschild reference differentiates the effective potential at fixed angular momentum then substitutes circular-orbit angular momentum: V''=2(r-6)/(r^3(r-3)) in M=1 units; proof tests its numerator where denominator is positive. Other reference controls cover Bloch density and EM coupling. The six references are repeated in the second panel. These are development benchmarks, not independent blind validation; generator constructed by the author before executing each panel.

| Initial 60 | proved | refuted | unknown | incorrect | work |
|---|---:|---:|---:|---:|---:|
| Bernstein alone | 21 | 12 | 27 | 0 | 1324 |
| Factor baseline | 11 | 12 | 37 | 0 | 302 |
| Composed search | 48 | 12 | 0 | 0 | 1251 |

19 tasks were proved by composed search while both initial baselines were UNKNOWN. Eight tampered certificates/witnesses rejected. The first timing comparison does not clear factor caches between modes and is not a speed benchmark.

`transfer_proof.py generate/run`: separately frozen stronger baseline, fresh seed. 90 cases (72 generated across domains, six repeated reference controls, six irrational repeated roots, six tiny negative pockets). Cache cleared before every mode. No tuning of original frozen search. Results: Bernstein 42/90, factor 28/90, manually ordered fixed combination 84/90, composed 84/90. Fixed used 2049 work units, composed 2547 (24.3% more). Both missed six narrow negative pockets. All six nonnegative irrational-root cases proved by both combined methods. No incorrect accepted results. A strong manually ordered combination is as effective and less costly on this panel.

## Strong exact mathematical reference: Sturm

`sturm_control.py` implements a known, not newly discovered, exact univariate method. After square and endpoint factor extraction, the residual is either identically zero or positive at endpoints and has no real roots in (0,1). A separate verifier reconstructs the factorization and uses its own rational Euclidean polynomial remainder sequence to check the Sturm sign variation. If the positivity certificate is not obtained, exact rational root isolation and gap samples look for a negative witness. Finite isolation precision and budgets can produce UNKNOWN; no completeness guarantee for this implementation under a finite budget. This reference is available as a separate dispatcher mode, not yet automatically selected by a learned controller.

`benchmark_sturm.py generate/run`: replay of second 90 and new 36 hard critical-point tasks (18 positive, 18 negative; widths and roots vary). Replay: Sturm 90/90, fixed and composed 84/90. New 36: Sturm 36/36, fixed and composed 0/36 (all UNKNOWN). All accepted certificates and witnesses pass exact independent audit, zero incorrect accepted results; five additional forged Sturm certificates rejected including one with correct polynomial identity but an interior sign change. Work units across different algorithms are not directly equivalent; elapsed times short and descriptive only. This is a narrow, structured test family, not evidence of universal performance. The proper next step is automatic choice between exact decision algorithms and proof composition, followed by multivariate and tensor-valued problems where univariate Sturm does not directly apply.

## Reproduce panels and check provenance

The package retains the three frozen source/task hash manifests and generated panels. The executed JSON results include per-task inputs, certificates, timings and failures. `sha256sum -c release_hashes_0_12.txt`, `sha256sum -c transfer_hashes_0_12.txt`, `sha256sum -c sturm_hashes_0_12.txt` verified. Replay the existing panels with `python benchmark_proof.py run`, `python transfer_proof.py run`, `python benchmark_sturm.py run`. Fresh generation uses the recorded seeds. The 0.11 archived result was independently re-audited: 60 certificates, 648 exact null checks, six reentry checks, eight forgeries rejected. No new physical theory or scientific novelty claim.
