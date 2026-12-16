# Spectral Energy Transfer at Enstrophy Doublings in Three-Dimensional Navier–Stokes Flow

**Frane Drnas · Independent research preprint · v1.0 · 16 December 2026**

[Read the paper (PDF)](DRNAS_Spectral_Transfer.pdf) · [LaTeX source](DRNAS_Spectral_Transfer.tex) · [Quick checks](verify.py) · [Data](data/)

For a fixed viscosity and initial energy, can one rule out a large transfer at a late doubling of the squared velocity gradient by looking only at frequencies within a factor two of a selected cutoff? Theorem 1 constructs smooth whole-space data for which such transfer is arbitrarily large at a prescribed sufficiently late record. The initial data may depend on the index. The construction also gives arbitrarily long finite runs of increasing full gains. Neither result decides whether a single solution can have infinitely many doublings accumulating in finite time.

**Status.** Unrefereed. This is a research note on a necessary condition and limitations of a proposed proof strategy. It makes no claim to a solution of a Millennium Prize Problem. The manuscript discloses AI assistance. The source and computations are provided for review. No affiliation, review or endorsement by any prize institution is implied.

## How to check the argument

- Sections 2–3 derive the lower bound, a signed time-weighted identity and the far-frequency estimates. All constants involving the strain bound use physical integrals on the whole space.
- Section 4 locates the maximizing ramp in the tuned Euler family. [late.py](late.py) checks the finite rational inequalities for Bessel values and computes the inviscid examples. The grid in that program is a mode index, even for large powers of two.
- Section 5 uses stability at fixed positive viscosity, then the cutoff and viscosity limits, followed by rescaling to prescribed energy and viscosity. Uniformity as viscosity vanishes is not assumed. This argument is analytic.
- Section 6 separates the viscous periodic calculations, the Gaussian quadrature of the whole-space comparison field and the fully three-dimensional periodic control. The quadrature does not evolve an exact solution in free space.
- Section 7 provides a second cutoff under a bound on the endpoint spectral tail. The cutoff here need not maximize the unrestricted objective. Section 8 identifies the missing estimate along a single trajectory.

## Reproduction

The Python environment used CPython 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. Use a fresh copy. Some scripts rewrite their corresponding tables. Keep assertions enabled. Last digits may vary across machines.

```bash
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python verify.py
```

The quick check uses the supplied tables, rational bounds and an independent discrete Fourier transform of the phase. It does not rerun every simulation. To regenerate the five files in `data/` and check them, run

```bash
python late.py
python late_viscous.py
python shear.py
python space.py
python verify.py
```

| File | Meaning |
| --- | --- |
| [late.csv](data/late.csv) | 31 prescribed indices and two resolutions of the inviscid formula. The columns ending in `over_m` use the scaled cutoff or gain. |
| [late_viscous.csv](data/late_viscous.csv) | 56 index and scaled viscosity pairs at two resolutions. Empty observables denote no completed target crossing before phase 6. Here K means K/m, all integrated gains and fluxes include this scaled factor, and d equals viscosity times m squared divided by the shear amplitude. |
| [euler.csv](data/euler.csv) | Unit inviscid shear at 21 indices and five ramp widths, including the sharp limit. |
| [viscous.csv](data/viscous.csv) | Unit shear through phase 24, including the zero-viscosity control. Only completed intervals are listed. Viscosity 0.05 produced none at any of the three resolutions. |
| [space.csv](data/space.csv) | 16 configurations of the Gaussian curl field at two times. Norms are normalized as in Table 2. |

In both viscous tables A is the signed time-weighted transfer times the chosen frequency, before division by the viscosity squared. In the tuned family the integrals use K/m. The column `band` in the tuned table uses a factor two. Its narrow control uses a factor 1.3. In the unit-shear table `A_band` uses [0.8 K, 1.3 K] and `A_wide` uses [K/2, 2K].

### Periodic three-dimensional control

[records.csv](periodic/records.csv) contains the ordinary budgets, [weighted.csv](periodic/weighted.csv) compares moving and frozen cuts, and [channels.csv](periodic/channels.csv) separates direct exchange from advection. The following commands regenerate the supporting data. They may take several minutes and require several GB of temporary space. Large 3D fields and per-step NPZ files are regenerated locally. The `hold_dt` case halves the time step at 36 cubed. Do not mix the spatial means in these files with physical integrals in Sections 2–3.

```bash
cd periodic
for case_name in hold36 hold_dt hold48 hold72 hold96
do
  python solver.py "$case_name"
done
python analysis_flux.py
python weighted.py
for case_name in hold36 hold_dt hold48 hold72
do
  python fields.py "$case_name"
  python split.py "$case_name"
  python donor.py "$case_name"
done
python check.py
cd ..
python verify.py
```

The channel analysis uses an output ramp from 4 to 5. Low modes have radius below 2. The split and donor CSV files are included so that `python periodic/check.py` can verify this portion without reconstructing the fields. The original decomposition used archived states up to time 4 and a local continuation. Reconstruction from the initial datum on the 36 cubed grid gave identical split and donor values. See the [earlier solver](https://github.com/Frane12/DRNAS-GENESIS/blob/8b12f38d4518aa1d99c8b3090c87385697d38d64/research/navier_stokes/teorija_polja/evidence/HARMONIC-COST07/flow.py) and [original run](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49495633293). No external download of flow data is required.

## Typesetting and integrity

Run `tectonic DRNAS_Spectral_Transfer.tex` or `latexmk -pdf DRNAS_Spectral_Transfer.tex` with a full TeX installation. References and the plot are embedded in the source. The unmodified LIPIcs class is provided under the [LaTeX Project Public License](LICENSE-lipics.md). The class license applies to the class. No conference publication is asserted.

Before regenerating the outputs, run `sha256sum -c SHA256SUMS` from this directory. The manifest covers every distributed file except itself. The PDF metadata and last numeric digits may change when rebuilt.
