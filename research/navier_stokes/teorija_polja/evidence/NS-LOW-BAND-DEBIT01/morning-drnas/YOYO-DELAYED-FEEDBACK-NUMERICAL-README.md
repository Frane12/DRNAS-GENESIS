Archive SHA256: c2f89a7982c29212172c4d9a12b7ad7936fb0f41ed4edbc8b19837eb0946feca

# DRNAS DELAYED CUMULATIVE FEEDBACK — fixed-energy periodic packet test

This is a numerical diagnostic for original stretching vector B=Sω,
not the earlier 2.5D ratio waveform and not a continuum theorem. Cube
[0,2π)^3, unforced incompressible NS. Set
v=(sin z+cos y/2, cos z+sin x, cos x+sin(x+y)/2),
a=curl(-Δ)^(-1)v, e_m=[(1+cos x)(1+cos y)(1+cos z)/8]^m,
u_m=normalized curl(e_m a), m=1,2. Smooth trigonometric localized packets
with genuinely nonzero kz modes; no box-tiling rescaling, no compact support
claim. E0=.5 in volume-mean units and the same ν=.00265 for every lane.
Initial Veff as fraction of the cube is (mean|u|²)^2/mean|u|^4.
For each packet physical Fourier coefficients agree across all meshes to
floating roundoff. No new fields/phase chosen after looking at outcomes.

Solver RK4 with velocity Fourier Leray projected rotational RHS, strict
componentwise box |k_i|≤floor((N−1)/3), no aliased retained quadratic products.
P=mean ω·Sω, D=ν mean|∇ω|², H=P−D, Z=mean|ω|²/2. W=mean|B|³.
Record M based on max over all RK4 saved steps (not just CSV sampling);
H_record=H_+ on sampled advancing records with 2e−13 relative equality
tolerance, zero otherwise. The reported Bstock=W^(1/3)M^(-3/2), corresponding
to endpoint q=1/2 up to a common fixed multiplicative constant.

Exact smooth PDE vector relation:
(D_t−νΔ)B=−Hpω−2ν C,  C_a=Σ_ij(∂jω_i) ∂i∂j u_a.
With cB=W^(-2/3)M^(-3/2), the columns sum:
  pressure=−cB mean[|B| B·Hpω]
  mixed_C=−2νcB mean[|B| B·C]
  vector_heat=−νcB mean[|B| |∇B|²]
  longitudinal_heat=−νcB mean[Σ_j(B·∂jB)^2/|B|]
  record_normalizer=−(3/2) Bstock H_record/M.
The heat quotient uses its continuous extension zero at B=0.
Hp computed from −Δp=tr((∇u)^2) using the actual same saved field.
Independently differentiate B from the same field with full frozen,
respectively projected Eulerian RHS. Projections are not silently
equated: signed_projection_defect=projected−full Eulerian time derivative;
quadrature_defect=material−full Eulerian derivative on the padded grid.
Every pressure product is dealiased; N_pad=4K+2. The non-polynomial |B|
weights still mean numerical quadrature, not exact algebra closure.
Pressure sign and its time integral are both retained, not double counted.
Full-stock and projected doses are trapezoidal at the CSV cadence.
Dissipation tail_D and enstrophy tail_Z are radial markers |k|>.8K, with
proper real-FFT multiplicity; thresholds 5% and 10% are descriptive early
windows, not rigorous admissibility/error certificates.

Base grid N20 and N28, 2 s physical horizon, dt=.004; same N20 fields with
dt=.002; all diagnostics cadence .04. Targeted further N40 with same dt,
ν, field and no reselection: m1 T3.2 and m2 early control T1.2, cadence .08.
No N40 timestep repeat. Interpret only measured overlap. Some late outputs
are severely underresolved; they are preserved to show status only.
A positive H through last sample indicates right-censor, not decay/stability.
No extrapolation to ℝ³ or arbitrary concentrated fields.

Replay example (Python 3.12, NumPy 2.3.5, SciPy 1.17.0):
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 0 python lifecycle.py --n 20 --m 1 --dt .004 --nu .00265 --T 2 --cadence .04 --out n20-m1-dt.004.csv
Other schedules above. Run python replay.py > summary.json in folder with CSVs.
