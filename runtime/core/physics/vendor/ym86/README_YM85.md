# DRNAS YM85 — thermal photons, vacuum fluctuations, Casimir mode sums

## Reproduce
Python 3, NumPy, mpmath, SymPy (SciPy import is not used and may be removed). `bash replay85.sh` checks archived YM84 inputs, runs the new experiment and re-verifies six inherited exact rational certificates, then compares output SHA-256. Platform-dependent last-bit results are possible. No physical measurements or new Yang–Mills gauge configurations. The native DRNAS CORE SAT solver is not integrated. This is a standalone mathematical extension to YM84. The catalog contains inherited references as well as tested rules, not 133 newly proven theorems.

## 1. Constant-energy shift
For 9 dimensionless inverse temperatures x and 4 shifts s, explicitly sum 5000 oscillator levels E_n/(hbar omega)=n+s. Compare probabilities and excitation energy to the unshifted sum. Energy differences and canonical probabilities do not change with a common shift. For s=1/2 this gives the conventional zero-point term. Shift-dependent partition normalization cancels in probabilities; if the shift depends on geometry it can affect force. The blackbody thermal energy above the ground state is hbar omega/(exp(x)-1); zero-point energy is not blackbody emission. The unregulated free-space zero-point density of the ideal EM model diverges. The two regulated densities differ in prefactor and grow as s^-4, not a unique measured vacuum energy density.

## 2. Casimir calculation
Ideal infinite parallel perfectly conducting plates separated by a, at T=0. Modes have perpendicular k_z=n*pi/a, two polarizations for n>=1 and one for n=0. After integrating parallel momentum, define t=pi*s/a (s is physical regulator length), R_p(x)=exp(-x^p), dimensionless F(n)=int_n^infty q^2 R_p(t*q)dq. The regulated energy per area minus its bulk reference, in units hbar*c/a^3, is

f_p(t) = (pi^2/2) [sum_{n>=1} F(n) + F(0)/2 - integral_0^infty q^3 R_p(t*q)dq].

The continuum term follows by interchanging integration order. The pressure at fixed physical cutoff s, in units hbar*c/a^4, is 3 f_p+t f'_p. Since t dF/dt = -3F-n^3 R_p(t*n) and the bulk term scales as t^-4, this yields

p_p(t)=-(pi^2/2) [sum_{n>=1} n^3 R_p(t*n) - Gamma(4/p)/(p*t^4)].

Each raw sum and its bulk reference grow without bound; their finite difference is the observable of interest. Both p=1 (exponential) and p=2 (Gaussian) computed with 65 decimal digits before conversion to float. Truncate when (t*n)^p>=100 and repeat the finest t at 130; agreement at output float precision is a numerical test, not a formal error bound. Check derivative by finite difference at fixed physical s on both regulator families. For p=1, exact geometric sum via q*d/dq (3 times) gives q(1+4q+q^2)/(1-q)^4, q=exp(-t). SymPy series of sum minus 6/t^4 gives 1/120-t^2/504+t^4/5760+O(t^6), hence limit pressure -pi^2/240. Energy limit -pi^2/720 is the standard ideal-plate result. Gaussian extrapolation checks convergence but is not a rigorous proof for all regulators.

## 3. Restricted autonomous model selection
For energy and pressure on each of two regulators, generate 42 polynomial models with intercept plus 0-3 distinct powers from 1..6. Fit on seven t values; choose by leave-one-out error on these seven points; evaluate the chosen models on five finer values not used in fitting or ranking. 168 candidates total, 14 training and 10 holdout cutoff observations, each carrying energy and pressure. The generator is not told which exponents or intercepts to choose; the regularization, geometry, polynomial grammar, variable t, units and reference models are supplied. All four winners use powers 0,2,4,6. The holdout scores measure deterministic model extrapolation, not empirical evidence or an independent experimental test. The exact reference coefficient is compared after fitting. No inference from this calculation to non-Abelian Yang-Mills continuum, gap, or confinement.

## 4. Transfer from blackbody calculation
The ideal-plate Lifshitz pressure at zero temperature for perfect reflectors has the integral representation P=-(hbar*c/pi^2)*integral_0^infty k^3/(exp(2*a*k)-1) dk. Substitution x=2*a*k gives P*a^4/(hbar*c)=-I/(16*pi^2), with I=int x^3/expm1(x) dx=pi^4/15, the same integral as YM84. Evaluate independently at high precision and compare with archived YM84 quadrature. Since u(T)=pi^2*(kB*T)^4/(15*hbar^3*c^3), the identity P=-u(T_star) holds with T_star=hbar*c/(2*a*kB). T_star is a formal energy-to-temperature scale; the plates are at zero temperature and the vacuum has not been shown to be a thermal bath. Blackbody pressure is +u/3, not -u. This is known idealized physics and an exercise in mathematical transfer, not a new discovery. Neither pressure nor this identity proves an absolute vacuum energy density or a source of extractable unlimited energy. Real plates require material, temperature, roughness and geometry corrections.

## 5. Inherited exact YM84 certificates
`cert84.py` and `certificates84.json` are unchanged, copied from YM84. Re-run exact verifier only, not new YM84 optimization. Statistical/model premises remain conditional; the YM83 equilibrium limitation is unchanged. No new Yang-Mills gap result.

## References
- M. Tuckerman, The Quantum Harmonic Oscillator, https://chem.libretexts.org/Bookshelves/Physical_and_Theoretical_Chemistry_Textbook_Maps/Advanced_Statistical_Mechanics_%28Tuckerman%29/10%3A_Fundamentals_of_quantum_statistical_mechanics/10.04%3A_A_simple_example_-_the_quantum_harmonic_oscillator
- K. A. Milton, The Casimir Effect, https://www.nhn.ou.edu/~milton/papers/casrev.pdf
- Casimir pressure and material-response limitations, https://www.mdpi.com/2218-1997/7/4/108
- YM84 archive `bb_results.json`, `catalog84.json`, `cert84.py`, `certificates84.json`.
