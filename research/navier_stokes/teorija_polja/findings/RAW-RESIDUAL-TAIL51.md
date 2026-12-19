# RESIDUAL-TAIL51 — coupled exterior-mode lift and matched-support control
14 December 2026. Research only; H12 full certificate and global R³ regularity remain OPEN.

## Exact decomposition
A=-Δ, N the projected quadratic NS nonlinearity, f(V)=V_t+νAV-N(V). Let P_J be a fixed orthogonal Fourier projector commuting with A, V=P_J V, q=P_J q, and Q_J=I-P_J. If q_t+νAq=P_J(DN(V)[q]-f(V)), then for U=V+q,
P_J f(U)=-P_J N(q), Q_J f(U)=-Q_J N(U).
Consequently ||grad f(U)||²=||grad P_J N(q)||²+||grad Q_J N(U)||². For an approximate correction its full projected integration defect must be added to the first term. This is an identity, not a closed bound. Its exterior term is independent of the derivative of the finite-support reference.

## Executed independent tests
Frozen H12 initial data seed 417150, ν=1/200, hash 1519b11ea71239940b371530d73e72601a846a18bf633481e99b7b9d30598198. Base V is the same two-lift path on |k|∞≤9 from LIFT49, RK4 dt=.04 and cubic Hermite between nodes. Heat and coupled lifts solve on identical support |k|∞≤J, with P_J f(V), including all inner modes. Both corrections start at zero and use only V and its derivative, not validation u. The directly evolved NS Galerkin solution on the same support is a comparison, not an input. All quadratic output modes evaluated on padded grids N>4J, endpoint derivatives are corresponding ODE RHS. No continuous-time enclosure or full-reference refinement. T=2.

|J|support modes|correction dt|base H1 residual|heat|coupled|nonlinear same support|
|---|---:|---:|---:|---:|---:|---:|
|12|15624|.04|.17649113196648356|.21398510276470706|.13934619135197165|.1385299259014103|
|12|15624|.02|.17649113196648356|.21398510463354514|.13934618699990464|.13852991736606476|
|15|29790|.04|.17649113196648347|.21245150733356855|.10806150632625365|.10620723360994364|

At J15, endpoint coupled residual decreases 38.7723% versus the preceding base and 49.1359% versus matched heat correction; 1.7459% above direct nonlinear same-support residual. At J12, dt=.04 versus .02, maximum absolute difference in coupled H1 residual on eleven common sampling points is 1.39980e-8, endpoint difference 4.35207e-9. Base time discretization is unchanged, so this is not full temporal convergence. At J15, 97.9836% of squared endpoint residual lies outside support. Maximum L² algebraic identity defect across the coupled samples 7.34219e-17. This is not a PDE error estimate. No equal CPU-cost speedup claim; same-support nonlinear reference gives lower endpoint residual.

## Reproduction and follow-up
Local ZIP DRNAS_RESIDUAL_TAIL51.zip SHA256 7015306f3389a77f73fb42f0095dc7f2bf9c0fe294837353334db0a339610ac4, contains source, dependencies, README, all three JSONs and manifest; ZIP not uploaded to repo. Source tail51.py SHA256 b4c66ea73c86f9b88019d1cf66f28e2a466cb41f5f74ef35c6b641277f693ac4. JSON hashes in order of table: bc9ee548ead4eb18fad05684170d1c60c270ddc09efc18230730559c4b718262, 71d3263350f4b7e87450b2f7b0c4b130e490343550d52b9a703e4eaa110ec102, d9787aaab2fb93086f0bddfd4a1ae48ae79d65256139345ec0e88596b664c354. Commands with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1: python tail51.py 12 1 2; python tail51.py 12 2 2; python tail51.py 15 1 2.

Next compare fixed mode budget with conjugate pairs ranked by integrated |k|²|N(U)_k|² on a predeclared window. Recompute the entire signed correction and full outputs; ranking is only a frozen-path heuristic. No new native CORE dispatch or independently certified H12 prefix, no modification to main or proof ledger.
