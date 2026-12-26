# Particular masked scalar shell numerical result (one field, not master R_rem)
[Run 51851985502](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51851985502) success and pinned native t=.5615 N192 K41. Frozen protocol ebb61fe5192250dc377c23fcc0ac952b5a100e06. Q=1.2629197671,d=.1458904058,L_ad=L_next=.2989321401,Rc=.5598197949,K_ad=9.6936707700,Λ'=1.4142135624, I_hi particular threshold 2.2475940622. This is one analytic-family member, not the original complete master masks. Chosen high threshold is disclosed extra restriction; original-form cutoff k0(r0/r_j)^(1/6) can be lower for some admissible k0, but its actual numerical k0 was not fixed and no equality asserted. 

| x/z grids | strong direct | weak direct | unmasked direct | weak+strong−unmasked | strong fraction |
|--|--:|--:|--:|--:|--:|
| 96/48 | -0.02575593485 | -0.00001052464385 | -0.02576645949 | 5.898e-17 | 0.9781566080 |
| 128/64 | 0.0006295888702 | -0.00002277186000 | 0.0006068170102 | 2.027e-16 | 0.9776337115 |

**Direct strong and unmasked signs are not spatially converged.** The independent unmasked compact Fourier multiplier reference on grids180/250 gives −.001986728087→−.001986733338 (difference5.25e−9); direct unmasked differs greatly. Since mask partition holds exactly, a less cancellation-sensitive hybrid estimate of strong = stable Fourier unmasked minus direct weak is −.001976203443→−.001963961478 (difference1.22e−5). This is only a numerical hybrid; weak discontinuous mask has no rigorous quadrature error and its sign/magnitude could still change. Do not regard this as certified sign or continuum bound. It illustrates the importance of exact partition before numerical quadrature.

| receiver grid | full F | C | V | full P | high-input P (particular coefficient −2/3) | direct F′fixed |
|--|--:|--:|--:|--:|--:|--:|
| 180 | 1.6757578746 | 2.1775883218 | -0.024471408345 | -1.1030907457 | 0.14558486746 | 1.0500261678 |
| 250 | 1.6757578685 | 2.1775882697 | -0.024471406316 | -1.1030914072 | 0.14558480217 | 1.0500254562 |

Full F′fixed=P+C+V residual ≤6.67e−16; pressure high input and full unmasked compact are different source components, including explicit prefactor. No moving sharp receiver derivative included. No master pressure/geometry/viscosity closure or new debit. Original radial qJ vs C(M_j) complementary test separate 51852245027.
