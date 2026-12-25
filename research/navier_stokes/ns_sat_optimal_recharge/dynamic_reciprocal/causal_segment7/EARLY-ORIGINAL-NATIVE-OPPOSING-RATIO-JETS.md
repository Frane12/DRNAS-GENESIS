# Exact instantaneous material opposing-response ratio derivatives on prior native jets
Independent reconstruction from original axial N192 spatial full order3 Fourier-Poisson archive [049789f3323aa238858dac5b558dec1b5b590705](https://github.com/Frane12/DRNAS-GENESIS/commit/049789f3323aa238858dac5b558dec1b5b590705) at t=.5615 and .600. .5615 is shared initial anchor of later dense replay; .600 belongs to original spatial path, not the new dense own continuations (.592/.58925). No simulation or finite differences. Actual endpoint u,a_p,a_ν,j_p,j_ν used; pressure raw derivative agrees earlier full timejet to 1.42e−14 and zero. h=m(r)u actual m=r²/(r+1), not |u|u. 

| t | b′ | b″ self | b″ pressure | b″ viscosity | b″ angle | b″ total |
|--|--:|--:|--:|--:|--:|--:|
| 0.56150 | 1.1450137403 | 2.8938115923 | -3.6835029853 | -0.0047969276414 | -3.6535100596e-29 | -0.79448832063 |
| 0.60000 | 1.1139049829 | 2.9120736146 | -3.7355072550 | -0.0055047019624 | 4.0490558442e-29 | -0.82893834238 |

| t | L_p | L_ν | L_p′ | L_ν′ | L/b² | derivative |
|--|--:|--:|--:|--:|--:|--:|
| 0.56150 | 0.44852734055 | 0.0032905109922 | 3.6835029853 | 0.0047969276414 | 0.28294646338 | 1.7969998664 |
| 0.60000 | 0.59123830983 | 0.0034882280816 | 3.7355072550 | 0.0055047019624 | 0.34807185204 | 1.5962488503 |

| t | P_c | V_c | P_c′ | V_c′ | R=3bS | R′ | −(P+V)/R | derivative |
|--|--:|--:|--:|--:|--:|--:|--:|--:|
| 0.56150 | 3.8210658480 | -0.085904223472 | -128.38323756 | -0.41471217265 | 74.012063400 | 361.80081759 | -0.050466930023 | 1.9869318530 |
| 0.60000 | -1.8954586004 | -0.10350924024 | -169.63478208 | -0.50333555438 | 88.988007065 | 416.95471753 | 0.022463339798 | 1.8066695439 |

| t / ratio | pressure derivative contribution | viscosity derivative contribution | geometric/radial denominator contribution |
|--|--:|--:|--:|
| 0.56150 longitudinal | 2.3067573337 | 0.0030040285186 | -0.51276149589 |
| 0.56150 critical | 1.7346258388 | 0.0056033051046 | 0.24670270905 |
| 0.60000 longitudinal | 2.1862567847 | 0.0032217022192 | -0.59322963668 |
| 0.60000 critical | 1.9062656607 | 0.0056562178544 | -0.10525233466 |

Longitudinal P and visc both oppose compression, independently of critical storage pressure: critical P feeds at .5615, becomes opposing at .600; visc opposes on both. The increasing radial denominator helps signed ratio increase while ratio negative, then reduces its increase when positive. b″ negative at both samples while b′ remains positive; no mandatory later sign or uniform bound. Actual critical S′ positive at both (77.747225025, 86.989039224). Ratios are distinct and neither reaches 1. Existing dense continuation runs unaffected. No ¾D₃ debit.
