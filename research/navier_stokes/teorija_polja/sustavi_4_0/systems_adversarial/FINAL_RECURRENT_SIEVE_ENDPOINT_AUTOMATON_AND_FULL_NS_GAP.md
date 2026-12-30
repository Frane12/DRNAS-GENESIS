# DRNAS — završno sito rekurentnih potpisa na postojećoj projekciji
30.12.2026. **GLOBAL REGULARITY — OPEN.** Complete finite endpoint/transition audit of [REGEN-v2](THREE_BRAKING_THRESHOLDS_AND_RECURRENT_CLASS_PRUNE.md). 227/255 original formal supports excluded; the remaining 28 can be organized into four shared obligations. Their formal automaton is not a physical realizability certificate. FIZIKA FIRST. No new energy reserve, 3/4 D3 untouched.

## 1. Exhaustive transition check on genuine successive records
Let m=g+2b+4d, g existence of H'>0 while Y>0, b existence of H'<0 while Y>0, d existence of Y<0 on a complete doubling. Full finite-time actual first-hit intervals I_j=[t_j,t_(j+1)], Z endpoints consecutive factor two. j≥1 so both endpoints first hit their levels from below, and Y≥0 there. Denote endpoint e=0 if Y=0, e=+ if Y>0. We keep exact zeros; no thresholding.
After previous proof excluded letters 0,4,6, necessary allowed endpoint pairs are:
| letter | endpoint pairs (start,end) | proof |
|---|---|---|
| 1 | (0,+),(+,+) | H nondecreasing on positive Y; once positive cannot return to zero |
| 2 | (+,0),(+,+) | H nonincreasing on positive Y, no positive component can start from zero |
| 3 | (0,0),(0,+),(+,0),(+,+) | both signs of H' allowed, d=0 |
| 5 | (0,+) | negative Y occurs, so b=0 requires zero start; final positive component cannot end at zero |
| 7 | (0,0),(0,+),(+,0),(+,+) | both signs, arbitrary drops |
These lists are NECESSARY possible pairs, not assertions that each row is physically realizable. For 1 and 5, to reach a new higher level after the last nonpositive time there must be Y>0 somewhere, and monotonicity on its positive component prevents return to zero. A completed record has positive Y somewhere, so 2 must start positive by the corresponding nonincrease argument. Thus adjacent letters must share the same actual endpoint bit. Especially m=5 must follow a b=1 letter and cannot follow itself; it must end positive, so any next symbol 5 is impossible.

We enumerated all 255 nonempty supports. Exactly 28 survive the existing exclusions and admit a cyclic word in this endpoint automaton. Constructively: if support lacks 5, use every symbol once as (+,+) in a cycle. If it contains 5, choose one b=1 symbol b_* in the support (2,3,7), use b_*:(+,0), then 5:(0,+), then all other symbols as (+,+). All allowed recurrent supports admit this formal cyclic arrangement. Thus merely adding adjacency and endpoint-bit consistency to these proven sign constraints does NOT exclude more; a formal automaton cycle is NOT a trajectory and provides no SAT on 3DNS.

## 2. Four disjoint umbrella groups, not 28 separate proof jobs
A support S surviving the above lies in exactly one of:
| group | defining condition | formal supports |
|---|---|---:|
| A | 1∈S | 15 |
| B | 1∉S, 3∈S | 8 |
| C | 1,3∉S, 7∈S | 4 |
| D | 1,3,7∉S; S={2,5} | 1 |
Total 28. Minimal inclusion obligations are {1}, {3}, {7}, {2,5}. This is a finite exhaustive priority partition of the remaining supports. Proof on a parent group must hold for ALL its extra letters and every real initial member; one may not replace an arbitrary S by its minimal subpattern, delete recovery terms or claim parent regularity from one member. Every group retains the SAME MAT-FRONT common candidate condition, no fourth new budget.

## 3. Exact zero at a first hit is not itself an impossible energy price
Analytic time regularity of the actual strong solution (proved locally in REGEN-v2) gives finite order of a nonconstant Z near any interior t_j. If Y(t_j)=0 and first hit is from below, write locally from the left x(t)=x_j−c(t_j−t)^m+O((t_j−t)^(m+1)), c>0, integer m≥2. The constant x_j and global running record level refer to the same log Z clock. On a sufficiently short interval immediately before the first hit, x'>0 and it is an actual advancing first-passage front (earlier maximum on a compact interval ending before the local ascent is strictly below x_j). Then
    H = x'/(2Z) ~ (m c^(1/m)/(2 Z(t_j)))(x_j−ρ)^((m−1)/m),
where ρ is global running log-Z. 1/H has a locally integrable level singularity since (m−1)/m<1, matching exact dρ/H=2Zdt. If the hit turns into a local maximum with negative Y immediately after, m is even; if it crosses smoothly upward with stationary hit, m is odd. The exact zero in an m=5 predecessor is not infinite energy or a division-by-zero contradiction. Infinitely many such resets may still require a nontrivial cumulative price; a uniform quantitative lower bound from full NS is missing. Do NOT exclude any of the 28 on the basis of zero denominators.

## 4. Honest adversarial audit: the remaining obstruction is NOT a sign or energy identity
The hardest-looking simple support {1} (eventually only normalized acceleration with no drops) cannot be ruled out by the existing scalar constraints alone. To see the limitation, use an explicitly NON-NS scalar control, only as a regression for the logic. Take τ=T−t, Z=c τ^(−3/4), c>0, and let E=E_*+8ν c τ^(1/4) for E_*>0. Then E'=-2νZ exactly; Z→∞ but total ordinary energy cost finite. On the whole interval,
    Y=(3c/4)τ^(−7/4)>0, α=3/(8τ), H=3/(8c)τ^(−1/4)>0,
    H'>0, β=ZY'/Y²=7/3, q=2β−1=11/3>3,
    Y/Z³=(3/(4c²)) τ^(1/2), bounded.
It obeys the preceding scalar normalized identities if G is defined from q, the usual cubic H¹ comparison upper at sufficiently late times, the kinetic energy price, and all three rapid-growth signs. ρ=(3/4)log(τ_a/τ), H=H(a)exp(ρ/3). Choose h0=H(a). With no revisits and almost all H>h0, formal W_net=(11/6)ρ; its excess above 3ρ/2 equals ρ/3, and ∫_0^∞exp(−ρ/3)dρ=3 finite. This is precisely why the logarithmic upper barrier cannot follow from scalar clocks and ordinary energy alone.

We additionally attach it to a LEGAL spatial initial field to show where it fails the actual equations, without treating it as an NS solution. Let f=curl(0,0,x_1 e^(−|x|²)) on R³, a nonzero componentwise even, divergence-free Schwartz field. E_f=||f||²/2, Z_f=||∇f||²/2. Define arbitrary rescaled history ũ(t,x)=A(t) f(B(t)x), where
    B²=Z E_f/(E Z_f),    A²=E B³/E_f.
Then ũ has exactly the displayed E(t),Z(t), positive smooth A,B before T, and starts from legal finite-energy smooth solenoidal data. Energy balance holds by construction; **full unforced NS necessarily fails**: ũ and its Laplacian are even under x→−x, (ũ·∇)ũ is odd, Leray projection preserves parity, so 〈−Δũ, N(ũ)〉=0. The full PDE would require Z'=−ν||Δũ||²<0 on this field, not Y>0. No choice of pressure repairs this because the full Leray nonlinearity has that exact parity. The actual NS continuation from ũ(a) has negative initial enstrophy derivative. Thus this control is not a singularity witness. It demonstrates an impossibility of taking sign/ordinary-energy consistency as a substitute for the full dynamical compatibility, exactly the requested methodological guardrail.

## 5. Final status and joint remaining proof obligation
DOKAZANO at this projection: 227 formal supports excluded; exhaustive endpoint audit and 4 umbrella groups; no physically valid singular evolution constructed. OPEN: whether any of the 28 support classes has even one true finite-time singular member. To exclude every one, sufficient to derive from the full u (pressure, strain, material reorienting direction, diffusion, exact commutator and all returns) the already specified
    W_net ≤ (3/2)ρ + log[(2+ρ)log(2+ρ)] + C_data
on a set of first-passage levels with divergent ∫dρ/[(2+ρ)log(2+ρ)]. Do not use the scalar counter to claim failure of that bound for actual NS. A new stronger physical relation, not another rearrangement of the same scalar sign tables, is needed. A valid proof on all four umbrella groups or the single shared bound would close R_inf; all finite-record classes already satisfy continuation. No global proof obtained.

### Actual executed formal enumeration
```json
{
  "status": "FORMAL_TRANSITION_CONSISTENCY_ONLY",
  "count": 28,
  "groups": {
    "contains1": 15,
    "contains3": 8,
    "contains2and5": 1,
    "contains7": 4
  },
  "rows": [
    {
      "support": [
        1
      ],
      "group": "contains1",
      "cycle": [
        {
          "letter": 1,
          "start": 1,
          "end": 1
        }
      ]
    },
    {
      "support": [
        1,
        2
      ],
      "group": "contains1",
      "cycle": [
        {
          "letter": 1,
          "start": 1,
          "end": 1
        },
        {
          "letter": 2,
          "start": 1,
          "end": 1
        }
      ]
    },
    {
      "support": [
        3
      ],
      "group": "contains3",
      "cycle": [
        {
          "letter": 3,
          "start": 1,
          "end": 1
        }
      ]
    },
    {
      "support": [
        1,
        3
      ],
      "group": "contains1",
      "cycle": [
        {
          "letter": 1,
          "start": 1,
          "end": 1
        },
        {
          "letter": 3,
          "start": 1,
          "end": 1
        }
      ]
    },
    {
      "support": [
        2,
        3
      ],
      "group": "contains3",
      "cycle": [
        {
          "letter": 2,
          "start": 1,
          "end": 1
        },
        {
          "letter": 3,
          "start": 1,
          "end": 1
        }
      ]
    },
    {
      "support": [
        1,
        2,
        3
      ],
      "group": "contains1",
      "cycle": [
        {
          "letter": 1,
          "start": 1,
          "end": 1
        },
        {
          "letter": 2,
          "start": 1,
          "end": 1
        },
        {
          "letter": 3,
          "start": 1,
          "end": 1
        }
      ]
    },
    {
      "support": [
        2,
        5
      ],
      "group": "contains2and5",
      "cycle": [
        {
          "letter": 2,
          "start": 1,
          "end": 0
        },
        {
          "letter": 5,
          "start": 0,
          "end": 1
        }
      ]
    },
    {
      "support": [
        1,
        2,
        5
      ],
      "group": "contains1",
      "cycle": [
        {
          "letter": 2,
          "start": 1,
          "end": 0
        },
        {
          "letter": 5,
          "start": 0,
          "end": 1
        },
        {
          "letter": 1,
          "start": 1,
          "end": 1
        }
      ]
    },
    {
      "support": [
        3,
        5
      ],
      "group": "contains3",
      "cycle": [
        {
          "letter": 3,
          "start": 1,
          "end": 0
        },
        {
          "letter": 5,
          "start": 0,
          "end": 1
        }
      ]
    },
    {
      "support": [
        1,
        3,
        5
      ],
      "group": "contains1",
      "cycle": [
        {
          "letter": 3,
          "start": 1,
          "end": 0
        },
        {
          "letter": 5,
          "start": 0,
          "end": 1
        },
        {
          "letter": 1,
          "start": 1,
          "end": 1
        }
      ]
    },
    {
      "support": [
        2,
        3,
        5
      ],
      "group": "contains3",
      "cycle": [
        {
          "letter": 2,
          "start": 1,
          "end": 0
        },
        {
          "letter": 5,
          "start": 0,
          "end": 1
        },
        {
          "letter": 3,
          "start": 1,
          "end": 1
        }
      ]
    },
    {
      "support": [
        1,
        2,
        3,
        5
      ],
      "group": "contains1",
      "cycle": [
        {
          "letter": 2,
          "start": 1,
          "end": 0
        },
        {
          "letter": 5,
          "start": 0,
          "end": 1
        },
        {
          "letter": 1,
          "start": 1,
          "end": 1
        },
        {
          "letter": 3,
          "start": 1,
          "end": 1
        }
      ]
    },
    {
      "support": [
        7
      ],
      "group": "contains7",
      "cycle": [
        {
          "letter": 7,
          "start": 1,
          "end": 1
        }
      ]
    },
    {
      "support": [
        1,
        7
      ],
      "group": "contains1",
      "cycle": [
        {
          "letter": 1,
          "start": 1,
          "end": 1
        },
        {
          "letter": 7,
          "start": 1,
          "end": 1
        }
      ]
    },
    {
      "support": [
        2,
        7
      ],
      "group": "contains7",
      "cycle": [
        {
          "letter": 2,
          "start": 1,
          "end": 1
        },
        {
          "letter": 7,
          "start": 1,
          "end": 1
        }
      ]
    },
    {
      "support": [
        1,
        2,
        7
      ],
      "group": "contains1",
      "cycle": [
        {
          "letter": 1,
          "start": 1,
          "end": 1
        },
        {
          "letter": 2,
          "start": 1,
          "end": 1
        },
        {
          "letter": 7,
          "start": 1,
          "end": 1
        }
      ]
    },
    {
      "support": [
        3,
        7
      ],
      "group": "contains3",
      "cycle": [
        {
          "letter": 3,
          "start": 1,
          "end": 1
        },
        {
          "letter": 7,
          "start": 1,
          "end": 1
        }
      ]
    },
    {
      "support": [
        1,
        3,
        7
      ],
      "group": "contains1",
      "cycle": [
        {
          "letter": 1,
          "start": 1,
          "end": 1
        },
        {
          "letter": 3,
          "start": 1,
          "end": 1
        },
        {
          "letter": 7,
          "start": 1,
          "end": 1
        }
      ]
    },
    {
      "support": [
        2,
        3,
        7
      ],
      "group": "contains3",
      "cycle": [
        {
          "letter": 2,
          "start": 1,
          "end": 1
        },
        {
          "letter": 3,
          "start": 1,
          "end": 1
        },
        {
          "letter": 7,
          "start": 1,
          "end": 1
        }
      ]
    },
    {
      "support": [
        1,
        2,
        3,
        7
      ],
      "group": "contains1",
      "cycle": [
        {
          "letter": 1,
          "start": 1,
          "end": 1
        },
        {
          "letter": 2,
          "start": 1,
          "end": 1
        },
        {
          "letter": 3,
          "start": 1,
          "end": 1
        },
        {
          "letter": 7,
          "start": 1,
          "end": 1
        }
      ]
    },
    {
      "support": [
        5,
        7
      ],
      "group": "contains7",
      "cycle": [
        {
          "letter": 7,
          "start": 1,
          "end": 0
        },
        {
          "letter": 5,
          "start": 0,
          "end": 1
        }
      ]
    },
    {
      "support": [
        1,
        5,
        7
      ],
      "group": "contains1",
      "cycle": [
        {
          "letter": 7,
          "start": 1,
          "end": 0
        },
        {
          "letter": 5,
          "start": 0,
          "end": 1
        },
        {
          "letter": 1,
          "start": 1,
          "end": 1
        }
      ]
    },
    {
      "support": [
        2,
        5,
        7
      ],
      "group": "contains7",
      "cycle": [
        {
          "letter": 2,
          "start": 1,
          "end": 0
        },
        {
          "letter": 5,
          "start": 0,
          "end": 1
        },
        {
          "letter": 7,
          "start": 1,
          "end": 1
        }
      ]
    },
    {
      "support": [
        1,
        2,
        5,
        7
      ],
      "group": "contains1",
      "cycle": [
        {
          "letter": 2,
          "start": 1,
          "end": 0
        },
        {
          "letter": 5,
          "start": 0,
          "end": 1
        },
        {
          "letter": 1,
          "start": 1,
          "end": 1
        },
        {
          "letter": 7,
          "start": 1,
          "end": 1
        }
      ]
    },
    {
      "support": [
        3,
        5,
        7
      ],
      "group": "contains3",
      "cycle": [
        {
          "letter": 3,
          "start": 1,
          "end": 0
        },
        {
          "letter": 5,
          "start": 0,
          "end": 1
        },
        {
          "letter": 7,
          "start": 1,
          "end": 1
        }
      ]
    },
    {
      "support": [
        1,
        3,
        5,
        7
      ],
      "group": "contains1",
      "cycle": [
        {
          "letter": 3,
          "start": 1,
          "end": 0
        },
        {
          "letter": 5,
          "start": 0,
          "end": 1
        },
        {
          "letter": 1,
          "start": 1,
          "end": 1
        },
        {
          "letter": 7,
          "start": 1,
          "end": 1
        }
      ]
    },
    {
      "support": [
        2,
        3,
        5,
        7
      ],
      "group": "contains3",
      "cycle": [
        {
          "letter": 2,
          "start": 1,
          "end": 0
        },
        {
          "letter": 5,
          "start": 0,
          "end": 1
        },
        {
          "letter": 3,
          "start": 1,
          "end": 1
        },
        {
          "letter": 7,
          "start": 1,
          "end": 1
        }
      ]
    },
    {
      "support": [
        1,
        2,
        3,
        5,
        7
      ],
      "group": "contains1",
      "cycle": [
        {
          "letter": 2,
          "start": 1,
          "end": 0
        },
        {
          "letter": 5,
          "start": 0,
          "end": 1
        },
        {
          "letter": 1,
          "start": 1,
          "end": 1
        },
        {
          "letter": 3,
          "start": 1,
          "end": 1
        },
        {
          "letter": 7,
          "start": 1,
          "end": 1
        }
      ]
    }
  ]
}
```
