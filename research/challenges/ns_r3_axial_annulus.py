"""Exact controls for the cylindrical energy and cancellation bounds."""
import argparse
import json
from fractions import Fraction as Q
from pathlib import Path


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def squared_norm(values):
    return sum(x * x for x in values)


def audit():
    # Piecewise constant angular samples with exact weights. Equality for
    # constant tangential velocity also detects an incorrect energy factor.
    angular = 0
    sharp = 0
    for mean in range(-4, 5):
        for perturbation in range(-3, 4):
            velocity = [Q(mean) + perturbation * d for d in (-2, -1, 1, 2)]
            for radius in (Q(1, 5), Q(2, 3), Q(7)):
                # Γ/(2π) and annular energy density per dlogρ divided by π.
                circulation = radius * sum(velocity) / len(velocity)
                energy_density = radius**2 * squared_norm(velocity) / len(velocity)
                require(circulation**2 <= energy_density, "circle energy")
                require((circulation**2 == energy_density) == (perturbation == 0),
                        "sharp angular constant")
                angular += 1
                sharp += perturbation == 0

    # Two axial slices and two annular pieces of different areas.
    # Reconstruct the outer signed flux from the inner one by Stokes.
    stokes = 0
    screened = 0
    for a in range(-3, 4):
        for b in range(-3, 4):
            for c in range(-3, 4):
                for d in range(-3, 4):
                    inner = [Q(2), Q(-1)]
                    widths = [Q(1, 3), Q(2, 3)]
                    increments = [widths[0]*a + widths[1]*b,
                                  widths[0]*c + widths[1]*d]
                    outer = [x + y for x, y in zip(inner, increments)]
                    cost = widths[0]*(a*a+c*c) + widths[1]*(b*b+d*d)
                    require(squared_norm(increments) <= sum(widths)*cost,
                            "annular Stokes cost")
                    # Check (||inner||-||outer||)_+² <= area * cost
                    # using only rational arithmetic, including zero outer flux.
                    i2, o2 = squared_norm(inner), squared_norm(outer)
                    if i2 > o2:
                        gap = i2 + o2 - sum(widths)*cost
                        require(gap <= 0 or gap**2 <= 4*i2*o2, "screening")
                        screened += 1
                    stokes += 1
    require(screened > 0, "missing positive-cost cases")

    # Γ/(2π)=1 on [r,R] saturates the logarithmic cost. Alternatively
    # a smooth azimuthal bump can have Γ(r) nonzero and Γ(2r)=0.
    # Sample the latter with a polynomial restricted to [r,2r].
    for scale in (1, 2, 4, 8):
        r = Q(1, scale)
        flux = lambda rho: (2 - rho / r)**2
        require(flux(r) == 1 and flux(2*r) == 0, "single-circle escape")
    return dict(angular=angular, sharp=sharp, stokes=stokes,
                positive_screening=screened, single_circle_controls=4,
                scope="exact finite algebra", universal_regularity="UNKNOWN")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = audit()
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result))
