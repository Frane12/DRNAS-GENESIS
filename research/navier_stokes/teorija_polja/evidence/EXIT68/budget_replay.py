"""Rational replay of the reported EXIT68 component budget.
This checks only arithmetic of the inherited, separately derived enclosures,
not the upstream interval quadrature, the new output reconstruction, or R3 regularity.
"""
from fractions import Fraction as R
# Upward rounded bounds for S=12, h=1/8, L=9, delta=.8, dt=.02.
components = {
    "inner_projection": R(".000622838"),
    "lattice_and_tail": R(".000028226"),
    "inner_gauss24": R(".0000000041"),
    "time_interpolation": R(".000179985"),
}
total = sum(components.values())
target = R(".003")
assert total < R(".000832")
assert target-total > R(".002168")
print("d2-to-W2 bound:", float(total))
print("remaining conditional budget:", float(target-total))
# The W2-to-old-reconstruction premise remains open.
