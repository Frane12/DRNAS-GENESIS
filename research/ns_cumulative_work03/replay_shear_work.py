"""Replay the three-mode shear control in #345 (requires numpy and scipy).

Fourier phases make the scalar ladder real. For cutoff L=1/2 the entire
mean-zero field stays above L, so the signed work on [s,t] is Y(t)-Y(s).
All reported roots and extrema are numerical.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.sparse import diags


def sign_changes(times, values, function):
    roots = []
    for left, right, first, last in zip(times, times[1:], values, values[1:]):
        if first * last < 0:
            roots.append(brentq(function, left, right))
    return roots


def replay(cutoff, method):
    nu = 0.02
    end = 26.0
    indices = np.arange(-cutoff, cutoff + 1)
    k = np.sqrt(1 + 9 * indices**2)
    shift = diags([np.ones(2 * cutoff), -np.ones(2 * cutoff)], [-1, 1],
                  shape=(len(k), len(k)), format="csc") / 2
    diffusion = diags(-nu * k**2, 0, format="csc")
    initial = np.zeros(len(k))
    initial[cutoff:cutoff + 2] = [10, 1]

    def rhs(t, b):
        v = np.exp(-9 * nu * t)
        rate = -nu * k**2 * b
        rate[1:] += v * b[:-1] / 2
        rate[:-1] -= v * b[1:] / 2
        return rate

    def jacobian(t, b):
        return diffusion + np.exp(-9 * nu * t) * shift

    options = {"jac": jacobian} if method == "BDF" else {}
    solution = solve_ivp(rhs, (0, end), initial, method=method, rtol=3e-11,
                         atol=2e-13, dense_output=True, **options)
    if not solution.success:
        raise RuntimeError(solution.message)

    def energy_and_rate(t):
        b = solution.sol(t)
        v = np.exp(-9 * nu * t)
        energy = (3 * v**2 + np.dot(k, b**2)) / 4
        transfer = v * np.dot(np.diff(k), b[:-1] * b[1:]) / 4
        loss = nu * (27 * v**2 + np.dot(k**3, b**2)) / 2
        direct = (-27 * nu * v**2 + np.dot(k * b, rhs(t, b))) / 2
        assert abs(transfer - loss - direct) < 1e-10
        return energy, transfer - loss

    start, initial_rate = energy_and_rate(0)
    expected = (240 * np.sqrt(10) - 377) / 100
    assert abs(initial_rate - expected) < 1e-12
    grid = np.linspace(0, end, 2601)
    energy, rate = np.array([energy_and_rate(t) for t in grid]).T
    extrema = sign_changes(grid, rate, lambda t: energy_and_rate(t)[1])
    returns = sign_changes(grid, energy - start, lambda t: energy_and_rate(t)[0] - start)
    values = np.array([energy_and_rate(t)[0] for t in [0, *extrema, end]])
    drawup = np.max(values - np.minimum.accumulate(values))
    positive_work = np.maximum(0, np.diff(values)).sum()
    print(f"{cutoff=} {method=} {extrema=} {returns=} {drawup=:.9f} "
          f"{positive_work=:.9f} second_gain={values[3]-values[2]:.9f}")


if __name__ == "__main__":
    for n in (6, 12, 24):
        replay(n, "BDF")
    replay(12, "DOP853")
