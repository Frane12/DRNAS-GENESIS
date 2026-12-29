"""NEMESIS. Filter sign twins numerically, certify separately in exact.py."""

import itertools as it
import numpy as np

K = np.array([[1, -1, -1], [0, 1, 1], [0, -1, 0], [1, -1, 0], [1, -2, -2]])


def search():
    k = np.vstack((K, -K))
    pairs = list(it.product(range(10), repeat=2))
    i, j = np.array(pairs).T
    out, ix = np.unique(np.vstack((k[i] + k[j], k)), axis=0, return_inverse=True)
    ix = ix[: len(i)]
    loc = {tuple(p): l for l, p in enumerate(out)}
    src = [loc[tuple(p)] for p in k]
    # v_p u_q at p+q=k on the original support
    a, b = np.array(pairs).T
    diff = np.array([loc[tuple(p)] for p in k[a] - k[b]])
    l = np.sum(out**2, axis=1)
    dot = lambda x, y: np.sum(x * y, axis=-1)

    def calc(U):
        u = np.vstack((U, U.conj())) / 2
        raw = np.zeros_like(out, dtype=complex)
        np.add.at(raw, ix, -1j * dot(u[i], k[j])[:, None] * u[j])
        press = dot(raw, out) / np.maximum(l, 1)
        n = raw - press[:, None] * out
        nu = (
            np.vdot(l[src, None] * u, n[src]).real
            / np.vdot(l[src, None] * u, l[src, None] * u).real
        )
        v = n.copy()
        v[src] -= nu * l[src, None] * u
        J = -nu * l[src, None] * v[src]
        np.add.at(
            J,
            a,
            -1j
            * (
                dot(v[diff], k[b])[:, None] * u[b]
                + dot(u[b], out[diff])[:, None] * v[diff]
            ),
        )
        zpp = 2 * (np.vdot(l[:, None] * v, v) + np.vdot(l[src, None] * u, J)).real
        return nu, zpp, abs(press) ** 2, dot(v, v.conj()).real

    rng = np.random.default_rng(413)
    bank = np.array(list(it.product(range(-2, 3), repeat=3)))
    choices = [bank[(bank @ p == 0) & np.any(bank != 0, axis=1)] for p in K]
    for trial in range(50000):
        U = np.array([rng.choice(c) for c in choices], complex)
        U[4] *= 1j / 10
        nu, y, P, V = calc(U)
        if nu <= 1e-6:
            continue
        U[3] *= -1
        _, z, P1, V1 = calc(U)
        if y * z < 0 and np.max(abs(P - P1)) < 1e-11:
            print(trial, nu, y, z, U, np.max(abs(V - V1)), flush=True)
            if np.max(abs(V - V1)) < 1e-11 or trial > 6000:
                break


if __name__ == "__main__":
    search()
