"""One more refinement pair, no change to the original gates."""

from evolve import *


def final(name, n, nu, T, steps):
    g = Grid(n, nu)
    a = g.begin(name)
    for i in range(steps):
        a = g.step(a, T / steps, g.rhs(a))
    b = np.zeros((3, 48, 48, 48), complex)
    b[(slice(None), *g.k.astype(int))] = a
    return b


if __name__ == "__main__":
    data = {}
    for name, nu, T, s in CASES[:4]:
        a = final(name, 36, nu, T, 2 * s)
        b = final(name, 36, nu, T, 4 * s)
        c = final(name, 48, nu, T, 4 * s)
        l = 1 + Grid(48, nu).l
        rel = lambda a, b: np.linalg.norm(l * (a - b)) / np.linalg.norm(l * b)
        data[name] = dict(
            dt=T / (4 * s),
            temporal=rel(a, b),
            spatial=rel(b, c),
            Z=np.vdot(c, (l - 1) * c).real,
        )
        print(name, data[name], flush=True)
    save("convergence.json", data)
