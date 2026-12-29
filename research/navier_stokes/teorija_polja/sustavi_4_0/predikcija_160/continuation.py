"""Independent RK4 control on the time span between the adjacent captures."""

import sys
from flow import *


def rk(a, n, h):
    p = rhs(a, n)
    q = rhs(a + h / 2 * p, n)
    r = rhs(a + h / 2 * q, n)
    return a + h / 6 * (p + 2 * q + 2 * r + rhs(a + h * r, n))


def compare(a, b):
    # b is reference
    k = freq(b.shape[-2])
    s = 1 + dot(k, k)
    delta = pad(a, b.shape[-2]) - b
    return dict(L2=norm(delta), H2_relative=norm(delta, s**2) / norm(b, s**2))


def load(K, steps):
    return np.load(CACHE / f"rk{K}_{steps}.npy")


def run(K, steps, n):
    h = json.loads((OUT / "source.json").read_text())["h"]
    a = pad(np.load(CACHE / "u573.npy"), 2 * K + 1)
    for i in range(steps):
        a = rk(a, n, h / steps)
        print(K, steps, i + 1, flush=True)
    np.save(CACHE / f"rk{K}_{steps}", a)
    q = dot(freq(2 * K + 1), freq(2 * K + 1))
    return dict(
        K=K,
        n=n,
        substeps=steps,
        Z=inner(a, a, q),
        Y=2 * inner(a, rhs(a, n), q),
        energy=inner(a, a) / 2,
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        K, S, N = map(int, sys.argv[1:])
        save(f"rk{K}_{S}.json", run(K, S, N))
    else:
        results = {}
        keys = sorted(
            (int(p.stem[2:].split("_")[0]), int(p.stem.split("_")[1]))
            for p in OUT.glob("rk[0-9]*_*.json")
        )
        ref = load(*keys[-1])
        for K, S in keys:
            a = load(K, S)
            r = compare(a, ref)
            if (K, S // 2) in keys:
                r["time"] = compare(load(K, S // 2), a)
            lower = [j for j, s in keys if s == S and j < K]
            if lower:
                r["space"] = compare(load(max(lower), S), a)
            results[f"{K}_{S}"] = r
        results["MAC"] = compare(np.load(CACHE / "u574.npy"), ref)
        save("rk_tests.json", results)
