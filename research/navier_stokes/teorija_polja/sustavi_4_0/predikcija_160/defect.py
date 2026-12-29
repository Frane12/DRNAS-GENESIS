"""A cubic Lobatto path, its full PDE defect, and a perturbation majorant."""

from flow import *
import sys


def collocation(K, n, h, iters=4):
    a = pad(np.load(CACHE / "u573.npy"), 2 * K + 1)
    f = h * rhs(a, n)
    g = d = f
    for _ in range(iters):
        mid = a + (5 * f + 8 * g - d) / 24
        end = a + (f + 4 * g + d) / 6
        g = h * rhs(mid, n)
        d = h * rhs(end, n)
        print("Picard", K, _, flush=True)
    # Integrated Lagrange basis on 0, 1/2, 1
    return [a, f, (-3 * f + 4 * g - d) / 2, 2 * (f - 2 * g + d) / 3]


def evaluate(c, x):
    a, b, d, e = c
    return a + x * (b + x * (d + x * e)), b + x * (2 * d + x * 3 * e)


def constants(c, n):
    K = c[0].shape[-1] - 1
    k = freq(2 * K + 1)
    r = np.sqrt(dot(k, k))
    D = np.zeros(4)
    for i, a in enumerate(c):
        amp = np.sqrt(sum(abs(v) ** 2 for v in a))
        amp[..., 1:] *= 2
        # The zero-order coefficient gets a tighter spatial bound by Bernstein.
        if i == 0:
            samples = np.zeros((n, n, n))
            for v in a:
                for x in k:
                    y = inv(v * (1j * x), n)
                    samples += y * y
            D[0] += np.sqrt(samples.max()) / np.cos(np.pi * K / n) ** 3
        else:
            D[0] += np.sum(amp * r)
        for j in range(1, 4):
            D[j] += np.sum(amp * r ** (j + 1))
    return list(D)


def residual(c, n, h):
    K = c[0].shape[-1] - 1
    assert n > 4 * K
    k = freq(n)
    q = dot(k, k)
    nodes, weights = np.polynomial.legendre.leggauss(7)
    values = []
    for x, w in zip((nodes + 1) / 2, weights / 2):
        u, us = evaluate(c, x)
        R = project(fw(rot(u, n)), k)
        # Discard only outside the exact product support.
        for ki in k:
            R *= abs(ki) <= 2 * K
        l = freq(2 * K + 1)
        R -= pad(us / h + NU * dot(l, l) * u, n)
        values.append(dict(x=x, w=w, R0=norm(R), R3=norm(R, q**3)))
        print("Residual", values[-1], flush=True)
        del R
    return values


def majorant(data, R):
    h = data["h"]
    a, b, c, d = data["D"]
    M = 4 * a + 6 * b / R + 4 * c / R**2 + d / R**3
    # max norm of error in L2 and scaled homogeneous H3
    C = 12 * R**2.5  # same constant as the rational certificate, integer R >= 2
    A = h * np.sqrt(
        sum(p["w"] * (p["R0"] ** 2 + p["R3"] ** 2 / R**6) for p in data["residual"])
    )
    A0 = h * np.sqrt(sum(p["w"] * p["R0"] ** 2 for p in data["residual"]))
    den = 1 - 7 * C * A * np.expm1(h * M) / M
    result = dict(R=R, M=M, C=C, A=A, A0=A0, den=den, closes=bool(den > 0))
    if den <= 0:
        return result
    D = A * np.exp(M * h) / den
    e0 = A0 * np.exp(a * h)
    e3 = D * R**3
    e1 = (e0**2 * e3) ** (1 / 3)
    e2 = (e0 * e3**2) ** (1 / 3)
    A1 = C * D
    r = data["endpoint"]
    # P = - integral d_i u_j d_j u_k d_i u_k
    P_error = min(3 * a * r["D1"] * e1, r["DP"] * e0) + (3 * a + A1) * e1**2
    Y_error = 2 * (P_error + NU * (2 * r["D4"] * e0 + e2**2))
    Z_error = 2 * r["D2"] * e0 + e1**2
    result.update(e0=e0, e1=e1, e2=e2, e3=e3, A1=A1, Y_error=Y_error, Z_error=Z_error)
    return result


def endpoint(u, n):
    k = freq(u.shape[-2])
    q = dot(k, k)
    v = rhs(u, n)
    # D P(u)[e] = <L N + omega x Lu + curl(Lu x u), e>
    p = n if n > 4 * (u.shape[-1] - 1) else fft.next_fast_len(4 * (u.shape[-1] - 1) + 1)
    lu = inv(q * u, p)
    x = fw(cross(inv(curl(u, k), p), lu))
    x += curl(fw(cross(lu, inv(u, p))), freq(p))
    kp = freq(p)
    x += dot(kp, kp) * fw(rot(u, p))
    project(x, kp)
    return dict(
        Z=inner(u, u, q),
        Y=2 * inner(u, v, q),
        D1=norm(u, q),
        D2=norm(u, q * q),
        D4=norm(u, q**4),
        DP=norm(x),
    )


def main(K, n, p):
    h = json.loads((OUT / "source.json").read_text())["h"]
    c = collocation(K, n, h)
    u, _ = evaluate(c, 1.0)
    np.save(CACHE / f"q{K}", u)
    data = dict(K=K, n=n, pad=p, h=h, D=constants(c, p), endpoint=endpoint(u, p))
    print("path", data, flush=True)
    data["residual"] = residual(c, p, h)
    data["bounds"] = [majorant(data, R) for R in range(50, 201, 10)]
    save(f"bound{K}.json", data)
    for r in data["bounds"]:
        print(r["R"], r["den"], r.get("Y_error"), r.get("Z_error"))


if __name__ == "__main__":
    main(*map(int, sys.argv[1:]))
