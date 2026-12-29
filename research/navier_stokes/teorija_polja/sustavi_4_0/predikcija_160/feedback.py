"""Full initial NS tangents. Use cubic and quartic transfer, pressure and phases."""

from flow import *
from sys import argv


def cmode(a, idx):
    # Vector values on integer indices, with reality for negative z.
    r = a.shape[-1] - 1
    sign = np.where(idx[:, 2] < 0, -1, 1)
    ix = idx * sign[:, None]
    x = a[(slice(None), *ix.T)].T
    return np.where((sign < 0)[:, None], x.conj(), x)


def triads(u, v, N, k0=None):
    K = u.shape[-1] - 1
    k = freq(2 * K + 1)
    q = dot(k, k)
    kN = crop(N, K)
    if k0 is None:
        p = 2 * q * dot(u.conj(), kN).real
        idx = np.unravel_index(p.argmax(), p.shape)
        k0 = [
            int(x[i, 0, 0]) if j == 0 else int(x[0, i, 0]) if j == 1 else i
            for j, (x, i) in enumerate(zip(k, idx))
        ]
    r = np.array([k0])
    x = cmode(u, r)[0]
    dx = cmode(v, r)[0]
    p = np.indices((2 * K + 1,) * 3).reshape(3, -1).T - K
    # Symmetrise p and q. Include zero-input channels with nonzero derivatives
    # separately in the full modal derivative below.
    t = r - p
    keep = (abs(t) <= K).all(axis=1)
    p, t = p[keep], t[keep]
    a, b = cmode(u, p), cmode(u, t)
    c, d = cmode(v, p), cmode(v, t)

    def term(a, b, x):
        return -1j * (a @ r[0]) * (b @ x.conj())

    F = term(a, b, x)
    D = term(c, b, x) + term(a, d, x) + term(a, b, dx)
    total = F.sum()
    assert abs(total - x.conj() @ cmode(N, r)[0]) < 1e-12
    pair = (F + term(b, a, x)) / 2
    rate = (D + term(d, a, x) + term(b, c, x) + term(b, a, dx)) / 2
    i = int(np.argmax(abs(pair.real)))
    # two orderings, unless p=q
    m = 1 if (p[i] == t[i]).all() else 2
    z = m * pair[i]
    dz = m * rate[i]
    return dict(
        k=k0,
        p=p[i].tolist(),
        q=t[i].tolist(),
        count=len(p),
        re=z.real,
        im=z.imag,
        phase=np.angle(z),
        phase_rate=(dz / z).imag,
        real_rate=dz.real,
        Z_transfer=2 * (r[0] @ r[0]) * z.real,
        total_real=total.real,
        total_imag=total.imag,
        Z_transfer_total=2 * (r[0] @ r[0]) * total.real,
        abs_sum=float(abs(F.real).sum()),
    )


def analyze(u, n, deep=True):
    K = u.shape[-1] - 1
    assert n >= (5 * K + 1 if deep else 4 * K + 1)
    k = freq(2 * K + 1)
    q = dot(k, k)
    l = freq(4 * K + 1)
    w = dot(l, l)

    def f(a):
        return crop(fw(a), 2 * K)

    def grad(a):
        return np.stack([1j * m * a for m in l])

    def extend(a):
        return pad(a, 4 * K + 1)

    x = inv(u, n)
    y = inv(curl(u, k), n)
    R = f(cross(x, y))
    N = project(R.copy(), l)
    gp = R - N - grad(f(dot(x, x) / 2))
    del R
    v = N - NU * extend(q * u)
    # A=(omega.grad)omega. Cp= -int omega_i Hess_ij(p) omega_j
    A = grad(f(dot(y, y) / 2)) - f(cross(y, inv(q * u, n)))
    Cp = inner(gp, A)
    stretch = 0.0
    for a in u:
        s = sum(y[i] * inv(1j * k[i] * a, n) for i in range(3))
        stretch += np.mean(s * s)
    del s

    def linear(b):
        z = k if b.shape[-1] == K + 1 else l
        return f(cross(inv(b, n), y) + cross(x, inv(curl(b, z), n)))

    # This projected intermediate suffices for pairings with u,N,v only.
    T = project(linear(v), l)
    J = T - NU * w * v
    viscdir = -NU * q * u
    Fv = inner(viscdir, crop(N, K), q) + inner(u, crop(linear(viscdir), K), q)
    Z = inner(u, u, q)
    P = inner(u, crop(N, K), q)
    D = NU * inner(u, u, q**2)
    dD = 2 * NU * inner(u, crop(v, K), q * q)
    dP = inner(v, N, w) + inner(u, crop(T, K), q)
    Q4 = 2 * (dP - Fv)
    H2 = 2 * (dP - dD)
    assert abs(Q4 - 2 * (stretch + Cp)) < 2e-9
    assert abs(H2 - 2 * (inner(v, v, w) + inner(u, crop(J, K), q))) < 1e-9
    result = dict(
        K=K,
        pad=n,
        Z=Z,
        Y=2 * (P - D),
        P=P,
        D=D,
        Zpp=H2,
        DP=dP,
        Dvisc=dD,
        Q4=Q4,
        pressure=Cp,
        stretch=stretch,
        viscP=Fv,
        rest=2 * (Fv - dD),
        defect=Q4 - 2 * (stretch + Cp),
        grad_p=norm(gp),
        energy_leak=inner(u, crop(N, K)),
        projected_Zpp=2
        * (
            inner(crop(v, K), crop(v, K), q)
            + inner(u, crop(linear(crop(v, K)), K) - NU * q * crop(v, K), q)
        ),
        relative_v_leak=np.sqrt(
            max(0, 1 - inner(crop(v, K), crop(v, K)) / inner(v, v))
        ),
    )
    if not deep:
        return result
    # Pressure derivative from the product rule before integration by parts.
    b = inv(v, n)
    gp1 = linear(v) - T - grad(f(dot(x, b)))
    C1 = inner(gp1, A)
    result["grad_pt"] = norm(gp1)
    del gp1, A
    dy = inv(curl(v, l), n)
    C2 = inner(
        gp, grad(f(dot(y, dy))) - f(cross(dy, inv(q * u, n)) + cross(y, inv(w * v, n)))
    )
    del gp
    S1 = 0.0
    for a, da in zip(u, v):
        s = sum(y[i] * inv(1j * k[i] * a, n) for i in range(3))
        ds = sum(
            dy[i] * inv(1j * k[i] * a, n) + y[i] * inv(1j * l[i] * da, n)
            for i in range(3)
        )
        S1 += 2 * np.mean(s * ds)
    del s, ds
    G2 = crop(f(cross(b, dy)), K)
    del b, dy
    T2 = crop(linear(J), K) + 2 * G2
    P2 = inner(J, N, w) + 2 * inner(v, T, w) + inner(u, T2, q)
    D2 = 2 * NU * (inner(v, v, w * w) + inner(u, crop(J, K), q * q))
    K3 = 2 * (3 * inner(v, J, w) + inner(u, T2 - NU * q * crop(J, K), q))
    assert abs(K3 - 2 * (P2 - D2)) < 1e-8
    # Independent derivative of DP(u)[-nu Lu] by the product rule.
    g = -NU * w * v
    Lv = extend(viscdir)
    L1 = linear(viscdir)
    L2 = crop(linear(g), K) + crop(
        f(
            cross(inv(viscdir, n), inv(curl(v, l), n))
            + cross(inv(v, n), inv(curl(viscdir, k), n))
        ),
        K,
    )
    dF = inner(g, N, w) + inner(Lv, T, w) + inner(v, L1, w) + inner(u, L2, q)
    assert abs(P2 - S1 - C1 - C2 - dF) < 1e-8
    result.update(
        Zppp=K3,
        Ppp=P2,
        Dpp=D2,
        pressure_dot=C1 + C2,
        pressure_field=C1,
        pressure_vorticity=C2,
        stretch_dot=S1,
        viscP_dot=dF,
        Q4_dot=2 * (C1 + C2 + S1),
        defect_derivative=P2 - S1 - C1 - C2 - dF,
    )
    del x, y
    shells = []
    for lo, hi in [
        (0, 2),
        (2, 4),
        (4, 8),
        (8, 16),
        (16, 32),
        (32, 64),
        (64, 128),
        (128, 256),
    ]:
        M = (w >= lo**2) & (w < hi**2)
        s = w * M
        shells.append(
            dict(
                lo=lo,
                hi=hi,
                T=2 * inner(u, crop(N, K), crop(s, K)),
                dT=2 * (inner(v, N, s) + inner(u, crop(T, K), crop(s, K))),
                ddT=2
                * (inner(J, N, s) + 2 * inner(v, T, s) + inner(u, T2, crop(s, K))),
                birth=2
                * inner(
                    N,
                    N,
                    s * (~extend(np.ones_like(q, dtype=complex)).real.astype(bool)),
                ),
                Z=inner(u, u, crop(s, K)),
            )
        )
    for field, val in [("T", 2 * P), ("dT", 2 * dP), ("ddT", 2 * P2)]:
        assert abs(sum(r[field] for r in shells) - val) < 1e-8
    result.update(shells=shells, triad=triads(u, v, N))
    return result


if __name__ == "__main__":
    for job in argv[1:]:
        tag, K, n, deep = map(int, job.split(","))
        u = crop(np.load(CACHE / f"u{tag}.npy"), K)
        report = analyze(u, n, bool(deep))
        print(tag, {k: v for k, v in report.items() if k != "shells"}, flush=True)
        save(f"field{tag}_{K}.json", report)
