"""Energy donors at the first doubling. Independent rotational convolution on the sublattice."""

from flow import *
from scipy.integrate import simpson

GRID = (120, 90, 180)
NU_D = 1e-8
GROUP = ((3, 0, 0), (0, 4, 0), (3, 4, 0), (0, 0, 2))


def measure(k, u, row, x0, x1, h):
    step = np.array([3, 4, 2])
    s = k // step
    assert np.array_equal(s * step, k) and np.all(3 * np.max(abs(s), axis=0) < GRID)
    idx = tuple((s % np.array(GRID)).T)

    def physical(v):
        a = np.zeros((3, GRID[0], GRID[1], GRID[2] // 2 + 1), complex)
        a[(slice(None), *idx)] = v
        return fft.irfftn(a, s=GRID, axes=AX, norm="forward", overwrite_x=True)

    l = dot(k.T, k.T)
    w = np.where(k[:, 2] == 0, 1.0, 2.0)
    n = project(
        fw(cross(physical(u), physical(curl(u, k.T))))[(slice(None), *idx)], k.T
    )
    B = w @ dot(n.conj(), n).real
    E = w * dot(u.conj(), u).real / 2
    P = w * dot(u.conj(), n).real
    assert abs(P.sum()) < 1.0e-10
    np.testing.assert_allclose(
        [B, l @ P, 2 * l @ E, 2 * E.sum()],
        [row[t] for t in ("B", "P", "Z", "U")],
        rtol=1.0e-10,
    )
    # Minimize ||N+c.grad u||^2 over R^3. Check by direct substitution.
    G = (k.T * (2 * E)) @ k
    b = k.T @ (w * dot(u.conj(), n).imag)
    c = -np.linalg.pinv(G, hermitian=True) @ b
    shifted = n + 1j * (k @ c) * u
    Bstar = w @ dot(shifted.conj(), shifted).real
    assert abs(Bstar - B - b @ c) < 1.0e-9
    # Direct advective convolution for each of the four original pairs.
    # Lookup the partner k-p in a zero-padded box, including negative z.
    positive = s[:, 2] > 0
    freq_all = np.vstack((s, -s[positive]))
    v = np.hstack((u, u[:, positive].conj()))
    radius = np.max(abs(s), axis=0) + 1
    lookup = np.full(tuple(2 * radius + 1), len(freq_all), int)
    lookup[tuple((freq_all + radius).T)] = np.arange(len(freq_all))
    V = np.pad(v, ((0, 0), (0, 1)))
    entries = {}
    old = np.zeros(len(k), bool)
    for point in (*GROUP, None):
        select = (
            ~old
            if point is None
            else np.all(k == point, axis=1) | np.all(k == -np.array(point), axis=1)
        )
        old |= select
        Z = 2 * l[select] @ E[select]
        entries[str(point) if point else "rest"] = dict(
            energy=E[select].sum(), Z=Z, transfer=P[select].sum(), loss=NU_D * Z
        )
        if point is not None:
            receiver = np.array(point) // step
            q = receiver - freq_all
            ids = lookup[tuple((q + radius).T)]
            # (u_p dot q) = (u_p dot k) since u_p is solenoidal.
            adv = -1j * (V[:, ids] @ (np.array(point) @ v))
            direct = 2 * np.vdot(V[:, lookup[tuple(receiver + radius)]], adv).real
            entries[str(point)]["direct"] = direct
            assert abs(direct - P[select].sum()) < 1.0e-9
    # Compare independently with d2bc480 using the actual Galerkin source.
    t = row["t"]
    a = NU_D * l
    m = np.divide(2 * a, -np.expm1(-2 * a * h), where=a > 0, out=np.full_like(a, 1 / h))
    Fb = m * np.exp(-a * (h - t)) * (x1 - np.exp(-a * h) * x0)

    def ratio(s):
        return np.divide(
            np.sinh(a * s), np.sinh(a * h), where=a > 0, out=np.full_like(a, s / h)
        )

    v = ratio(h - t) * x0 + ratio(t) * x1

    def ip(p, q):
        return w @ dot(p.conj(), q).real

    rev = n - 2 * a * u
    rad = ip(rev, u) / ip(u, u) * u
    z = rev - rad
    H = dict(
        m=ip(Fb, v),
        Q=ip(n - Fb, n - Fb),
        beta2=t * (h - t) / h * ip(Fb, Fb),
        radial=ip(rad, rad),
        tangent=ip(z, z),
        reverse=ip(rev, rev),
        neutral=ip(Fb, v) + ip(Fb, u - v) + ip(n - Fb, u),
    )
    assert abs(H["neutral"]) < 1.0e-9
    return dict(t=row["t"], B=B, Bstar=Bstar, shift=c.tolist(), modes=entries, bridge=H)


def panel(tag, ref):
    src = CACHE / (tag + ".zip")
    assert hashlib.sha256(src.read_bytes()).hexdigest() == ref["zip_sha"]
    rows = []
    with zipfile.ZipFile(src) as z:

        def endpoint(i):
            with np.load(io.BytesIO(z.read(ref["samples"][i]["file"]))) as ck:
                return ck["u"]

        x0, x1 = endpoint(0), endpoint(-1)
        h = ref["samples"][-1]["t"]
        for x in ref["samples"]:
            with np.load(io.BytesIO(z.read(x["file"]))) as ck:
                u = ck["u"]
                assert (
                    hashlib.sha256(np.ascontiguousarray(u).view(np.uint8)).hexdigest()
                    == x["sha"]
                )
                rows.append(measure(ck["k"].astype(int), u, x, x0, x1, h))
    t = np.array([r["t"] for r in rows])
    summary = {}
    for name in rows[0]["modes"]:

        def series(key):
            return np.array([r["modes"][name][key] for r in rows])

        E, T, D = map(series, ["energy", "transfer", "loss"])
        net = E[-1] - E[0]
        flux = simpson(T, x=t)
        loss = simpson(D, x=t)
        summary[name] = dict(
            E0=E[0],
            E1=E[-1],
            change=net,
            T0=T[0],
            T1=T[-1],
            negative=int(np.sum(T < -1.0e-10)),
            positive=int(np.sum(T > 1.0e-10)),
            simpson=flux,
            loss=loss,
            defect=net - flux + loss,
            trap_defect=net - np.trapezoid(T - D, x=t),
        )
    bridge = {
        key: simpson([r["bridge"][key] for r in rows], x=t)
        for key in ["Q", "radial", "tangent", "reverse", "beta2"]
    }
    m = np.array([r["bridge"]["m"] for r in rows])
    energy = ref["samples"][0]["U"]
    bridge.update(
        delta_m=m[-1] - m[0],
        G_end=simpson(m * m, x=t) / (np.sqrt(energy) + np.sqrt(bridge["beta2"])) ** 2,
    )
    print(tag, bridge, flush=True)
    return dict(
        summary=summary,
        bridge=bridge,
        simpson_reduced=simpson([r["Bstar"] for r in rows], x=t),
        samples=rows,
    )


if __name__ == "__main__":
    ref = json.loads((HERE.parent / "integracija/results/transition.json").read_text())
    save("donors.json", {tag: panel(tag, lane) for tag, lane in ref.items()})
