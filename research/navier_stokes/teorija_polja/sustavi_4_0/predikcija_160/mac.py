"""Cross-audit the 5ebfb3c discrete tangent and localise the 573 -> 574 discrepancy."""

from flow import *


def native(z, j):
    a = fw(
        np.frombuffer(z.read(f"lab/field_{j}.f32"), "<f4")
        .reshape((4, N, N, N))[:3]
        .astype(float)
        .transpose(0, 3, 2, 1)
    )
    k = freq(N)
    dx = 2 * np.pi / N
    s = [2 * np.sin(dx * x / 2) / dx for x in k]
    lam = dot(s, s)
    ph = np.stack([np.broadcast_to(np.exp(-1j * dx * x / 2), lam.shape) for x in k])
    mult = np.ones((1, 1, 81)) * 2
    mult[..., 0] = mult[..., -1] = 1

    def phys(x):
        return fft.irfftn(ph.conj() * x, axes=AX, norm="forward", workers=3)

    def conv(u):
        # Ordered i,j in physical x,y,z coordinates. Quadratic on the discrete faces.
        g = np.zeros_like(u)
        for i in range(3):
            for j in range(3):
                prod = (u[i] + np.roll(u[i], -1, j)) * (u[j] + np.roll(u[j], -1, i))
                g[i] -= (prod - np.roll(prod, 1, j)) / (4 * dx)
        return project(ph * fw(g), s)

    b = project(ph * a, s)
    u = phys(b)
    n = conv(u)
    v = n - NU * lam * b
    w = phys(v)
    # Exact polarization of the quadratic flux.
    dn = (conv(u + w) - conv(u - w)) / 2
    c = dot(b.conj(), n)
    dc = dot(v.conj(), n) + dot(b.conj(), dn)
    r = np.divide(c, abs(c), out=np.zeros_like(c), where=abs(c) > 0)
    amplitude = (r.conj() * dc).real * r.real

    def integrate(d):
        return np.sum(2 * mult * lam * d)

    P = integrate(c.real)
    A = integrate(amplitude)
    change = integrate(dc.real)
    D = integrate(NU * lam * dot(b.conj(), b).real)
    dD = integrate(2 * NU * lam * dot(v.conj(), b).real)
    info = dict(
        step=j,
        P2=P,
        D2=D,
        Y=P - D,
        P2prime=change,
        D2prime=dD,
        Zpp=change - dD,
        amplitude=A,
        phase=integrate(dc.real - amplitude),
        zero=integrate(dc.real * (c == 0)),
    )
    ref = json.loads(
        (HERE.parent / "activation_audit/phase_feedback/n160_results.json").read_text()
    )
    target = ref["total_by_step"][str(j)]
    np.testing.assert_allclose(
        [P, change, A, info["phase"]], [target[i] for i in (0, 5, 6, 7)], rtol=1e-10
    )
    # T is the same linear reconstruction as flow.read (before any MAC re-projection).
    return info, project(crop(v, 52), freq(105)), project(crop(b, 52), freq(105))


def decompose(mv, ma):
    src = json.loads((OUT / "source.json").read_text())
    h = src["h"]
    a, b = [np.load(CACHE / f"u{i}.npy") for i in (573, 574)]
    k = freq(105)
    q = dot(k, k)

    def rot_C(x):
        # Only the contracted low modes are needed for finite increments.
        return project(crop(fw(rot(x, 160)), 52), k)

    da = b - a
    R = rot_C(a)

    def dR(x):
        return (rot_C(a + x) - rot_C(a - x)) / 2

    def derivative(x):
        return 2 * (inner(x, R, q) + inner(a, dR(x), q) - 2 * NU * inner(a, x, q * q))

    m = derivative(mv)
    gal = derivative(R - NU * q * a)
    sec = derivative(da / h)
    rem = 2 * (
        inner(da, dR(da), q) + inner(b, rot_C(da), q) - NU * inner(da, da, q * q)
    )
    f, g = [json.loads((OUT / f"field{i}_52.json").read_text()) for i in (573, 574)]
    mismatch = g["Y"] - f["Y"] - h * f["Zpp"]
    effects = dict(
        out_of_box=h * (gal - f["Zpp"]),
        in_box_MAC=h * (m - gal),
        finite_increment=h * (sec - m),
        nonlinear_readout=rem,
    )
    assert abs(gal - f["projected_Zpp"]) < 1e-9
    assert abs(sum(effects.values()) - mismatch) < 1e-10
    return dict(
        h=h,
        MAC_projection_L2=norm(ma - a),
        MAC_projection_H2=norm(ma - a, (1 + q) ** 2),
        mapped_tangent=m,
        secant=sec,
        gal=gal,
        total=mismatch,
        terms=effects,
    )


if __name__ == "__main__":
    with archive() as z:
        a, v, m = native(z, 573)
        b, _, _ = native(z, 574)
    h = json.loads((OUT / "source.json").read_text())["h"]
    report = dict(
        first=a,
        second=b,
        mapped=decompose(v, m),
        native_linear_defect=b["Y"] - a["Y"] - h * a["Zpp"],
    )
    save("mac.json", report)
    print(report)
