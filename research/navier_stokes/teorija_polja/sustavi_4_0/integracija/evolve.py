"""Periodic unforced 3DNS. RK4 with strict two thirds. Track events without resets."""

import sys
from scipy import fft
from scipy.optimize import brentq
from common import *
from exact import amplitudes, initial

sys.path.insert(0, str(SAT))
import quadratic_panel as panel


def cross(a, b):
    return np.array(
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    )


def F(a):
    return fft.fftn(a, axes=(-3, -2, -1), norm="forward")


def inv(a):
    return fft.ifftn(a, axes=(-3, -2, -1), norm="forward").real


class Grid:
    def __init__(self, n, nu):
        self.n, self.nu = n, nu
        self.k = np.array(
            np.meshgrid(*[np.rint(fft.fftfreq(n, 1 / n))] * 3, indexing="ij")
        )
        self.l = np.sum(self.k**2, axis=0)
        self.mask = np.max(abs(self.k), axis=0) < n / 3
        self.inv = 1 / np.maximum(self.l, 1)

    def project(self, v):
        return (v - self.k * np.sum(self.k * v, axis=0) * self.inv) * self.mask

    def rhs(self, u):
        return (
            self.project(F(cross(inv(u), inv(1j * cross(self.k, u)))))
            - self.nu * self.l * u
        )

    def step(self, u, h, v):
        b = self.rhs(u + h * v / 2)
        c = self.rhs(u + h * b / 2)
        d = self.rhs(u + h * c)
        return u + (h / 6) * (v + 2 * b + 2 * c + d)

    def begin(self, name):
        u = np.zeros(self.k.shape, complex)
        if name[:-1] in amplitudes:
            for k, a in initial(name[:-1], 1 if name[-1] == "+" else -1).items():
                u[(slice(None), *k)] = [complex(float(x.x), float(x.y)) for x in a]
        elif name == "P4":
            # p4_mixed_gradient_envelope.py, initial(), denominator 16
            for ax in [1, 2]:
                for m in [-1, 0, 1]:
                    for s in [-1, 1]:
                        k = [m, 0, 0]
                        k[ax] = s
                        u[(0, *k)] = 1 if m == 0 else (-1 + 1j * m) / 4
                        u[(ax, *k)] = -m * s * u[(0, *k)]
            for m, i, j in np.ndindex(2, 2, 2):
                k, i, j = 2 * m - 1, 2 * i - 1, 2 * j - 1
                u[:, k, i, j] = 1j * np.array([2 * k, -i, -j]) / 16
        elif name == "rank3":
            for k, (a, b) in panel.field(**panel.FIELDS[1]).items():
                u[(slice(None), *k)] = np.array(a, float) + 1j * np.array(b, float)
        else:
            x, y, z = np.indices(self.l.shape) * 2 * np.pi / self.n
            if name == "TG":
                u = F(
                    np.array(
                        [
                            np.sin(x) * np.cos(y) * np.cos(z),
                            -np.cos(x) * np.sin(y) * np.cos(z),
                            0 * z,
                        ]
                    )
                )
                u *= 2 / np.linalg.norm(u)
            elif name == "MIX":
                u = F(
                    np.array(
                        [
                            np.sin(a) + np.cos(b) + 0.8 * np.sin(3 * b) * np.cos(2 * a)
                            for a, b in [(z, y), (x, z), (y, x)]
                        ]
                    )
                )
                u /= np.linalg.norm(u)
            else:
                raise ValueError(name)
            u[abs(u) < 1e-14] = 0
        assert np.max(abs(self.project(u) - u)) < 1e-13
        return u

    def Z(self, u):
        return np.vdot(u, self.l * u).real

    def zp(self, u, v):
        return 2 * np.vdot(v, self.l * u).real

    def curvature(self, u, v):
        j = (
            self.project(
                F(
                    cross(inv(v), inv(1j * cross(self.k, u)))
                    + cross(inv(u), inv(1j * cross(self.k, v)))
                )
            )
            - self.nu * self.l * v
        )
        return 2 * self.Z(v) + self.zp(u, j)

    def observe(self, t, u, v, M, z0):
        m = self.mask
        a, b, l = u[:, m], v[:, m], self.l[m]
        n = b + self.nu * l * a
        r = spectral(a, n, l, 1.0, self.nu, M, z0)
        r["t"] = t
        r["helicity"] = np.vdot(a, 1j * cross(self.k[:, m], a)).real
        r["div"] = np.max(abs((a * self.k[:, m]).sum(axis=0)))
        power = np.sum((a.conj() * n).real, axis=0)
        r["flux_abs"] = np.sum(abs(power))
        r["work_error"] = abs(np.sum(power))
        r["phase_signed"] = r["P"] / max(1e-30, np.sum(l * abs(power)))
        G = r["U"] * r["A2"] - r["Z"] ** 2
        ell = r["U"] * np.sum(l**3 * np.sum(abs(a) ** 2, axis=0)) - r["Z"] * r["A2"]
        r["orthogonal"] = (
            np.sum(l * l * power) - ell * r["P"] / G
            if G > 1e-10 * r["U"] * r["A2"]
            else None
        )
        return r


def plan(name, n, nu, T):
    g = Grid(n, nu)
    a = g.begin(name)
    v = g.rhs(a)
    zp, zpp = g.zp(a, v), g.curvature(a, v)
    tau = -zp / zpp if zpp else np.inf
    return dict(Zp=zp, Zpp=zpp, predicted=tau if 1e-10 < tau <= T else None)


def simulate(name, n, nu, T, steps, label):
    g = Grid(n, nu)
    u = g.begin(name)
    v = g.rhs(u)
    z0 = M = g.Z(u)
    rows = [g.observe(0.0, u, v, M, z0)]
    roots, events = [], []
    h = T / steps
    for i in range(steps):
        t = i * h
        end = g.step(u, h, v)
        ve = g.rhs(end)

        def state(x):
            return u + x * (
                h * v
                + x
                * (
                    3 * (end - u)
                    - h * (2 * v + ve)
                    + x * (2 * (u - end) + h * (v + ve))
                )
            )

        # Location uses the native RHS of the dense state, not the slope
        # of an interpolated history. This does not certify unseen events.
        nodes = [1.0]
        if g.zp(u, v) * g.zp(end, ve) < 0:
            s = brentq(lambda x: g.zp(state(x), g.rhs(state(x))), 0, 1)
            if 1e-10 < s < 1 - 1e-10:
                roots.append(t + s * h)
                nodes.insert(0, s)
        left = 0.0
        for right in nodes:
            a = state(right) if right < 1 else end
            z = g.Z(a)
            if z > M:
                for kind, target in [
                    ("return", M),
                    (
                        "double",
                        z0 * 2 ** (1 + sum(e["kind"] == "double" for e in events)),
                    ),
                ]:
                    if g.Z(state(left)) < target - 1e-12 * z0 and z >= target:
                        x = brentq(lambda x: g.Z(state(x)) - target, left, right)
                        b = state(x)
                        vb = g.rhs(b)
                        assert g.zp(b, vb) > 0
                        r = g.observe(t + x * h, b, vb, target, z0)
                        if left < x < right:
                            rows.append(r)
                        event = dict(
                            kind=kind, t=r["t"], Z=r["Z"], k=r["k"], Zp=r["Zp"]
                        )
                        if kind == "double":
                            event["profile"] = (
                                label + "-hit" + str(len(events)) + ".npz"
                            )
                            np.savez_compressed(
                                OUT / event["profile"],
                                q=g.k[:, g.mask],
                                uh=b[:, g.mask],
                                scale=r["k"],
                                nu=nu,
                                t=r["t"],
                            )
                            event["memory"] = ledger(
                                rows if x < right else rows + [r], nu
                            )
                        events.append(event)
            M = max(M, z)
            rows.append(
                g.observe(t + right * h, a, g.rhs(a) if right < 1 else ve, M, z0)
            )
            left = right
        u, v = end, ve
    assert (
        max(r["div"] for r in rows) < 1e-10
        and max(r["work_error"] for r in rows) < 1e-9
    )
    return (
        dict(
            n=n,
            nu=nu,
            T=T,
            steps=steps,
            turns=roots,
            events=events,
            ledger=ledger(rows, nu),
            X=M / z0,
            rows=rows,
        ),
        u,
    )


CASES = [
    ("PDF+", 30 / 2281, 0.12, 24),
    ("PDF-", 30 / 2281, 0.12, 24),
    ("NEMESIS+", 35 / 5631, 0.12, 24),
    ("NEMESIS-", 35 / 5631, 0.12, 24),
    ("P4", 0.001, 0.227325, 48),
    ("rank3", 67 / 116700, 0.035, 32),
    ("TG", 0.01, 1.1, 110),
    ("MIX", 0.02, 0.4, 40),
]

if __name__ == "__main__":
    predictions = {name: plan(name, 24, nu, T) for name, nu, T, _ in CASES}
    lock = OUT / "predictions.json"
    if lock.exists():
        for k, r in json.loads(lock.read_text()).items():
            for j, x in r.items():
                assert (x is None and predictions[k][j] is None) or np.isclose(
                    x, predictions[k][j]
                )
    else:
        save(lock.name, predictions)
    if "--lock" in sys.argv:
        sys.exit()
    results = {}
    for name, nu, T, s in CASES:
        samples = []
        for n, m, tag in [(24, s, "base"), (24, 2 * s, "half"), (32, 2 * s, "space")]:
            key = name + "_" + tag
            row, u = simulate(name, n, nu, T, m, key)
            save(key + ".json", row)
            k = Grid(n, nu).k.astype(int)
            padded = np.zeros((3, 32, 32, 32), complex)
            padded[(slice(None), *k)] = u
            samples.append(padded)
            first = next((x for x in row["turns"] if x > 1e-9), None)
            results[key] = dict(
                X=row["X"],
                turn=first,
                events=row["events"],
                error=row["ledger"]["simpson"]["residual"],
            )
            print(key, first, row["X"], flush=True)
        for tag, a, b in zip(["half", "space"], samples, samples[1:]):
            l = 1 + Grid(32, nu).l
            results[name + "_" + tag]["H2"] = np.linalg.norm(
                (a - b) * l
            ) / np.linalg.norm(b * l)
    save("runs.json", results)
