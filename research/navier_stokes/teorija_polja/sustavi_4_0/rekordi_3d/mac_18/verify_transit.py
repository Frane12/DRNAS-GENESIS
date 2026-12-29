"""Independent MAC18 audit. Python >= 3.10, NumPy >= 2.0. Run on a full ZIP."""

import csv, io, hashlib, zipfile, json, sys
from pathlib import Path
import numpy as np


def audit(path):
    with zipfile.ZipFile(path) as a:
        if len(set(a.namelist())) != len(a.namelist()):
            raise ValueError("duplicate paths")

        def table(name):
            return list(csv.DictReader(io.StringIO(a.read(name + ".csv").decode())))

        def data(name):
            return np.genfromtxt(
                io.BytesIO(a.read("lab/" + name + ".csv")),
                names=True,
                delimiter=",",
                ndmin=1,
            )

        def meta(name):
            return dict(
                row.split("=", 1)
                for row in a.read(name).decode().splitlines()
                if "=" in row
            )

        cfg = meta("lab/transit.txt")
        if cfg["fields_included"] != "true":
            raise ValueError("Potreban je Puni ZIP")
        if (
            cfg["format"] != "MAC18"
            or cfg["missed"] != "0"
            or cfg["issue"]
            or meta("lab/status.txt")["status"] != "OK"
        ):
            raise ValueError("Nepotpuna serija ili preskočena snimka")
        nu = float(cfg["nu_fp32"])
        history = table("history")
        n = int(history[0]["N"])
        assert 16 <= n <= 160 and n % 2 == 0 and 0 < nu < 1
        assert all(
            len(r) == 859 and None not in r and None not in r.values() for r in history
        )
        r = data("feedback")
        b = data("band_dynamics").reshape(-1, 7)
        modes = data("donors").reshape(-1, 3)
        T = r["t"]
        h = 2 * np.pi / n
        l0 = len(history)
        assert len(T) == l0 == len(b) == len(modes) == int(cfg["last_k"]) + 1
        eq = np.testing.assert_allclose
        np.testing.assert_array_equal(r["k"], np.arange(l0))
        assert np.all(np.diff(T) > 0) and T[0] == 0
        for array in (b, modes):
            eq(array["k"], np.broadcast_to(r["k"][:, None], array.shape))
            eq(array["t"], np.broadcast_to(T[:, None], array.shape))
        eq(b["band"], np.broadcast_to(np.arange(7), b.shape))
        eq(modes["kx"], 1)
        eq(modes["kz"], 0)
        eq(modes["ky"], np.broadcast_to([0, 2, -2], modes.shape))
        for key, source, factor in [
            ("Z", "enstrophy_mean", 2),
            ("Y", "Y", 2),
            ("Zpp", "Ydot", 2),
            ("t", "t", 1),
        ]:
            eq(
                r[key],
                [factor * float(row[source]) for row in history],
                rtol=2e-8,
                atol=2e-11,
            )
        eq(np.diff(T), r["dt"][1:], atol=1e-14)
        eq(
            r["Y_linear_error"][1:],
            np.diff(r["Y"]) - np.diff(T) * r["Zpp"][:-1],
            atol=1e-12,
        )
        eq(
            r["Z_quad_error"][1:],
            np.diff(r["Z"])
            - np.diff(T) * r["Y"][:-1]
            - 0.5 * np.diff(T) ** 2 * r["Zpp"][:-1],
            atol=1e-12,
        )
        for key, dst in [("N2", "action"), ("R2", "residual_action")]:
            eq(b[key].sum(axis=1), r[key], atol=1e-9)
            eq(
                np.cumsum(0.5 * np.diff(T) * (r[key][:-1] + r[key][1:])),
                r[dst][1:],
                atol=1e-10,
            )
        eq(r["N2"] - r["R2"] - 2 * nu * r["Y"], r["identity_error"], atol=1e-10)
        eq(
            r["action"] - r["residual_action"] - 2 * nu * (r["Z"] - r["Z"][0]),
            r["action_error"],
            atol=1e-10,
        )
        eq(b["Z"].sum(axis=1), r["Z"], atol=1e-7, rtol=4e-5)
        eq(b["E"].sum(axis=1), [float(x["energy_mean"]) for x in history], rtol=2e-5)
        crosses = table("lab/crossings")
        assert len(crosses) == int(float(history[-1]["record_n"]))
        expected = [(0, "initial", 0)]
        for lev, c in enumerate(crosses, 1):
            hi = int(c["k_hi"])
            lo = int(c["k_lo"])
            target = r["Z"][0] * 2**lev
            assert (
                int(c["level"]) == lev
                and lo + 1 == hi
                and max(r["Z"][:hi]) < target <= r["Z"][hi]
            )
            eq(
                [float(c[s]) for s in ("target_Z", "t_lo", "t_hi", "Z_lo", "Z_hi")],
                [target, T[lo], T[hi], r["Z"][lo], r["Z"][hi]],
            )
            assert T[lo] <= float(c["t_linear"]) <= T[hi]
            expected.extend([(lev, "left", lo), (lev, "hit", hi)])
            if hi + 1 < l0:
                expected.append((lev, "post", hi + 1))
        fields = table("lab/record_fields")
        assert [(int(x["level"]), x["role"], int(x["k"])) for x in fields] == expected
        assert int(cfg["fields"]) == len(expected)
        g = np.rint(np.fft.fftfreq(n) * n)
        z, y, x = np.meshgrid(g, g, np.arange(n // 2 + 1), indexing="ij", sparse=True)
        wave = [x, y, z]
        D = [(1.0 - np.exp(-1j * h * q)) / h for q in wave]
        L = sum(abs(q) ** 2 for q in D)
        mult = np.where((x == 0) | (x == n // 2), 1.0, 2.0)
        shell = np.minimum(
            6,
            np.searchsorted(
                [4, 16, 64, 256, 1024, 4096], x * x + y * y + z * z, side="right"
            ),
        )
        axes = (-3, -2, -1)
        rad = x * x + y * y + z * z
        small = [(rad > j * j) & (rad <= (j + 1) ** 2) for j in range(4)]
        lowkeys = ["Zdot_0_1", "Zdot_1_2", "Zdot_2_3", "Zdot_3_4"]

        def fft(v):
            return np.fft.rfftn(v, axes=axes, norm="forward")

        def inv(v):
            return np.fft.irfftn(v, s=(n, n, n), axes=axes, norm="forward")

        def dot(v, w):
            return (v.conj() * w).sum(axis=0)

        def ip(v, w, factor=1):
            return float((mult * factor * dot(v, w).real).sum())

        def band(vals):
            return np.bincount(
                shell.ravel(), weights=(mult * vals).ravel(), minlength=7
            )

        # Reconstruct transport by conservative face fluxes and subtract
        # the divergence defect. Derivative by quadratic polarization.
        def project(u):
            out = np.zeros_like(u)
            for i in range(3):
                for j in range(3):
                    a = u[j] + np.roll(u[j], -1, axis=-1 - i)
                    flux = a * (u[i] + np.roll(u[i], -1, axis=-1 - j))
                    out[i] -= (
                        flux
                        - np.roll(flux, 1, axis=-1 - j)
                        - 2 * u[i] * (a - np.roll(a, 1, axis=-1 - j))
                    )
            v = fft(out / (4 * h))
            p = -sum(q * w for q, w in zip(D, v)) / np.where(L > 0, L, 1.0)
            for i in range(3):
                v[i] += D[i].conj() * p
            return v, p

        def read_field(s):
            name = "lab/" + s["file"]
            nc = 3 if s["role"] == "left" else 4
            assert (
                int(s["components"]) == nc
                and int(s["bytes"]) == a.getinfo(name).file_size == 4 * nc * n**3
            )
            f = a.read(name)
            assert s["status"] == "ok" and hashlib.sha256(f).hexdigest() == s["sha256"]
            return np.frombuffer(f, "<f4").reshape(nc, n, n, n).astype(float)

        def check(s):
            k = int(s["k"])
            raw = read_field(s)
            u = raw[:3]
            U = fft(u)
            eq([float(s["t"]), float(s["Z"])], [T[k], r["Z"][k]])
            N, p = project(u)
            v = N - nu * L * U
            f = inv(v)
            pos, pp = project(u + f)
            neg, pm = project(u - f)
            dN = (pos - neg) / 2
            dp = (pp - pm) / 2
            y2 = 2 * (ip(v, v, L) + ip(U, dN - nu * L * v, L))
            non = inv(N)
            dN0 = (project(u + non)[0] - project(u - non)[0]) / 2
            q4 = 2 * (ip(N, N, L) + ip(U, dN0, L))
            C = dot(U, N)
            Cp = dot(v, N) + dot(U, dN)
            pres = float(np.max(abs(inv(p) - raw[3]))) if len(raw) == 4 else None
            if pres is not None:
                assert pres < 3e-4 * (1 + np.max(abs(raw[3]))), pres
            Z = ip(U, U, L)
            Y = 2 * ip(U, v, L)
            eq(
                [Z, Y, y2, q4, np.sqrt(np.sum(mult * abs(dp) ** 2)), ip(N, N)],
                [r[j][k] for j in ("Z", "Y", "Zpp", "Q4", "dp_rms", "N2")],
                rtol=3e-4,
                atol=3e-5,
            )
            vals = [
                0.5 * dot(U, U).real,
                L * dot(U, U).real,
                C.real,
                Cp.real,
                dot(N, N).real,
                dot(v - nu * L * U, v - nu * L * U).real,
                2 * L * dot(U, v).real,
                L * dot(N, N).real,
            ]
            for j, term in enumerate(
                ("E", "Z", "F", "Fdot", "N2", "R2", "Zdot", "grad_N2")
            ):
                eq(b[term][k], band(vals[j]), rtol=4e-4, atol=3e-5)
            for key, mask in zip(lowkeys, small):
                eq(r[key][k], 2 * ip(U, v, L * mask), atol=2e-5, rtol=3e-4)
            for j, ky in enumerate((0, 2, -2)):
                c = 2 * C[0, ky, 1]
                d = 2 * Cp[0, ky, 1]
                eq(
                    [c.real, c.imag, d.real, d.imag],
                    [modes[t][k, j] for t in ("F", "imag", "Fdot", "imag_dot")],
                    atol=2e-6,
                    rtol=1e-4,
                )
            return dict(
                k=k,
                role=s["role"],
                Z=Z,
                Zpp=y2,
                Q4=q4,
                pressure_max_error=pres,
                F120=2 * C[0, 2, 1].real,
            )

        checked = [check(s) for s in fields]

        # A fresh FP64 SSPRK3 prediction with conservative fluxes. Compare
        # consecutive states on each side of the crossings (not the same RHS).
        def predict(u,dt):
            def euler(v):
                spec=fft(v)
                div=sum(d*w for d,w in zip(D,spec))
                p=-div/np.where(L>0,L,1.)
                for i in range(3): spec[i]+=D[i].conj()*p
                return inv((1-nu*dt*L)*spec+dt*project(v)[0])
            first=euler(u)
            second=.75*u+.25*euler(first)
            return (u+2*euler(second))/3
        replay=[]
        for l,s in zip(fields,fields[1:]):
            k=int(s["k"])
            if int(l["k"])+1!=k:continue
            u0=read_field(l)[:3]
            u1=read_field(s)[:3]
            pred=predict(u0,r["dt"][k])
            error=float(np.linalg.norm(pred-u1)/np.linalg.norm(u1))
            if error>1e-5:raise ValueError(("state replay",k,error))
            replay.append(dict(k=k,relative_L2=error))
        runs = [s for s in fields if s["role"] in ("initial", "hit")]
        work = table("lab/work")
        assert len(work) == 7 * max(0, len(runs) - 2)
        thermo = table("lab/joint")
        assert len(thermo) == 3 * max(0, len(runs) - 2)

        def price(l, r, duration):
            # Forward heat expression, including the zero mode by continuity.
            rate = nu * L
            fac = np.divide(
                2 * rate,
                -np.expm1(-2 * rate * duration),
                out=np.full_like(L, 1 / duration),
                where=rate > 0,
            )
            diff = r - np.exp(-rate * duration) * l
            return mult * (
                fac * dot(diff, diff).real
                - 2 * rate * (dot(r, r).real - dot(l, l).real)
            )

        def endpoint(start_u, mid_u, end_u, h0, h1, action, split, end_k):
            # One derivative at a stored right endpoint. Hold both earlier
            # states fixed. This is a tangent test, not a time extrapolation.
            zm = ip(mid_u, mid_u, L)
            if action <= 0 or zm <= 0:
                return None
            delta = action / (nu * zm)
            rate = nu * L
            adv = project(inv(end_u))[0]
            du = adv - rate * end_u
            R = du - rate * end_u
            Aprime = ip(R, R)
            eq(Aprime, r["R2"][end_k], atol=2e-6, rtol=3e-4)

            def terminal(u, duration):
                p = np.exp(-duration * rate)
                w = np.divide(2 * rate, -np.expm1(-2 * duration * rate),
                              out=np.full_like(rate, 1 / duration), where=rate > 0)
                return -p * w * (u - p * end_u)

            rs = terminal(start_u, h0 + h1)
            rm = terminal(mid_u, h1)
            d = rm - rs
            deriv = mult * (dot(R - rs, R - rs) - dot(R - rm, R - rm)).real
            # Polarization distinguishes the mixed quadratic part without
            # assigning a direction to its two ordered contributions.
            ll = project(inv(end_u * (rad <= 16)))[0]
            hh = project(inv(end_u * (rad > 16)))[0]
            mixed = (adv - project(inv(end_u * np.where(rad <= 16, 1, -1)))[0]) / 2
            eq(ll + hh + mixed, adv, atol=1e-10)
            terms = {
                "LL": 2 * mult * dot(ll, d).real,
                "LH_plus_HL": 2 * mult * dot(mixed, d).real,
                "HH": 2 * mult * dot(hh, d).real,
                "visc": -4 * rate * mult * dot(end_u, d).real,
                "reference": mult * (dot(rs, rs) - dot(rm, rm)).real,
            }
            eq(sum(terms.values()), deriv, atol=1e-10)
            eps = min(1e-5, h1 * 1e-4, 1e-4 * action / max(1e-30, Aprime))

            def shifted(dt):
                y = end_u + dt * du
                return price(mid_u, y, h1 + dt) - price(start_u, y, h0 + h1 + dt)

            fd = (shifted(eps) - shifted(-eps)) / (2 * eps)
            mass = mult * dot(mid_u, mid_u).real

            def normalized(volume):
                z = zm * volume

                def calc(dt):
                    dur = h1 + dt
                    delta_t = (action + dt * Aprime) / (nu * zm)
                    cut = z / nu**2 * (delta_t / (z**2 * dur / nu**3)**3)**0.2
                    filt = volume * mass * np.minimum(1, rad / cut**2)
                    D2 = filt.sum()
                    return cut, D2, filt[rad < cut**2].sum() / D2, delta_t * D2 / (nu * z * dur)

                cut, D2, frac, X2 = calc(0)
                plus, minus = calc(eps), calc(-eps)
                xfd = (plus[3] - minus[3]) / (2 * eps)
                # A torus atom may have crossed the moving threshold.
                low, high = sorted((plus[0]**2, minus[0]**2))
                smooth = not np.any((rad >= low) & (rad <= high))
                dx = X2 * ((1 - .4 * frac) * Aprime / action + (1.2 * frac - 1) / h1)
                if smooth:
                    eq(dx, xfd, atol=2e-6 * max(1, X2), rtol=1e-5)
                return dict(Lambda=cut, D2=D2, X2=X2, low_fraction=frac,
                            X2prime=dx if smooth else None, X2prime_fd=xfd)

            norms = dict(mean=normalized(1), integral=normalized((2 * np.pi)**3))
            full = norms["integral"]
            bands = {}
            for name, mask in [("all", rad >= 0), ("1_8", (rad > 1) & (rad <= 64)),
                               ("2_8", (rad > 4) & (rad <= 64)), ("4_8", (rad > 16) & (rad <= 64)),
                               ("8_16", (rad > 64) & (rad <= 256)), ("above_16", rad > 256)]:
                jp = deriv[mask].sum()
                jfd = fd[mask].sum()
                eq(jp, jfd, atol=1e-7, rtol=1e-5)
                J = split[mask].sum()
                rho = J / action
                drho = (jp - rho * Aprime) / action
                prod = rho * full["X2"]
                eq(prod, J * full["D2"] / ((nu * zm)**2 * (2 * np.pi)**3 * h1), atol=1e-8)
                dp = None if full["X2prime"] is None else drho * full["X2"] + rho * full["X2prime"]
                bands[name] = dict(J=J, Jprime=jp, Jprime_fd=jfd, rho=rho, rhoprime=drho,
                                   product=prod, product_prime=dp,
                                   sources={k: v[mask].sum() for k, v in terms.items()})
            return dict(k=end_k, delta=delta, A_prime=Aprime, norms=norms, bands=bands)


        endpoints = []
        stages = []
        triples = []
        joint = []
        A = None
        U = fft(read_field(runs[0])[:3])
        for j, s in enumerate(runs[1:], 1):
            M = fft(read_field(s)[:3])
            left = int(runs[j - 1]["k"])
            right = int(s["k"])
            H = T[right] - T[left]
            heat = np.exp(-nu * H * L) * U
            fresh = M - heat
            inherit = ip(heat, heat, L)
            renew = ip(fresh, fresh, L)
            cross = 2 * ip(heat, fresh, L)
            eq(inherit + renew + cross, ip(M, M, L), atol=1e-10)
            o = np.sum(mult * abs(dot(U, M))) / np.sqrt(ip(U, U) * ip(M, M))
            angle = np.arccos(np.clip(o, 0, 1))
            arc = (
                nu * (ip(M, M, L) - ip(U, U, L))
                + (
                    ip(M, M) * angle**2
                    + 2 * (np.sqrt(ip(U, U)) - np.sqrt(ip(M, M))) ** 2
                )
                / H
            )
            stages.append(
                dict(
                    inherited=inherit,
                    renewal=renew,
                    interference=cross,
                    angle_lower=angle,
                    action_arc_expression=arc,
                    action=r["action"][right] - r["action"][left],
                )
            )
            if A is not None:
                start = int(runs[j - 2]["k"])
                dt = T[left] - T[start]
                sl = slice(start, right + 1)
                t = T[sl]
                tent = np.minimum((t - t[0]) / dt, (t[-1] - t) / H)
                C = price(A, M, dt + H)
                split = price(A, U, dt) + price(U, M, H) - C
                act = np.trapezoid(r["R2"][sl], t)
                endpoints.append(endpoint(A, U, M, dt, H, act, split, right))
                vs = np.array(
                    [np.trapezoid(np.maximum(0, -r[key][sl]), t) for key in lowkeys]
                )
                cs = np.array([C[mask].sum() for mask in small])
                for i, lo in enumerate((1, 2, 4)):
                    J_M = split[(rad > lo**2) & (rad <= 64)].sum()
                    extra = np.maximum(0, 2 * nu * vs[:lo] - cs[:lo]).sum()
                    lhs = C.sum() + J_M + extra
                    q = thermo[(j - 2) * 3 + i]
                    eq(
                        [
                            float(q[key])
                            for key in (
                                "level",
                                "t_a",
                                "t_x",
                                "t_b",
                                "M_lo_exclusive",
                                "M_hi_inclusive",
                                "A_R",
                                "C",
                                "excess",
                                "J_M",
                                "lhs",
                                "gap",
                            )
                        ],
                        [
                            j,
                            t[0],
                            T[left],
                            t[-1],
                            lo,
                            8,
                            act,
                            C.sum(),
                            extra,
                            J_M,
                            lhs,
                            act - lhs,
                        ],
                        atol=2e-7,
                        rtol=5e-6,
                    )
                    eq([float(q["V" + str(k + 1)]) for k in range(4)], vs, atol=1e-10)
                    eq(
                        [float(q["C" + str(k + 1)]) for k in range(4)],
                        cs,
                        atol=2e-7,
                        rtol=5e-6,
                    )
                    if act > 0:
                        eq(float(q["rho"]), J_M / act, atol=2e-7, rtol=5e-6)
                    joint.append(
                        dict(
                            level=j,
                            lo_exclusive=lo,
                            hi_inclusive=8,
                            A_R=act,
                            C=C.sum(),
                            excess=extra,
                            J_M=J_M,
                            lhs=lhs,
                            gap=act - lhs,
                            rho=J_M / act if act > 0 else None,
                        )
                    )
                for m in range(7):
                    mask = shell == m
                    J = ip(U, (U - A) / dt - (M - U) / H, mask)
                    q = 0.5 * (ip(U - A, U - A, mask) / dt + ip(M - U, M - U, mask) / H)
                    Z = b["Z"][:, m]
                    mean = lambda i, k: np.trapezoid(Z[i : k + 1], T[i : k + 1]) / (
                        T[k] - T[i]
                    )
                    w = (
                        J
                        - q
                        + nu * (mean(left, right) - mean(start, left))
                        + np.trapezoid(tent * b["R2"][sl, m], t)
                    )
                    wt = np.trapezoid(
                        tent
                        * (
                            2 * nu * b["Zdot"][sl, m]
                            - b["Fdot"][sl, m]
                            + b["R2"][sl, m]
                        ),
                        t,
                    )
                    row = work[7 * (j - 2) + m]
                    assert int(row["level"]) == j and int(row["band"]) == m
                    eq(
                        [w, wt, w - wt],
                        [
                            float(row[key])
                            for key in ("W_three", "W_tangent", "difference")
                        ],
                        atol=2e-9,
                    )
                    triples.append(dict(level=j, band=m, J=J, q=q, W3=w, Wt=wt))
            A, U = U, M
        return dict(
            file=Path(path).name,
            N=n,
            nu=nu,
            scene=history[0]["scene"],
            backend=history[-1]["backend"],
            last_t=T[-1],
            steps=l0 - 1,
            ratio=r["Z"][-1] / r["Z"][0],
            crossing_times=[float(s["t_linear"]) for s in crosses],
            checks=checked,
            one_step=replay,
            stages=stages,
            work=triples,
            joint=joint,
            endpoints=endpoints,
            max_action_error=float(abs(r["action_error"]).max()),
            status="NUMERICAL_ONLY",
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    for path in sys.argv[1:]:
        print(json.dumps(audit(path), indent=2, allow_nan=False))
