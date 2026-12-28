"""Periodic volume means. Input is a normalized forward rFFT, components first."""

import numpy as np
from scipy import fft

FACTORS = (0.25, 0.5, 1.0, 2.0, 4.0)
axes = (-3, -2, -1)


def dot(a, b):
    return np.einsum("i...,i...->...", a, b)


def norm(a):
    return np.sqrt(dot(a, a))


class Mesh:
    def __init__(self, shape, spacing=(1, 1, 1), workers=1):
        self.shape = shape
        self.workers = workers
        freq = [
            np.rint(fn(n, 1 / n)) * d
            for fn, n, d in zip(
                (fft.fftfreq, fft.fftfreq, fft.rfftfreq), shape, spacing
            )
        ]
        # Use the real collocation derivative on Nyquist planes.
        for n, k in zip(shape, freq):
            if n % 2 == 0:
                k[n // 2] = 0
        self.k = np.meshgrid(*freq, indexing="ij", sparse=True)
        self.l = sum(k * k for k in self.k)
        self.inv_l = np.divide(1.0, self.l, out=np.zeros_like(self.l), where=self.l > 0)

    def fr(self, a):
        return fft.rfftn(a, axes=axes, norm="forward", workers=self.workers)

    def inv(self, a):
        return fft.irfftn(
            a, s=self.shape, axes=axes, norm="forward", workers=self.workers
        )

    def q(self, a):
        h = sum(k * x for k, x in zip(self.k, a)) * self.inv_l
        return np.stack([k * h for k in self.k])

    def evaluate(self, uh, nu, refs=None, factors=FACTORS, adaptive_u0=None):
        u = self.inv(uh)
        # A stored by columns
        A = [self.inv(1j * k * uh) for k in self.k]
        a2 = sum(dot(a, a) for a in A)
        s = norm(u)
        G = sum(a * v for a, v in zip(A, u))
        g = norm(G)
        Z = a2.mean()
        if refs is None:
            refs = (np.sqrt(np.mean(g * g)), np.sqrt(np.mean(s * s)), Z)
        b, h0, z0 = refs
        assert min(b, h0, z0, nu) > 0
        e = np.divide(G, g, out=np.zeros_like(G), where=g > 0)
        log = np.log1p(g / b)
        f = np.divide(log, g, out=np.full_like(g, 1 / b), where=g > 0)
        r = 1 / (b + g)
        gh = self.fr(G)
        rad = ang = 0.0
        b2 = np.zeros_like(g)
        Bu = np.zeros_like(G)
        Btu = np.zeros_like(G)
        V_B = np.zeros_like(g)
        V = []
        for j, k in enumerate(self.k):
            dg = self.inv(1j * k * gh)
            gr = dot(e, dg)
            rad += nu * np.mean(r * gr * gr)
            ang += nu * np.mean(f * (dot(dg, dg) - gr * gr))
            B = f * dg + ((r - f) * gr) * e
            b2 += dot(B, B)
            Bu += B * u[j]
            Btu[j] = dot(B, u)
            v = 2 * nu * sum(a * a[j] for a in A)
            V_B += dot(v, B)
            V.append(v)
        del A, dg, B, e, f, r
        q = self.inv(self.q(gh))
        full = -dot(q, Bu) + dot(G - q, Btu)
        flux = (full + V_B).mean()
        out = {
            "Z": Z,
            "U": np.mean(s * s),
            "Phi": np.mean((g + b) * log - g),
            "rad": rad,
            "ang": ang,
            "Jrate": flux - ang,
            "flux": flux,
        }
        del gh, q

        def donor(F):
            low = G * np.minimum(1, F / np.maximum(g, F))
            Q = self.inv(self.q(self.fr(low)))
            H = low - Q
            return -dot(Q, Bu) + dot(H, Btu), Q, H

        z = 1 + Z / z0
        split = {}
        for m in factors:
            if adaptive_u0 is None:
                scale = m
                F1, F2 = scale * b * z**0.2, scale * b * z**0.5
                Hc = scale * h0 * z**0.375
            else:
                scale = m * (adaptive_u0 / out["U"]) ** 0.25
                F1 = scale * b * z**0.5 / (1 + np.log(z) / 6)
                F2 = scale * b * z**1.5
                Hc = scale * h0 * z**0.5 / (1 + np.log(z) / 8)
            small = a2 <= scale * scale * z0
            bounded = b2 <= scale * scale * z0 / h0**2
            slow = s <= Hc
            pt1, Q, H = donor(F1)
            low = pt1 + V_B * small
            # One combined tensor square, including the cross terms.
            price = 0.0
            for j in range(3):
                L = u * H[j] - Q * u[j] + V[j] * small
                price += dot(L, L).mean() / (nu * b)
            del Q, H, L
            pt2 = donor(F2)[0]
            mid = bounded * (V_B * (~small) + np.where(slow, full - pt1, pt2 - pt1))
            high = np.where(
                bounded, np.where(slow, 0.0, full - pt2), full - pt1 + V_B * (~small)
            )
            rate = high.mean() - 0.75 * ang
            split[str(m)] = {
                "rate": rate,
                "low": low.mean(),
                "mid": mid.mean(),
                "abs_mid": np.mean(abs(mid)),
                "young": price,
                "signed_cost": low.mean() + mid.mean() - 0.25 * (rad + ang),
                "split_error": flux - (low.mean() + mid.mean() + high.mean()),
            }
        return refs, out, split
