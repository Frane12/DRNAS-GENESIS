"""Instantaneous diagnostics only. Inputs are saved, accepted solenoidal Fourier fields."""

from functools import lru_cache

import numpy as np
from scipy import fft

axes = (-3, -2, -1)


def dot(a, b):
    return sum(a[i] * b[i] for i in range(3))


def mul(A, x):
    return np.einsum("ij...,j...->i...", A, x)


def sym(A):
    return 0.5 * (A + A.swapaxes(0, 1))


def curl(A):
    return np.stack((A[2, 1] - A[1, 2], A[0, 2] - A[2, 0], A[1, 0] - A[0, 1]))


def avg(a, b):
    return dot(a, b).mean()


def ft(a):
    return fft.rfftn(a, axes=axes, norm="forward")


def norm(a):
    return np.sqrt(np.mean(a * a))


def grad(k, uh):
    return np.stack([uh * (1j * x) for x in k], axis=1)


@lru_cache(maxsize=6)
def grid(K, m):
    s = np.rint(fft.fftfreq(m) * m)
    k = [np.arange(m // 2 + 1)[None, None, :], s[None, :, None], s[:, None, None]]
    L = dot(k, k)
    keep = np.maximum(np.maximum(abs(k[0]), abs(k[1])), abs(k[2])) <= K
    return k, L, keep


def expand(raw, m, shift):
    K = raw.shape[2] - 1
    k, L, keep = grid(K, m)
    u = np.zeros((3,) + L.shape, complex)
    ii = np.arange(-K, K + 1) % m
    u[:, ii[:, None], ii[None, :], : K + 1] = raw.transpose(3, 0, 1, 2)
    if shift:
        u *= np.exp(2j * np.pi * (0.29 * k[0] + 0.37 * k[1] + 0.43 * k[2]) / m)
    return u


def matrix(raw, fh, n, nu):
    # Ordered advector p, advected q, receiver r on the original 3K<N grid.
    # Pressure pairs do no integrated work on these solenoidal receivers.
    K = raw.shape[2] - 1
    k, L, _ = grid(K, n)
    uh = expand(raw, n, False)
    ii = np.arange(-K, K + 1)
    f = expand(fh[:, ii[:, None], ii[None, :], : K + 1].transpose(1, 2, 3, 0), n, False)

    def inv(v):
        return fft.irfftn(v, axes=axes, s=(n,) * 3, norm="forward")

    nb = np.searchsorted([4, 16, 64, 256, 1024, 4096], 3 * K * K, side="right") + 1
    bid = np.searchsorted([4, 16, 64, 256, 1024, 4096], L, side="right")
    masks = np.stack([bid == i for i in range(nb)])[:, None]
    u0 = uh * masks
    v0 = f * masks
    u = inv(u0)
    v = inv(v0)
    # Output order E transfer, Z production, D' nonlinear part, receiver part of F'.
    tests = np.concatenate((u, inv(u0 * L), inv((2 * nu * L**2) * u0), inv(v0 * L))).reshape(
        4 * nb, -1
    )
    ans = np.zeros((7, 7, 7, 6))
    for q in range(nb):
        g = inv(grad(k, u0[q]))
        h = inv(grad(k, v0[q]))

        def ordered(w, A):
            return -np.einsum("pj...,ij...->pi...", w, A).reshape(nb, -1)

        a = ans[:nb, :nb, q]
        a[:, :, :4] = (tests @ ordered(u, g).T / n**3).reshape(4, nb, nb).transpose(1, 2, 0)
        a[:, :, 4] = tests[nb : 2 * nb] @ ordered(v, g).T / n**3
        a[:, :, 5] = tests[nb : 2 * nb] @ ordered(u, h).T / n**3
    return ans[:nb, :nb, :nb]


def measure(raw, n, nu, *, pad=False, shift=False, ordered=True):
    K = (n - 1) // 3
    assert raw.shape == (2 * K + 1, 2 * K + 1, K + 1, 3)
    m = fft.next_fast_len((6 if pad else 4) * K + 1, real=True)
    k, L, keep = grid(K, m)

    def inv(v):
        return fft.irfftn(v, axes=axes, s=(m,) * 3, norm="forward")

    uh = expand(raw, m, shift)
    u = inv(uh)
    Ah = grad(k, uh)
    A = inv(Ah)
    S = sym(A)
    wh = curl(Ah)
    w = curl(A)
    w2 = dot(w, w)
    adv = mul(A, u)
    ah = ft(adv)
    ph = 1j * dot(k, ah) / np.where(L > 0, L, 1)
    ph[0, 0, 0] = 0
    bh = np.array([1j * kj * ph for kj in k])
    # Full pressure, then retain g explicitly for the truncated evolution.
    N = -ah - bh
    g = -N * (~keep)
    fh = N * keep - nu * L * uh
    hw = np.stack([sum(inv(-ki * kj * ph) * wj for kj, wj in zip(k, w)) for ki in k])
    q = np.einsum("ij...,ji...->...", A, A)
    z = 0.5 * w2.mean()
    sw = mul(S, w)
    F = avg(w, sw)
    Lu = inv(L * uh)
    D = nu * avg(Lu, Lu)
    # A true vector of transverse stretching, without an orientation at a zero.
    alpha = np.divide(dot(w, sw), w2, out=np.zeros_like(w2), where=w2 > 0)
    tau = sw - alpha * w
    hp = dot(w, hw)
    par = alpha * w
    fpar = avg(par, par)
    fperp = avg(tau, tau)
    pparallel = -hp.mean()
    pturn = -avg(tau, hw)
    trans = hw - np.divide(hp, w2, out=np.zeros_like(w2), where=w2 > 0) * w
    out = dict(
        m=m,
        E=0.5 * avg(u, u),
        Z=z,
        F=F,
        D=D,
        Y=F - D,
        Srms=norm(S) * 3,
        ell=np.sqrt(2 * nu * z / D),
        p_rms=norm(inv(ph)),
        pressure_work=-avg(u, inv(bh)),
        acceleration_rms=np.sqrt(3) * norm(inv(bh)),
        residual_rms=np.sqrt(3) * norm(inv(g)),
        div_rms=norm(np.trace(A)),
        poisson_rms=norm(q - inv(L * ph)),
        Fp_parallel=fpar,
        Fp_turn=fperp,
        Fp_pressure=pparallel,
        Fp_pressure_trace=(w2 * q).mean() / 3,
        Fp_pressure_dev=pparallel - (w2 * q).mean() / 3,
        Tp_kinematic=-(alpha * dot(tau, tau)).mean(),
        Tp_pressure=pturn,
        # Norms of the actual pressure Hessian applied to vorticity.
        Hp_w_parallel=np.sqrt(np.mean(np.divide(hp * hp, w2, out=np.zeros_like(w2), where=w2 > 0))),
        Hp_w_transverse=np.sqrt(avg(trans, trans)),
    )
    del trans
    for src, name in [(-nu * L * uh, "nu"), (g, "cut"), (fh, "direct")]:
        M = inv(grad(k, src))
        v = curl(M)
        B = mul(sym(M), w)
        out["Fp_" + name + "_omega"] = 2 * avg(v, sw)
        out["rot_" + name] = 2 * avg(v, tau)
        out["Fp_" + name + "_strain"] = avg(w, B)
        out["Tp_" + name] = avg(tau, B + mul(S, v) - alpha * v)
    out["Fp"] = (
        fpar
        + fperp
        + pparallel
        + sum(out["Fp_" + j + "_" + a] for j in ("nu", "cut") for a in ("omega", "strain"))
    )
    out["orientation"] = 2 * fperp + out["rot_nu"] + out["rot_cut"]
    out["err_Fp"] = out["Fp"] - out["Fp_direct_omega"] - out["Fp_direct_strain"]
    out["Tp"] = sum(out["Tp_" + j] for j in ("kinematic", "pressure", "nu", "cut"))
    out["err_Tp_quad"] = out["Tp"] - out["Tp_direct"]
    # Differentiate D=nu mean |grad omega|^2, keeping deformation of the gradient basis.
    del M, B, v, par, hw, hp, adv, ah, sw, tau, alpha
    Lw = inv(L * wh)
    gradw = inv(grad(k, wh))
    out["Dp_diffusion"] = -2 * nu**2 * avg(Lw, Lw)
    out["Dp_cut"] = 2 * nu * avg(Lw, inv(curl(grad(k, g))))
    out["Dp_strain"] = out["Dp_transport"] = out["Dp_gradS"] = 0.0
    for j in range(3):
        dw = gradw[:, j]
        out["Dp_strain"] += 2 * nu * avg(dw, mul(S, dw))
        out["Dp_transport"] -= 2 * nu * avg(dw, mul(gradw, A[:, j]))
        # d_j S_{ab} w_b = (d_a d_j u_b + d_b d_j u_a)w_b/2
        out["Dp_gradS"] += 2 * nu * avg(dw, mul(sym(inv(Ah * (1j * k[j]))), w))
    out["Dp"] = sum(out["Dp_" + c] for c in ("gradS", "strain", "transport", "diffusion", "cut"))
    out["err_strain_cancel"] = out["Dp_strain"] + out["Fp_nu_omega"]
    out["err_Dp"] = out["Dp"] - 2 * nu * avg(Lu, inv(L * fh))
    out["Yp"] = out["Fp"] - out["Dp"]
    out["Lp"] = (out["Fp"] - F / D * out["Dp"]) / D
    out["err_Z"] = z - out["Srms"] ** 2
    out["err_F"] = F - avg(Lu, inv(N))
    out["err_Y"] = F - D - avg(Lu, inv(fh))
    del S, A, gradw, w, u, Lu, Lw
    if not ordered:
        return out, None
    assert not shift
    b = matrix(raw, fh, n, nu)
    out["err_E_bands"] = abs(b[:, :, :, 0] + b[:, :, :, 0].transpose(2, 1, 0)).max()
    out["err_F_bands"] = b[:, :, :, 1].sum() - F
    out["err_Dp_bands"] = b[:, :, :, 2].sum() + out["Dp_diffusion"] - out["Dp"]
    out["err_Fp_bands"] = b[:, :, :, 3:].sum() - out["Fp"]
    return out, b
