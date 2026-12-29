"""Fourier polynomials, normalised rFFT, component first, x y z axes."""

import csv, io, json, os, hashlib, zipfile
from pathlib import Path
import numpy as np
from scipy import fft

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1] / "evidence/NS-LOW-BAND-DEBIT01/morning-drnas"
OUT = HERE / "results"
CACHE = Path(os.environ["WORK"])
CACHE.mkdir(exist_ok=True, parents=True)
ASSET = next(
    x
    for x in json.loads(
        (BASE / "MOBILE-MIX-ENERGY-PANEL/verified_assets.json").read_text()
    )
    if "160x3" in x["name"]
)
ZIP = CACHE / "mix.zip"
NU = 0.004
N = 160
AX = (-3, -2, -1)
TAGS = (1, 375, 573, 574, 1980)


def save(file, obj):
    (OUT / file).write_text(
        json.dumps(obj, indent=2, allow_nan=False, default=lambda v: v.item()) + "\n"
    )


def archive():
    with ZIP.open("rb") as f:
        assert hashlib.file_digest(f, "sha256").hexdigest() == ASSET["sha256"]
    return zipfile.ZipFile(ZIP)


def history(z):
    rows = list(csv.DictReader(io.StringIO(z.read("history.csv").decode())))
    assert len(rows) == 1981 and all(
        float(x["k"]) == i and float(x["nu"]) == NU for i, x in enumerate(rows)
    )
    return rows


def freq(n):
    k = fft.fftfreq(n, 1 / n).round()
    return k[:, None, None], k[None, :, None], np.arange(n // 2 + 1)[None, None, :]


def crop(a, K):
    n = a.shape[-2]
    assert n > 2 * K
    ix = np.r_[0 : K + 1, n - K : n]
    return a[..., ix[:, None], ix, : K + 1]


def pad(a, n):
    K = a.shape[-1] - 1
    assert a.shape[-2] == 2 * K + 1 and n > 2 * K
    ix = np.r_[0 : K + 1, n - K : n]
    b = np.zeros((*a.shape[:-3], n, n, n // 2 + 1), complex)
    b[..., ix[:, None], ix, : K + 1] = a
    return b


def dot(a, b):
    return sum(a[i] * b[i] for i in range(3))


def cross(a, b):
    return np.stack([a[j] * b[l] - a[l] * b[j] for j, l in [(1, 2), (2, 0), (0, 1)]])


def curl(a, k):
    return 1j * cross(k, a)


def project(a, k):
    q = dot(k, k)
    s = dot(k, a) / np.where(q > 0, q, 1)
    for i in range(3):
        a[i] -= k[i] * s
    return a


def inner(a, b, q=1):
    p = sum((x.conj() * y).real for x, y in zip(a, b)) * q
    return float(np.sum(p) + np.sum(p[..., 1:]))


def norm(a, q=1):
    return np.sqrt(inner(a, a, q))


def fw(v):
    return fft.rfftn(v, axes=AX, norm="forward", workers=3)


def inv(a, n):
    return fft.irfftn(
        pad(a, n), s=(n, n, n), axes=AX, norm="forward", workers=3, overwrite_x=True
    )


def rot(a, n):
    k = freq(a.shape[-2])
    return cross(inv(a, n), inv(curl(a, k), n))


def rhs(a, n, nu=NU):
    K = a.shape[-1] - 1
    assert n > 3 * K
    k = freq(2 * K + 1)
    return project(crop(fw(rot(a, n)), K), k) - nu * dot(k, k) * a


def read(z, tag, K=52):
    name = "state.f32" if tag == 1980 else f"lab/field_{tag}.f32"
    raw = np.frombuffer(z.read(name), "<f4").reshape((4, N, N, N))[:3]
    b = fw(raw.transpose(0, 3, 2, 1).astype(float))
    a = crop(b, K)
    k = freq(2 * K + 1)
    h = np.pi / N
    discrete = lambda k: sum((np.sin(x * h) / h) ** 2 for x in k)
    q = discrete(k)
    full = discrete(freq(N))
    # Correct multiplicity of the z-Nyquist plane in the raw even transform.
    b[..., -1] /= np.sqrt(2)
    losses = [1 - inner(a, a, q**j) / inner(b, b, full**j) for j in range(3)]
    before = inner(a, a)
    for i in range(3):
        a[i] *= np.exp(-1j * h * k[i])
    project(a, k)
    assert np.max(abs(dot(k, a))) < 1e-14
    return a, dict(
        field=name,
        sha256=hashlib.sha256(z.read(name)).hexdigest(),
        mac_lost=losses,
        longitudinal=1 - inner(a, a) / before,
    )


if __name__ == "__main__":
    with archive() as z:
        hist = history(z)
        meta = {}
        for tag in TAGS:
            a, r = read(z, tag)
            r.update(
                t=float(hist[tag]["t"]), MAC_half_Z=float(hist[tag]["enstrophy_mean"])
            )
            np.save(CACHE / f"u{tag}", a)
            meta[tag] = r
        save(
            "source.json",
            dict(
                source=ASSET,
                nu=NU,
                K=52,
                states=meta,
                h=meta[574]["t"] - meta[573]["t"],
            ),
        )
