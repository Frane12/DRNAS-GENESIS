"""Read-only, SHA-pinned terminal high/self-source diagnostic; not NS evolution.

Independent NEMESIS computation for the three original first-doubling lanes.
All norms are periodic volume means. The high cutoff is a wave-number, not
a threshold in physical |G(x)|. This does not certify continuous quadrature.
"""
import numpy as np
import zipfile
import io
import hashlib
import subprocess
import json
from scipy import fft

PINS = {
    "N320-primary": "0607aac186e4c5ca20ace438048ebd4ce31320508b5e7c18b55f995fe3578c06",
    "N320-half": "880b7dd0be2a23fc135222a8d24ea85ebbe991f794ea0cc956d83fc7085fa31d",
    "N352-spatial": "74260996bd7ef00491fcb5689001322aee621be390e6e3af6a55bb944eadec05",
}
TERMINAL_PINS = {
    "N320-primary": "41e3d1897b08c4e1ef0f8736c7dede19d0412d2fb554c42063a940369245d4ba",
    "N320-half": "03048de87f97b35cfe3969cbea5fede6c816c10cef8721879e36abe2587007a2",
    "N352-spatial": "cd1c250f8677812227efec2043894126590644514414a73a0ba085dd8e8ead61",
}
BASE = "https://github.com/Frane12/DRNAS-GENESIS/releases/download/drnas-accepted-first-doubling-52281715495/refined-first-doubling-"

def main():
    out = {}
    for lane, pin in PINS.items():
        raw = subprocess.check_output(["curl", "-fsSL", "--max-time", "90", BASE + lane + ".zip"])
        digest = hashlib.sha256(raw).hexdigest()
        assert digest == pin
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            with np.load(io.BytesIO(z.read("terminal.npz")), allow_pickle=False) as a:
                u, kf = a["u"], a["k"]
                cut, nu = int(a["cut"]), float(a["nu"])
                fsha = hashlib.sha256(np.ascontiguousarray(u).view(np.uint8)).hexdigest()
                assert fsha == str(a["sha"]) == TERMINAL_PINS[lane]
        del raw
        ds = (3, 4, 2)
        shape = tuple(2 * fft.next_fast_len((3 * cut + 1 + 2*d - 1) // (2*d)) for d in ds)
        assert all(d*n > 3*cut for d, n in zip(ds, shape))
        f = [np.rint(d * fn(n, 1/n)) for d, fn, n in zip(ds, (fft.fftfreq, fft.fftfreq, fft.rfftfreq), shape)]
        k = np.meshgrid(*f, indexing="ij", sparse=True)
        l = sum(x*x for x in k)
        idx = tuple((kf[:, j] // d) % shape[j] for j, d in enumerate(ds))
        w = np.full(l.shape[-1], 2.)
        w[0] = w[-1] = 1.
        a0 = np.zeros((3, *l.shape), complex)
        a0[(slice(None), *idx)] = u

        def inv(a):
            return fft.irfftn(a, s=shape, axes=(-3, -2, -1), norm="forward", workers=2)

        def calc(a):
            D = nu * float((abs(a)**2 * w * l*l).sum())
            q = inv(a)
            A = np.stack([inv(1j*ki*a) for ki in k], axis=1)
            G = np.einsum("ij...,j...->i...", A, q, optimize=False)
            P = -float((inv(l*a)*G).sum(axis=0).mean())
            return D, P, G

        D0, P0, G = calc(a0)
        M = float((abs(a0)**2*w*l).sum())
        Z0 = 1348.250064
        rows = []
        for K0 in [4, 8, 16, 32]:
            K = K0*(M/Z0)**.4
            v = a0*(l >= K*K)
            Dv, Pv, _ = calc(v)
            Prec = -float((inv(l*v)*G).sum(axis=0).mean())
            rows.append(dict(K0=K0, K=K, Pv=Pv, Dv=Dv, Prec=Prec,
                             selfnet=Pv-Dv, recnet=Prec-Dv, Yrec=2*(Prec-Dv)))
        out[lane] = dict(zip_sha=digest, terminal_sha=fsha, M=M, native_cut=cut,
                         shape=shape, D0=D0, P0=P0, rows=rows)
    print(json.dumps(out, indent=2))

if __name__ == "__main__":
    main()
