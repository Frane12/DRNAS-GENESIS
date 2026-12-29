"""Independent DFT replay for the exact K=52 interpolation of MAC snapshot 573.
The enclosure uses deterministic normwise bounds in ROUNDING.md.
"""

from flow import *
from roots import roots, gauss
from defect import evaluate, collocation
import ctypes
import sys

K = 80
n = 324
h = json.loads((OUT / "source.json").read_text())["h"]
lib = ctypes.CDLL(str(CACHE / "dft.so"))
lib.transform.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_int]


def dft(x):
    assert (
        x.dtype == np.complex128 and x.flags.c_contiguous and x.shape == (len(x),) * 3
    )
    r = roots(len(x))
    status = lib.transform(x.ctypes.data, r.ctypes.data, len(x))
    if status != 0:
        raise RuntimeError("transform failed")
    return x


def forward(a):
    x = np.array(a, dtype=complex, order="C")
    dft(x)
    np.conj(x, out=x)
    x /= len(x) ** 3
    return x


def inverse(a):
    L = len(a) // 2
    b = pad(a, n)
    x = np.zeros((n, n, n), complex)
    x[:, :, : L + 1] = b[:, :, : L + 1]
    ids = (-np.arange(n)) % n
    x[:, :, -L:] = b[ids[:, None], ids, L:0:-1].conj()
    return dft(x).real.copy()


def vec(u):
    return [inverse(x) for x in u]


def product(a, b):
    return np.array(
        [
            crop(forward(a[i] * b[j] - a[j] * b[i]), 2 * K)
            for i, j in [(1, 2), (2, 0), (0, 1)]
        ]
    )


def maximum(u):
    return float(np.sqrt(np.max(sum(x * x for x in u))))


def digest(a):
    return hashlib.sha256(np.ascontiguousarray(a).view(np.uint8)).hexdigest()


def initial():
    with archive() as z:
        a = np.frombuffer(z.read("lab/field_573.f32"), "<f4").reshape((4, N, N, N))[:3]
        a = a.transpose(0, 3, 2, 1).astype(float)
    assert np.mean(dot(a, a)) < 0.95
    v = np.array([crop(forward(x), 52) for x in a])
    k = freq(105)
    for i in range(3):
        v[i] *= roots(320)[(-k[i].astype(int)) % 320]
    return pad(project(v, k), 2 * K + 1)


def sym(u, k):
    a = u.copy()
    i = (-np.arange(len(u[0]))) % len(u[0])
    a[:, :, :, 0] = (a[:, :, :, 0] + a[:, i[:, None], i, 0].conj()) / 2
    return project(a, k)


def prepare():
    k = freq(2 * K + 1)
    c = [initial()]
    for i in range(1, 4):
        base = np.load(CACHE / f"coeff{i}.npy")
        assert norm(base) < 0.01
        c.append(sym(base, k))
    data = dict(
        h=h,
        inputs=[digest(np.load(CACHE / f"coeff{i}.npy")) for i in range(1, 4)],
        initial_deviation=norm(c[0] - pad(np.load(CACHE / "u573.npy"), 2 * K + 1)),
        norms=[norm(z) for z in c],
    )
    assert data["initial_deviation"] < 1.0e-13
    assert data["norms"][0] < 1 and max(data["norms"][1:]) < 0.1
    return c, data


def sample(c, t):
    v, vs = evaluate(c, t)
    k = freq(2 * K + 1)
    l = dot(k, k)
    k2 = freq(4 * K + 1)
    l2 = dot(k2, k2)
    U = vec(v)
    W = vec(curl(v, k))
    y = product(U, W)
    r = project(y, k2)
    o = dict(
        x=t,
        U=maximum(U),
        W=maximum(W),
        norm=norm(v),
        D1=norm(v, l),
        D2=norm(v, l * l),
        Ds=norm(vs),
    )
    if t == 0:
        o["N"] = norm(r)
        o["Y"] = 2 * inner(v, crop(r, K) - NU * l * v, l)
        return o
    if t == 1:
        L = vec(l * v)
        o["L"] = maximum(L)
        g = l2 * r
        g += product(W, L)
        g += curl(product(L, U), k2)
        o["DP"] = norm(project(g, k2))
        del g, L
        o["D4"] = norm(v, l**4)
        o["Y"] = 2 * inner(v, crop(r, K) - NU * l * v, l)
        o["N"] = norm(r)
    else:
        r -= pad(vs / h + NU * l * v, 4 * K + 1)
        o["R0"] = norm(r)
        o["R3"] = norm(r, l2**3)
    print(o, flush=True)
    return o


def constants(c):
    k = freq(2 * K + 1)
    q = np.sqrt(dot(k, k))
    val = np.zeros((4, 4))
    for j, u in enumerate(c):
        amp = np.sqrt(sum(x.real * x.real + x.imag * x.imag for x in u))
        amp[..., 1:] *= 2
        for i in range(4):
            weight = amp
            for _ in range(i + 1):
                weight = weight * q
            val[j, i] = np.sum(weight)
    physical = np.zeros((n, n, n))
    for x in k:
        for v in c[0]:
            physical += inverse((1j * x) * v) ** 2
    return val.tolist(), float(np.sqrt(physical.max()))


def main():
    if "cached" not in sys.argv:
        for i, a in enumerate(collocation(K, 250, h)):
            np.save(CACHE / f"coeff{i}", a)
    c, data = prepare()
    print(data, flush=True)
    data["initial"] = sample(c, 0.0)
    data["residual"] = []
    for t, w in gauss():
        data["residual"].append(dict(w_upper_e10=w, **sample(c, t)))
        (CACHE / "progress.json").write_text(json.dumps(data))
    data["endpoint"] = sample(c, 1.0)
    data["coefficients"], data["sample_max"] = constants(c)
    print(data["coefficients"], data["sample_max"])
    save("validated_inputs.json", data)


if __name__ == "__main__":
    main()
