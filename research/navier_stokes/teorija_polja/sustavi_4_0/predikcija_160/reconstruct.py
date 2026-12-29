"""Reconstruct the projected archive from rank-one second tensors and selected third entries."""

from flow import *
from scipy.ndimage import label


def full(a):
    K = a.shape[-1] - 1
    rev = (-np.arange(2 * K + 1)) % (2 * K + 1)
    return np.concatenate([a, a[:, rev][:, :, rev][:, :, :, K:0:-1].conj()], axis=3)


def tensors(u):
    # T_ij=u_i conjugate(u_j). One pivot column recovers a vector up to unit phase.
    i = np.argmax(abs(u), axis=0)
    z = np.take_along_axis(u, i[None, ...], axis=0)[0]
    assert np.min(abs(z)) > 0
    a = u * z.conj() / abs(z)
    K = u.shape[-1] // 2
    bis = []
    for axis in range(3):
        q = tuple(int(j == axis) for j in range(3))
        b = np.roll(z, 1, axis) * z[q] * z.conj()
        # parent at -K-1 falls outside. The zero parent only repeats an anchor.
        sl = [slice(None)] * 3
        sl[axis] = -K
        b[tuple(sl)] = 0
        bis.append(b)
    return a, bis, z[0, 0, 0] / abs(z[0, 0, 0])


def solve(a, bis, mean):
    # Build three axes successively. Anchors set to phase 1 by translation.
    m = a.shape[-1]
    K = m // 2
    g = np.zeros((m, m, m), complex)
    g[(0,) * 3] = mean
    minbis = np.inf
    ntr = 0
    for j in range(3):
        head = [slice(None)] * j
        tail = [0] * (2 - j)
        for sign in (-1, 1):
            for i in range(1, K + 1):
                child = tuple(head + [sign * i] + tail)
                par = tuple(head + [sign * (i - 1)] + tail)
                z = bis[j][child if sign > 0 else par]
                h = z.conj() if sign > 0 else z
                h = h / abs(h)
                rec = g[par] * h
                if i == 1:
                    # Do not use any third coefficient to set an anchor.
                    vals = abs(np.atleast_1d(z)).ravel()[1:]
                    g[child] = rec
                    g[tuple([0] * j + [sign * i] + tail)] = 1
                else:
                    vals = abs(np.atleast_1d(z)).ravel()
                    g[child] = rec
                if len(vals):
                    minbis = min(minbis, vals.min())
                    ntr += len(vals)
    assert ntr == m**3 - 7 and np.all(abs(abs(g) - 1) < 1e-12)
    return a * g, minbis, ntr


def test(u):
    K = u.shape[-1] // 2
    a, bis, mean = tensors(u)
    reconstructed, minimum, n = solve(a, bis, mean)
    k = fft.fftfreq(2 * K + 1, 1 / (2 * K + 1)).round()
    gauge = 1
    for j in range(3):
        x = u[(slice(None),) + tuple(int(j == l) for l in range(3))]
        theta = np.angle(x[np.argmax(abs(x))])
        shape = [1, 1, 1]
        shape[j] = -1
        gauge = gauge * np.exp(-1j * theta * k.reshape(shape))
    err = np.linalg.norm(reconstructed - u * gauge) / np.linalg.norm(u)
    assert err < 1e-12
    amp = np.linalg.norm(fft.fftshift(u, axes=AX), axis=0)
    amp[K, K, K] = 0.0
    q = sum(
        k.reshape([len(k) if j == l else 1 for j in range(3)]) ** 2 for l in range(3)
    )
    Z = fft.fftshift(q) * amp**2
    tests = []
    for eps in (0.0, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4):
        occupied = amp > eps
        labels, _ = label(occupied)
        roots = (
            [labels[K + j, K, K] for j in [-1, 1]]
            + [labels[K, K + j, K] for j in [-1, 1]]
            + [labels[K, K, K + j] for j in [-1, 1]]
        )
        if eps == 0:
            assert min(roots) > 0 and len(set(roots)) == 1
        complete = bool(min(roots) > 0)
        conn = np.isin(labels, roots) & occupied
        tests.append(
            dict(
                eps=eps,
                occupied=occupied.sum(),
                anchors=complete,
                components=len(set(roots)) if complete else None,
                connected=conn.sum() if complete else None,
                Z_fraction=Z[conn].sum() / Z.sum() if complete else None,
            )
        )
    return dict(
        min_nonzero=float(amp[amp > 0].min()),
        n_third_used=n,
        min_entry=minimum,
        relative_l2=err,
        thresholds=tests,
    )


if __name__ == "__main__":
    data = {}
    for tag in TAGS:
        data[tag] = test(full(np.load(CACHE / f"u{tag}.npy")))
        print(tag, data[tag]["relative_l2"], flush=True)
    save("reconstruction.json", data)
