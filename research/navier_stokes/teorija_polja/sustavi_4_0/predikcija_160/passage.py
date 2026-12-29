"""Heat endpoint action, decorrelation and translation-invariant phase costs."""

from flow import *
from scipy.integrate import simpson
from itertools import combinations
from collections import defaultdict


def circuits(k, W, z):
    # A single best (not a sum over overlapping relations) among strong modes.
    ix = np.argsort(-W)[:64]
    ids = [i for i in ix if W[i] > 1e-25 and any(k[i])]
    v = {tuple(k[i]): i for i in ids}
    groups = defaultdict(list)
    best = {3: dict(cost=0.0), 4: dict(cost=0.0)}

    def add(idx, sign):
        if len(set(idx)) < len(idx):
            return
        assert np.all(np.array(sign) @ k[list(idx)] == 0)
        phase = np.array(sign) @ np.angle(z[list(idx)])
        price = 4 * np.sin(phase / 2) ** 2 / np.sum(1 / W[list(idx)])
        if price > best[len(idx)]["cost"]:
            best[len(idx)] = dict(
                cost=price,
                phase=np.angle(np.exp(1j * phase)),
                signs=sign,
                modes=k[list(idx)].tolist(),
            )

    for i, j in combinations(ids, 2):
        s = tuple(k[i] + k[j])
        if s in v:
            add((i, j, v[s]), [1, 1, -1])
        for r, t in groups[s]:
            add((i, j, r, t), [1, 1, -1, -1])
        groups[s].append((i, j))
    return best


def price(k, x, y, h, nu, details=True):
    l = np.sum(k * k, axis=1)
    w = np.where(k[:, 2] == 0, 1.0, 2.0)
    a = nu * l * h
    d = np.exp(-a)
    m = np.divide(2 * a, -np.expm1(-2 * a), where=a > 0, out=np.ones_like(a)) * w / h
    X = np.linalg.norm(x, axis=0)
    Y = np.linalg.norm(y, axis=0)
    z = np.sum(x.conj() * y, axis=0)
    F = y - x * d
    reverse = np.sum(m * np.sum(abs(x - y * d) ** 2, axis=0))
    action = np.sum(m * np.sum(abs(F) ** 2, axis=0))
    Z0 = np.sum(w * l * X**2)
    Z1 = np.sum(w * l * Y**2)
    U0 = np.sum(w * X**2)
    U1 = np.sum(w * Y**2)
    floor = 2 * nu * (Z1 - Z0)
    rad = np.sum(m * (X - d * Y) ** 2)
    pol = 2 * np.sum(m * d * np.maximum(X * Y - abs(z), 0))
    phase = 2 * np.sum(m * d * (abs(z) - z.real))
    assert abs(action - reverse - floor) < 1e-9 * max(action, 1e-8) + 128 * np.finfo(
        float
    ).eps * (action + reverse + abs(floor))
    assert abs(reverse - rad - pol - phase) < 1e-9 * max(action, 1e-8) + 128 * np.finfo(
        float
    ).eps * (action + reverse + abs(floor))
    # Minimum-endpoint-action bridge at half time. U monotone gives a cost on its defect.
    Bmid = np.sqrt(np.sum(w * ((X + Y) / (2 * np.cosh(a / 2))) ** 2))
    mid = 4 / h * max(0.0, np.sqrt(U1) - Bmid) ** 2
    newZ = np.sum(w * l * np.sum(abs(F) ** 2, axis=0))
    oldZ = np.sum(w * l * (d * X) ** 2)
    crossZ = 2 * np.sum(w * l * d * np.sum(x.conj() * F, axis=0).real)
    assert abs(newZ + oldZ + crossZ - Z1) < 1e-8
    costs = (
        circuits(k, m * d * abs(z), z)
        if details
        else {3: dict(cost=0.0), 4: dict(cost=0.0)}
    )
    # Great-circle lower bound after allowing arbitrary spatial translations.
    overlap = np.sum(w * abs(z))
    angle = (
        np.arccos(np.clip(overlap / np.sqrt(U0 * U1), 0.0, 1.0)) if U0 * U1 > 0 else 0.0
    )
    arc = floor / 2 + (U1 * angle**2 + 2 * (np.sqrt(U0) - np.sqrt(U1)) ** 2) / h
    loop = max(c["cost"] for c in costs.values())
    assert loop <= phase + 1e-9
    return dict(
        h=h,
        angle=angle,
        arc=arc,
        stronger=max(arc, floor + rad + pol + loop + mid),
        U0=U0,
        U1=U1,
        Z0=Z0,
        Z1=Z1,
        oldZ=oldZ,
        newZ=newZ,
        crossZ=crossZ,
        action=action,
        floor=floor,
        reverse=reverse,
        radial=rad,
        polarization=pol,
        lab_phase=phase,
        relations=costs,
        midpoint=mid,
        irreducible_lower=floor + rad + pol + loop + mid,
        energy_dissipation=(U0 - U1) / 2,
    )


def doubling(tag, lane):
    path = CACHE / (tag + ".zip")
    assert hashlib.sha256(path.read_bytes()).hexdigest() == lane["zip_sha"]
    data = {}
    rows = lane["samples"]
    with zipfile.ZipFile(path) as z:

        def load(i):
            r = rows[i]
            with np.load(io.BytesIO(z.read(r["file"]))) as ck:
                u = ck["u"]
                k = ck["k"].astype(int)
                assert (
                    hashlib.sha256(np.ascontiguousarray(u).view(np.uint8)).hexdigest()
                    == r["sha"]
                )
                assert float(ck["nu"]) == 1e-8 and float(ck["t"]) == r["t"]
                return k, u

        k, first = load(0)
        t = np.array([p["t"] for p in rows])
        for count in (1, 2, 4, 8, len(rows) - 1):
            # nested sets obtained by successive bisection of the node indices
            if count == 1:
                I = [0, len(rows) - 1]
            elif count == len(rows) - 1:
                I = list(range(len(rows)))
            else:
                I = sorted(set(I + [(a + b) // 2 for a, b in zip(I, I[1:])]))
            prev = first
            out = []
            for a, b in zip(I, I[1:]):
                q, u = load(b)
                assert np.array_equal(q, k)
                out.append(price(k, prev, u, t[b] - t[a], 1e-8))
                prev = u
            data[count] = {
                s: sum(x[s] for x in out)
                for s in [
                    "action",
                    "arc",
                    "stronger",
                    "floor",
                    "radial",
                    "polarization",
                    "lab_phase",
                    "midpoint",
                    "irreducible_lower",
                ]
            }
            data[count]["indices"] = I
            if count == 1 or count == len(rows) - 1:
                data[count]["segments"] = out
        B = [p["B"] for p in rows]
        trap = np.trapezoid(B, x=t)
        simp = simpson(B, x=t)
        values = [x["action"] for x in data.values()]
        assert np.all(np.diff(values) >= -1e-10)
        return dict(simpson=simp, trapezoid=trap, nested=data)


def mobile(x, y, h):
    n = y.shape[1]
    k = freq(n)
    ix = np.stack([m.ravel() for m in np.broadcast_arrays(*k)], axis=1).astype(int)
    return price(ix, pad(x, n).reshape(3, -1), y.reshape(3, -1), h, NU)


if __name__ == "__main__":
    ref = json.loads((HERE.parent / "integracija/results/transition.json").read_text())
    output = {tag: doubling(tag, r) for tag, r in ref.items()}
    save("doubling.json", output)
    times = json.loads((OUT / "source.json").read_text())["states"]
    obs = {}

    def read(i):
        return np.load(CACHE / f"u{i}.npy")

    for a, b in zip(TAGS, TAGS[1:]):
        h = times[str(b)]["t"] - times[str(a)]["t"]
        obs[f"{a}_{b}"] = mobile(read(a), read(b), h)
    h = obs["573_574"]["h"]
    obs["local_96"] = mobile(read(573), np.load(CACHE / "rk96_4.npy"), h)
    save("mobility.json", obs)
