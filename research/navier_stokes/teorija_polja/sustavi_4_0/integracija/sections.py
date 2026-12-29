"""Partial first-passage map on a frozen archive. No interpolation across a gap."""

import hashlib
import sys
import zipfile
from common import OUT, Path, json, np, save
from transition import f


class Sections:
    def __init__(self, path, tag):
        self.data = json.loads((OUT / "transition.json").read_text())[tag]
        self.path = Path(path) / (tag + ".zip")
        self.tag = tag
        if hashlib.sha256(self.path.read_bytes()).hexdigest() != self.data["zip_sha"]:
            raise ValueError("Wrong trajectory")

    def at(self, j):
        if j < 0 or j >= len(self.data["hits"]):
            raise IndexError("Unobserved first hit")
        hit = self.data["hits"][j]
        ref = f.REF[f.LANES[self.tag]][0 if j == 0 else -1]
        assert hit["profile"] == ref["file"] and hit["t"] == ref["t"]
        with zipfile.ZipFile(self.path) as z:
            u, q = f.state(z, ref)
        k = hit["k"]
        # Period 2 pi k. Keep exact integer mode indices for inversion.
        V = u / (f.NU * k)
        w = np.where(q[:, 2] == 0, 1.0, 2.0)
        freq = q / k
        Z = (
            f.NU**2
            * k**4
            * np.sum(w * np.sum(freq**2, axis=1) * np.sum(abs(V) ** 2, axis=0))
        )
        assert abs(Z - ref["Z"]) < 1e-8
        assert np.linalg.norm(f.NU * k * V - u) < 1e-12
        return dict(**hit, tag=self.tag, Z=Z, V=V, q=q, xi=freq, sha=ref["sha"])

    def advance(self, current):
        # The map is defined only for the matching section and the same lane.
        start = self.at(current["index"])
        for key in ("tag", "t", "k", "sigma", "sha", "memory", "profile"):
            if current.get(key) != start.get(key):
                raise ValueError("Changed section")
        for key in ("V", "q", "xi"):
            if not np.array_equal(start[key], current[key]):
                raise ValueError("Changed profile")
        j = current["index"] + 1
        if j >= len(self.data["hits"]):
            return None
        end = self.at(j)
        assert end["index"] == j and end["t"] > start["t"]
        assert (
            end["Z"] >= 2**j * f.Z0
            and self.data["bracket"]["refined_Zleft"] < 2**j * f.Z0
        )
        return end


if __name__ == "__main__":
    data = {}
    for tag in f.LANES:
        obs = Sections(sys.argv[1], tag)
        s = obs.at(0)
        t = obs.advance(s)
        assert obs.advance(t) is None
        try:
            obs.advance(dict(s, V=-s["V"]))
        except ValueError:
            pass
        else:
            raise AssertionError("The sign-flipped input must be rejected")
        rows = []
        for r in obs.data["samples"]:
            # h=(d ell/dt)/(nu k^2), M=Z at sampled growing records
            h = r["Zp"] / r["M"] / (f.NU * r["k"] ** 2)
            d = f.NU**3 * r["P"] / r["M"] ** 3 - r["aM"]
            assert h > 0 and abs(2 * d / h - 1) < 1e-11
            rows.append(dict(t=r["t"], h=h, dV=d))
        data[tag] = dict(
            shape=t["V"].shape,
            delta_t=t["t"] - s["t"],
            delta_sigma=t["sigma"] - s["sigma"],
            next="unobserved",
            contacts=rows,
        )
    save("sections.json", data)
