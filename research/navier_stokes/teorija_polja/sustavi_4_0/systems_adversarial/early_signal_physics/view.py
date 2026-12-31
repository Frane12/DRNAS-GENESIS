"""Generate an offline reader for actual frame pairs. No time reconstruction."""

import json

from compare import keys, load
from fields import ROOT


def compact(frame):
    return json.loads(frame.to_json(orient="split", double_precision=14, index=False))


def build():
    t = load("timeline.csv")
    g = load("tangents.csv")
    y = t.merge(
        g[
            [
                "run",
                "case",
                "t",
                "j",
                "Yp_NS",
                "Fp_NS",
                "Lp_NS",
                "tail_receiver",
                "tail_velocity",
                "tail_vorticity",
            ]
        ],
        on=["run", "case", "t"],
        validate="one_to_one",
    )
    y = y.merge(
        load("material.csv")[keys + ["omega_intensity", "material_strain"]],
        on=keys,
        validate="one_to_one",
    )
    y = y.merge(load("fields.csv")[keys + ["nu"]], on=keys, validate="one_to_one")
    w = load("recipients.csv")
    for j in range(5):
        h = w[w.r == j].set_index(keys)[["Etransfer", "F", "D", "Y", "Yp"]].add_suffix(str(j))
        y = y.join(h, on=keys, validate="one_to_one")
    data = dict(spectra=compact(y), zones=compact(load("channels.csv")))
    html = (ROOT / "reader.template").read_text()
    (ROOT / "presjeci.html").write_text(
        html.replace(
            "/*ARCHIVE*/",
            json.dumps(data, ensure_ascii=False, separators=(",", ":"), allow_nan=False),
        )
    )


if __name__ == "__main__":
    build()
