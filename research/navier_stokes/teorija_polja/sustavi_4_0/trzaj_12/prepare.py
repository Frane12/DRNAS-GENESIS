"""Verify the mobile experiment, preserve the native time grid and published diagnostics."""

import hashlib
import io
import json
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

SOURCE = "https://github.com/Frane12/DRNAS-GENESIS/releases/download/zadt/DRNAS-1798051733318-64x3-1798051810949.zip"
SHA = "cf3b4add7c93b224bf24a142d6a6bef9dea6faaf97edc6f2bfdedc664871de8c"
HISTORY = "844a6b16691f38bb4674ee240d5db78cf6b0382b4078fb7477c47de4db5248da"
KEYS = [1, 7, 11, 21, 5579]
NU = 0.004
N = 64
COLUMNS = [
    "k",
    "t",
    "dt",
    "energy_mean",
    "enstrophy_mean",
    "omega_max",
    "D",
    "Y",
    "Ydot",
    "Ddot",
    "P_mac",
    "Pdot_mac",
    "stretch2",
    "pressure_signed",
    "pressure_iso",
    "pressure_aniso",
    "visc_omega",
    "visc_strain",
    "R_center",
    "R_mac",
    "resolution_flag",
    "quality_mask",
    "J_plus",
    "energy_balance",
    "high_Z_fraction",
    "spectrum_age",
]


def prepare(d):
    data = (d / "original.zip").read_bytes()
    assert hashlib.sha256(data).hexdigest() == SHA
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        status = json.loads(archive.read("state.json"))
        assert status["N"] == N and status["step"] == KEYS[-1]
        assert "12 vrtloga" in archive.read("NALAZ.txt").decode()
        csv = archive.read("history.csv")
        assert hashlib.sha256(csv).hexdigest() == HISTORY
        h = pd.read_csv(io.BytesIO(csv), usecols=COLUMNS, float_precision="round_trip")
        assert np.array_equal(h.k, np.arange(5580))
        assert np.max(abs(np.diff(h.t) - h.dt.values[1:])) < 1e-12
        h.to_csv(d / "native.csv", index=False)
        np.savetxt(
            d / "native_index.csv",
            np.column_stack([h.k, h.t, 2 * h.energy_mean, 2 * h.enstrophy_mean]),
            header="k,t,U,Z",
            comments="",
            delimiter=",",
            fmt=["%d", "%.17g", "%.17g", "%.17g"],
        )
        np.savetxt(d / "times.txt", h[["k", "t", "dt"]], fmt=["%d", "%.17g", "%.17g"])
        for k in KEYS:
            name = "state" if k == KEYS[-1] else f"lab/field_{k}"
            raw = archive.read(name + ".f32")
            assert len(raw) == 16 * N**3
            (d / (Path(name).name + ".bin")).write_bytes(raw[: 12 * N**3])


if __name__ == "__main__":
    prepare(Path(sys.argv[1]))
