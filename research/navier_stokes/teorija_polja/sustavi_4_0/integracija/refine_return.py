"""Fresh shifted mask quadrature on the SAME half path, after H2 comparison."""

import sys
from common import *

sys.path.insert(0, str(CUT / "jerk/return_3d"))
from audit import Lane, diag

if __name__ == "__main__":
    # Working directory contains the regenerated state files.
    gates = json.load(open("dynamics_controls.json"))
    print("H2 before diagnostic:", gates[-1], flush=True)
    lane = Lane("half")
    for label, shift in [
        ("control", (0.25, 0.37, 0.19)),
        ("shift", (0.73, 0.11, 0.41)),
    ]:
        rows = []
        for i, (lo, hi, rec, M) in enumerate(lane.pieces):
            nodes = np.arange(641) * 0.02
            for t in np.r_[lo, nodes[(nodes > lo + 1e-10) & (nodes < hi - 1e-10)], hi]:
                row = diag(lane, float(t), rec, M, (96, 192, 16), shift)
                row.update(panel=i, record=rec)
                rows.append(row)
            print(label, i, len(rows), flush=True)
            Path(label + ".json").write_text(json.dumps(rows, allow_nan=False))
