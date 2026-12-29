"""Generate independent panels of shifted quadrature (optional parallel replay)."""

import sys
from refine_return import *

if __name__ == "__main__":
    assert Path("dynamics_controls.json").exists()
    lane = Lane("half")
    for arg in sys.argv[1:]:
        i = int(arg)
        lo, hi, rec, M = lane.pieces[i]
        nodes = np.arange(641) * 0.02
        rows = []
        for t in np.r_[lo, nodes[(nodes > lo + 1e-10) & (nodes < hi - 1e-10)], hi]:
            r = diag(lane, float(t), rec, M, (96, 192, 16), (0.73, 0.11, 0.41))
            r.update(panel=i, record=rec)
            rows.append(r)
        Path(f"shift_part{i}.json").write_text(json.dumps(rows, allow_nan=False))
        print(i, len(rows), flush=True)
