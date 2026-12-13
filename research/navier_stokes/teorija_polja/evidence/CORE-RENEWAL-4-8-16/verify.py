"""Recount adjacent transfer windows independently using only Python's standard library."""
from collections import Counter
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import re
import zipfile

ROOT = Path(__file__).resolve().parent
ARCHIVE = ROOT / "DRNAS_CORE_ponovno_napajanje.zip"
DIGEST = "b9de920efb6de7c892a1fd05b9c9403511feb94e60fda1f60845c71064c057a8"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def weighted_work(samples, start, duration, scale, nu):
    require(duration > 0 and duration % 2 == 0, "Simpson grid")
    dt = samples[1][0] - samples[0][0]
    end_time = samples[start + duration][0]
    terms = []
    for k in range(duration + 1):
        t, flux = samples[start + k]
        factor = 1 if k in (0, duration) else (4 if k % 2 else 2)
        terms.append(factor * flux * math.exp(-2 * nu * scale**2 * (end_time - t)))
    return math.fsum(terms) * dt * scale / (3 * nu**2)


def main():
    require(hashlib.sha256(ARCHIVE.read_bytes()).hexdigest() == DIGEST, "archive checksum")
    totals = Counter()
    with zipfile.ZipFile(ARCHIVE) as z:
        def rows(name):
            return csv.DictReader(io.StringIO(z.read(name).decode()))

        manifest = z.read("SHA256SUMS").decode().splitlines()
        require(len(manifest) == 251 and len(z.namelist()) == 252, "file count")
        for entry in manifest:
            digest, path = entry.split("  ", 1)
            require(hashlib.sha256(z.read(path)).hexdigest() == digest, path)
        require(z.read("result.csv") == (ROOT / "result.csv").read_bytes(), "result.csv")
        runs = list(rows("result.csv"))
        require(len({x["case"] for x in runs}) == len(runs) == 8, "eight cases")
        for record in runs:
            case = record["case"]
            nu = float(re.search(r"_v([.0-9]+)_", case)[1])
            nt = int(re.search(r"_nt([0-9]+)_", case)[1])
            scales = (4, 8, 16)
            traces = {scale: [] for scale in scales}
            for row in rows("dns/" + case + "_path.csv"):
                traces[int(float(row["L"]))].append((float(row["t"]), float(row["J"])))
            size = 1 + 3 * nt // 2
            for trace in traces.values():
                require(len(trace) == size, "sampling length")
                require(all(math.isclose(t, i/(16*nu*nt), abs_tol=1e-14)
                            for i, (t, _) in enumerate(trace)), "sampling times")
            saved = list(rows("audit/" + case + "/chains.csv"))
            for fifths in range(1, 6):
                lengths = [nt * 16 * fifths // (5 * L**2) for L in scales]
                count = size - sum(lengths)
                for pos in range(count):
                    start = pos
                    work = []
                    for L, duration in zip(scales, lengths):
                        work.append(weighted_work(traces[L], start, duration, L, nu))
                        start += duration
                    require(work[0] > work[1] > work[2] > 0, (case, fifths, pos))
                    if fifths == 5:
                        for L, value in zip(scales, work):
                            require(math.isclose(value, float(saved[pos]["scaled_R" + str(L)]),
                                                 rel_tol=1e-11, abs_tol=1e-17), "work mismatch")
                totals[fifths] += count
            require(count == len(saved) == int(record["chains"]), "chain count")
            for query, answer in (("positive", "SAT"), ("nondecreasing", "UNSAT")):
                obj = json.loads(z.read(f"audit/{case}/{query}.json"))
                require(obj["status"] == record[query] == answer, query)
        require([totals[i] for i in range(1, 6)] == [1790, 1412, 1034, 656, 278], "counts")
        r3 = json.loads(z.read("R3/summary.json"))
        require([r3[i] for i in ("admitted", "refuted", "unknown")] == [34, 8, 18], "R3")
        require(r3["time_uniform_tail"] == r3["universal_regularity"] == "UNKNOWN", "scope")
    print("OK: 251 files, 8 simulations, 278 full-length chains, 5170 including shorter windows.")
    print("Recorded CORE statuses agree with enumeration. R3 initial bounds 34/8/18.")


if __name__ == "__main__":
    main()
