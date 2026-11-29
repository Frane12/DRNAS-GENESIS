"""Independently verify subset-Hall capacity and a RUP prefix on the original CNF."""

from hashlib import sha256
from itertools import combinations
from pathlib import Path
import subprocess
import tempfile
import sys

from .runtime import CORE


FORMAT = "drnas-rup-subset-hall-v1"
MAX_VARIABLES = 10000
MAX_CLAUSES = 20000
MAX_SELECTORS = 360
sys.path.insert(0, str(CORE / "vendor/structural/research/pcmax_capacity"))
from check_capacity import parse_cnf as parse


def verify(raw, certificate):
    if set(certificate) != {"format", "source_sha256", "alo_groups", "resource_cliques"}:
        return False
    if certificate["format"] != FORMAT or certificate["source_sha256"] != sha256(raw).hexdigest():
        return False
    n, clauses = parse(raw)
    if n > MAX_VARIABLES or len(clauses) > MAX_CLAUSES:
        return False
    groups, cliques = certificate["alo_groups"], certificate["resource_cliques"]
    if type(groups) is not list or type(cliques) is not list or not 0 < len(cliques) < len(groups) <= MAX_SELECTORS:
        return False

    def partition(rows, minimum, maximum):
        covered = set()
        for row in rows:
            if type(row) is not list or not minimum <= len(row) <= maximum:
                raise ValueError("Invalid Hall row")
            if any(type(v) is not int or not 1 <= v <= n for v in row):
                raise ValueError("Invalid Hall literal")
            if len(set(row)) != len(row) or not covered.isdisjoint(row):
                raise ValueError("Hall rows overlap")
            covered.update(row)
            if len(covered) > MAX_SELECTORS:
                raise ValueError("Too many Hall selectors")
        return covered

    selected = partition(groups, 2, 64)
    if any(frozenset(group) not in clauses for group in groups):
        return False
    if partition(cliques, 1, MAX_SELECTORS) != selected:
        return False
    # Every non-source mutex must be newly derived by the independent CORE RUP checker.
    derived = sorted(tuple(sorted((-a, -b))) for clique in cliques for a, b in combinations(clique, 2)
                     if frozenset((-a, -b)) not in clauses)
    if not derived:
        return True
    if len(derived) > 1400:
        return False
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        source, prefix = root / "source.cnf", root / "mutex.rup"
        source.write_bytes(raw)
        prefix.write_text("".join(f"{a} {b} 0\n" for a, b in derived))
        result = subprocess.run(
            [CORE / "bin/check-rup", source, prefix, "--prefix", prefix],
            capture_output=True, timeout=15,
        )
    return result.returncode == 0
