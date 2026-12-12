"""Reproducible audit of saved DRNAS field diagnostics and a local growth bound.

python audit.py --domains /path/to/zip-directory --curvature curvature.csv --out results
Expected ZIP names and official SHA256 hashes are in DOMAIN_SOURCES.
The input curvature CSV is the saved FIELD-CURVATURE02 table.
"""
import argparse
import csv
import hashlib
import io
import json
from fractions import Fraction
from itertools import product
from pathlib import Path
from zipfile import ZipFile

import numpy as np


DOMAIN_SOURCES = {
    "domain32m12": (32, 12, 0.04, "reference", 16445343224,
        "9b197122e976b92e9ed3b171ca734d52d6c24d8b544b706e3cb0fdae68c09c21"),
    "domain32m24": (32, 24, 0.04, "reference", 16443099441,
        "e059f024316923c299ae5aede341631c657d6f322ee586f97f1dff1d99e48bc5"),
    "domain48m24": (48, 24, 0.04, "reference", 16444874235,
        "f2dc005ffcfd21ac79a7f84d58867e847e296e2300a956487914b1702cae3ca6"),
    "domain_pert": (48, 24, 0.02, "perturbed", 16443984433,
        "cb90f09b85c8f21bea6cccf5c1829627bf129adffb0c922f725b09f4cc249518"),
}


def audit_domains(directory):
    summaries, time_rows = [], []
    for name, (n, m, nu, family, artifact, digest) in DOMAIN_SOURCES.items():
        path = directory / (name + ".zip")
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"SHA256 mismatch for {path.name}")
        max_relative_error = 0.0
        with ZipFile(path) as archive:
            if archive.testzip() is not None:
                raise ValueError(f"Corrupt ZIP {path.name}")
            trace = json.loads(archive.read("trace.json"))
            for row in trace:
                t = row["t"]
                filename = "snapshot_%04d.npz" % round(t * 100)
                with np.load(io.BytesIO(archive.read(filename))) as fields:
                    F = fields["F"]
                    S = fields["S"]
                    dissipation = 2 * nu * np.sum(S**2, axis=(1, 2))
                    C = F @ F.transpose(0, 2, 1)
                    normalized = C / np.trace(C, axis1=1, axis2=2)[:, None, None]
                    normalized = normalized.reshape(m, m, m, 3, 3)
                    da = np.stack([
                        (np.roll(normalized, -1, axis) - np.roll(normalized, 1, axis))
                        / (4 * np.pi / m) for axis in range(3)
                    ], axis=-1).reshape(-1, 3, 3, 3)
                    gradient = np.einsum("nija,nak->nijk", da, np.linalg.inv(F))
                    W = np.sum(gradient**2, axis=(1, 2, 3))
                    for computed, stored in ((dissipation, fields["D"]), (W, fields["W"])):
                        scale = max(1.0, float(np.max(abs(stored))))
                        error = float(np.max(abs(computed - stored)) / scale)
                        max_relative_error = max(max_relative_error, error)
                        np.testing.assert_allclose(computed, stored, rtol=2e-10, atol=2e-10)
                    if t == 0:
                        continue
                    top_count = int(np.ceil(len(W) * 0.1))
                    top = np.argsort(W, kind="stable")[-top_count:]
                    share = float(dissipation[top].sum() / dissipation.sum())
                    correlation = float(np.corrcoef(W, dissipation)[0, 1])
                    np.testing.assert_allclose(share, row["top10_share"], rtol=0, atol=2e-12)
                    np.testing.assert_allclose(correlation, row["corr"], rtol=0, atol=2e-12)
                    time_rows.append(dict(
                        case=name, N=n, material_grid=m, nu=nu, family=family,
                        t=t, dissipation_mean=float(dissipation.mean()),
                        geometric_gradient_mean=float(W.mean()), correlation=correlation,
                        top10_dissipation_share=share, Qtail=row["Qtail"],
                    ))
            last = trace[-1]
            summaries.append(dict(
                case=name, N=n, material_grid=m, nu=nu, family=family, artifact=artifact,
                sha256=digest, snapshots=len(trace), end_time=last["t"],
                top10_share_final=last["top10_share"], correlation_final=last["corr"],
                gradient_mean_final=last["meanW"], Qtail_final=last["Qtail"],
                maximum_replay_relative_error=max_relative_error,
                maximum_determinant_error=max(r["maxdet"] for r in trace),
            ))
    return summaries, time_rows


def audit_curvature(path):
    with path.open(newline="") as stream:
        source_rows = list(csv.DictReader(stream))
    rows = []
    nu = 0.08
    for original in source_rows:
        row = {key: float(value) for key, value in original.items()}
        K, gamma = row["K"], row["gamma"]
        eigenvalues = np.array([row["H1"], row["H2"], row["H3"]])
        np.testing.assert_allclose(K, -eigenvalues.sum(), atol=2e-11, rtol=0)
        if K <= 0 or gamma <= 0 or eigenvalues.max() >= 0:
            raise ValueError("Curvature branch assumptions are not satisfied.")
        kappa = float(np.sum(eigenvalues**2) / K**2)
        compression = row["geo"] / (2 * K)
        remainder = row["bilap"] + row["lapgamma"] + row["mig"]
        reconstructed = 2 * compression * K - 2 * nu * kappa * K**2 + remainder
        np.testing.assert_allclose(reconstructed, row["Kprime"], atol=2e-11, rtol=0)
        rows.append(dict(
            t=row["t"], amplitude=row["w"], gamma=gamma, K=K, c=compression,
            kappa=kappa, remainder=remainder, q=nu*K/gamma,
            net_growth=gamma-nu*K, curvature_rhs=reconstructed,
            threshold_before_gamma_rate=2*compression + remainder/K - 2*kappa*gamma,
            curvature_difference_coarse=row["Kprime"]-row["coarse_Kprime"],
            gamma_log_rate=None,
            scope="sparse local maxima; branch continuity and projection derivatives unverified",
        ))
    return rows


def exact_growth_checks():
    """Finite rational checks accompany the analytic argument in README.md."""
    cases = 0
    for kappa, gamma, q, theta in product(
        (Fraction(1, 3), Fraction(1, 2), Fraction(1)),
        (Fraction(1, 2), Fraction(1), Fraction(3)),
        (Fraction(1, 4), Fraction(1, 2), Fraction(3, 4), Fraction(1)),
        (Fraction(-3), Fraction(-1), Fraction(0), Fraction(1), Fraction(5)),
    ):
        growth = gamma*(1-q)
        dlogq = theta + 2*kappa*growth
        assert growth >= 0
        assert 2*Fraction(1, 3)*growth <= dlogq + max(-theta, 0)
        cases += 1

    # Constant-strain Gaussian vortex, q'=a*q*(1-q), w'/w=a*(1-q).
    # All times are nondimensionalized by a.
    t = np.linspace(0, 50, 10001)
    q0 = 0.1
    q = 1/(1+(1/q0-1)*np.exp(-t))
    log_gain = t - np.log(q0*np.exp(t)+(1-q0))
    np.testing.assert_allclose(log_gain, np.log(q/q0), atol=1e-13, rtol=0)
    assert np.max(log_gain) <= np.log(1/q0)+1e-13
    # q<1 at every finite exact time; float rounding eventually gives equality.
    assert q[1000] < 1

    # Repeated resets of a scalar model can accumulate unbounded growth.
    # This tests what the local interval bound does not control.
    repeated_intervals = 100
    accumulated = repeated_intervals*np.log(2)
    assert accumulated > 60
    return dict(
        rational_cases=cases, maximum_burgers_log_gain=float(log_gain.max()),
        burgers_limit=float(np.log(1/q0)), repeated_reset_log_gain=float(accumulated),
        scope="rational algebra, analytic Gaussian control, and scalar reset control",
    )


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--domains", type=Path, required=True)
    parser.add_argument("--curvature", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    domain_summary, domain_trace = audit_domains(args.domains)
    curvature = audit_curvature(args.curvature)
    checks = exact_growth_checks()
    write_csv(args.out/"domain_summary.csv", domain_summary)
    write_csv(args.out/"domain_trace.csv", domain_trace)
    write_csv(args.out/"curvature_budget.csv", curvature)
    (args.out/"checks.json").write_text(json.dumps(checks, indent=2)+"\n")
    print(json.dumps({"domain_summary": domain_summary, "curvature": curvature, "checks": checks}, indent=2))


if __name__ == "__main__":
    main()
