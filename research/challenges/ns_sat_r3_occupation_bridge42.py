#!/usr/bin/env python3
"""Conditional R3 occupation adapter. No new native solve or theorem promotion."""
import argparse
import hashlib
import importlib
import json
from fractions import Fraction as F
from pathlib import Path
import subprocess
import sys
import unittest

PIN = "440e2370b11b06aafcc439a8dc12452b5b423c23"
ROUTE = "R3-MARGINAL-CLOCK41"
SCOPE = "R3_SINGLE_PACKET_MARGINAL_HEAT_CLOCK_FULL_RESIDUAL"
PARENTS = ("9c561c8968b0652873fe719b3d8af3ec16308bfc",
           "73dbbb124a59968bc0cd6fd7ba597d9acc1c833b")
ROOT = Path(__file__).resolve().parents[2]

def need(ok, message):
    if not ok:
        raise ValueError(message)

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def read(path):
    return json.loads(path.read_text())

def git(root, *args):
    return subprocess.check_output(["git", *args], cwd=root, text=True).strip()

def window(base, slope):
    need(base >= 0 and slope >= 0, "negative comparison")
    if base >= 1:
        return None
    h = (1-base)/(2*slope) if slope else F(1)
    beta = base+slope*h
    need(h > 0 and beta < 1, "strict window")
    return h, beta

def bound(nu, b, a, eps, q, k, k1, fn, mass):
    """All parameters are exact Fractions from an independently replayed row.
    mass >= X_0(v0), support 1 <= |xi| < 3, convolution-normalized Fourier.
    q bounds X_-1(e); k and k1 bound old/new integrated heat coefficients.
    """
    need(all(isinstance(x,F) for x in (nu,b,a,eps,q,k,k1,fn,mass)), "rational input")
    d=nu-b-a
    need(nu>0 and b>0 and a>0 and d>0 and 0<=eps<=q<b and 0<k1<=k
         and fn>=0 and mass>=0, "strict admitted premises")
    c=(eps+q*k1+fn)/d
    l=3*mass
    # Global integrable gradient (no smallness threshold).
    exponent=2*(mass/nu+c)
    # Global and localized windows: use either valid upper envelope.
    w1=window(2*c,2*l)
    w2=window(2*q/d,2*l+4*nu*(q*k+fn)/d)
    candidates=[(h,beta,label) for w,label in ((w1,"total"),(w2,"local"))
                if w is not None for h,beta in (w,)]
    choice=max(candidates) if candidates else None
    return {"C":str(c), "vorticity_square_exponent_upper":str(exponent),
            "window_status":"ARITHMETIC_WINDOW" if choice else "UNKNOWN_EXPLICIT_WINDOW",
            "h":str(choice[0]) if choice else None,
            "beta_upper":str(choice[1]) if choice else None,
            "window_method":choice[2] if choice else None,
            "scope":SCOPE, "grand03_geometry_link":"UNKNOWN", "T3_imported":False,
            "registered_nhc_certificate":False, "universal_regularity":"UNKNOWN"}

def from_row(row):
    # Caller MUST first run the pinned source audit on this exact row.
    need(row["scope"]==SCOPE and row["new_ok"] is True,"foreign/unadmitted row")
    nu,b,a,eps,k,k1,fn,B,B0,B1,m = map(F,(row[x] for x in
        ("nu","b","a","new_radius","K","K1","Fnew","B","B0","B1","M")))
    parent=row["axial"]["parent"]
    q=min(B*(eps+F(parent["weighted_best"])),
          B*(eps+fn*F(row["axial"]["weight"])),
          B0*eps+(B0-1)*fn/k,
          B1*eps+(B1-1)*fn/k1)
    need(type(row["j"]) is int and 4<=row["j"]<=2048 and m>0 and eps>0,"packet")
    mass=m*(1+F(1,2**(2*row["j"])))
    result=bound(nu,b,a,eps,q,k,k1,fn,mass)
    # This additional arithmetic proposal does not change the pinned
    # row, original radius, original native decision or ledger.
    from ns_sat_r3_marginal_integral42 import occupation_refine
    result["refined_occupation"]=occupation_refine(nu,b,a,eps,q,k,k1,fn,mass)
    return result

def replay(out, worker, case_index, ledger_sha):
    # Fail closed on shallow history, stale parent, or unreviewed integration.
    # Ancestry alone does not establish independent mathematical review.
    # Run only in the existing scheduler after its integration/audit gate.
    for p in PARENTS:
        subprocess.run(["git","merge-base","--is-ancestor",p,"HEAD"],cwd=ROOT,check=True)
    need(git(worker,"rev-parse","HEAD")==PIN,"worker source pin")
    need(not git(worker,"status","--porcelain","--untracked-files=all"),"dirty source")
    need(digest(out/"ledger.json")==ledger_sha,"ledger binding")
    ledger=read(out/"ledger.json")
    need(ledger["worker"]==ROUTE and ledger["worker_sha"]==PIN and
         ledger["worker_status"]=="EXECUTED_RESEARCH","wrong worker ledger")
    manifest={x["path"]:x["sha256"] for x in ledger["artifacts"]}
    need(len(manifest)==len(ledger["artifacts"]),"duplicate manifest paths")
    case=out/"worker-evidence"/"ns_r3_marginal_clock41_results"/f"case-{case_index}"
    def checked(name):
        p=case/name
        need(not p.is_symlink() and digest(p)==manifest.get(str(p.relative_to(out))),"artifact binding: "+name)
        return p
    sys.path.insert(0,str(worker/"research/challenges"))
    m=importlib.import_module("ns_sat_r3_marginal_clock41")
    need(Path(m.__file__).resolve()==worker/"research/challenges/ns_sat_r3_marginal_clock41.py","import pin")
    arc=read(checked("candidates.json")); summary=read(checked("summary.json"))
    files=tuple(Path(x.__file__) for x in (m,m.parent,m.axial,m.taylor,m.core))
    need(arc["source_revision"]==PIN and arc["scope"]==SCOPE and
         arc["dependencies"]=={p.name:digest(p) for p in files},"dependency binding")
    nu,M,panel=m.CASES[case_index]
    need(summary["scope"]==SCOPE and F(summary["nu"])==nu and F(summary["M"])==M
         and summary["panel"]==panel,"case identity")
    rows=arc["rows"];need(len(rows)==2*len(m.core.GRID),"catalog length")
    for n,r in enumerate(rows):
        mode="PAIRED" if n%2==0 else "WIDTH"
        old,new=m.audit(r,nu,M,n//2,r["j"],mode)
        need(new and (old or mode=="WIDTH"),"row replay")
    pool=set(range(1,len(rows)+1,2))
    best=max(pool,key=lambda i:(F(rows[i-1]["new_radius"]),-i))
    better={i for i in pool if F(rows[i-1]["new_radius"])>F(rows[best-1]["new_radius"])}
    for label,eligible,status in (("new",{best},"SAT"),("new_strictly_better",better,"UNSAT")):
        cnf=checked(label+".cnf"); cert=checked(label+".cert"); audit=checked(label+".audit.json")
        rec=summary["decisions"][label]
        need(rec["status"]==status and rec["rows_sha256"]==digest(checked("candidates.json"))
             and rec["cnf_sha256"]==digest(cnf) and rec["certificate_sha256"]==digest(cert)
             and rec["audit_sha256"]==digest(audit) and cnf.read_text()==m.core.encode(len(rows),eligible),"CNF receipt")
        if status=="SAT":
            need(rec["selected"]==best,"selected row")
        p=subprocess.run([sys.executable,str(worker/"runtime/core/verify.py"),str(cnf),str(cert),
                          "10" if status=="SAT" else "20","--seconds","15"],capture_output=True,text=True,timeout=25)
        need(p.returncode==0 and json.loads(p.stdout)["status"]==status,"native replay")
    r=from_row(rows[best-1]);r.update(source_revision=PIN,case_index=case_index,
        rows_sha256=digest(checked("candidates.json")),ledger_sha256=ledger_sha,
        original_selection="REPLAYED",new_native_decision="NOT_RUN")
    return r

class Controls(unittest.TestCase):
    def test_strict_window(self):
        self.assertEqual(window(F(1,2),F(2)),(F(1,8),F(3,4)))
        self.assertIsNone(window(F(1),F(1)))
        self.assertEqual(window(F(0),F(0)),(F(1),F(0)))
    def test_total_and_local(self):
        r=bound(F(1),F(1,4),F(1,4),F(1,100),F(1,50),F(1),F(1,2),F(1,100),F(1))
        self.assertEqual(r["C"],"3/50")
        self.assertLess(F(r["beta_upper"]),1)
        r=bound(F(1),F(1,4),F(1,4),F(1,100),F(1,50),F(100),F(80),F(1,100),F(1))
        self.assertEqual(r["window_method"],"local")
        self.assertGreater(F(r["C"]),F(1,2))
        self.assertLess(F(r["beta_upper"]),1)
    def test_unknown_stays_unknown(self):
        r=bound(F(1),F(1,2),F(1,4),F(1,4),F(1,3),F(1),F(1),F(1),F(1))
        self.assertEqual(r["window_status"],"UNKNOWN_EXPLICIT_WINDOW")
        self.assertIsNone(r["h"])
        self.assertEqual(r["universal_regularity"],"UNKNOWN")
        self.assertFalse(r["registered_nhc_certificate"])
    def test_invalid(self):
        base=[F(1),F(1,4),F(1,4),F(1,100),F(1,50),F(1),F(1,2),F(1,100),F(1)]
        for i,v in ((0,F(0)),(2,F(3,4)),(4,F(1,4)),(6,F(2)),(7,F(-1)),(8,F(-1))):
            z=base.copy();z[i]=v
            with self.assertRaises(ValueError): bound(*z)
        with self.assertRaises(ValueError): from_row({"scope":"T3","new_ok":True})
    def test_window_rational_grid(self):
        for i in range(21):
            for j in range(21):
                w=window(F(i,10),F(j,10))
                self.assertEqual(w is not None,i<10)
                if w:
                    h,beta=w
                    self.assertGreater(h,0);self.assertLess(beta,1)
                    self.assertEqual(beta,F(i,10)+F(j,10)*h)

def main():
    if hasattr(sys,"set_int_max_str_digits"): sys.set_int_max_str_digits(100000)
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path)
    p.add_argument("--worker",type=Path);p.add_argument("--case",type=int,choices=range(7))
    p.add_argument("--ledger-sha256")
    a=p.parse_args()
    if a.self_test:
        unittest.main(argv=[sys.argv[0]],verbosity=2);return
    need(a.out is not None and a.worker is not None and a.case is not None and a.ledger_sha256,
         "replay requires archive, pinned checkout, case and trusted ledger SHA256")
    print(json.dumps(replay(a.out.resolve(),a.worker.resolve(),a.case,a.ledger_sha256),sort_keys=True))

if __name__=="__main__": main()
