#!/usr/bin/env python3
"""FEEDBACK06: finite observed signs and separately certified real feedback implications."""
import argparse, itertools, json, hashlib, subprocess, sys
from pathlib import Path
from fractions import Fraction as F
from ns_sat_dynamics05 import fm, audit_proof, satisfies, negate, NAMES
ROOT=Path(__file__).resolve().parents[2]

# Sign histograms of the archived local PGR runs and three new combined runs.
# Each digit is 1 iff the indicated signed scalar is >1e-8; a zero means
# not above this threshold, NOT a strict opposite sign. Rows are correlated.
DATA={
"strain":("axis_p_negative axis_rate_negative alpha_p_negative alpha_rate_negative local_growth global_Z_fall next_M_growth energy_fall",
"01011011:1,10110001:1,10110011:1,10110101:4,10111011:15,10111111:1,11011011:27,11011111:1,11101001:1,11101111:3,11110001:3,11110011:1,11110101:27,11110111:7,11111011:58,11111101:1,11111111:28"),
"vortices":("axis_p_negative local_growth_est backscatter global_Z_fall next_M_growth energy_fall",
"100101:115,101101:33,110101:2"),
"bands":("mid_gain high_loss local_growth_est global_Z_fall next_M_growth energy_fall",
"000101:26,100101:93,110101:86,111101:5"),
"combined":("pressure_negative strain_weakens mid_gain high_loss global_Z_fall local_growth nominal_growth",
"1111100:27,1111101:4,1100100:1,1111111:1"),
"combined_fine":("pressure_negative strain_weakens mid_gain high_loss global_Z_fall local_growth nominal_growth",
"1111100:11"),
}
PROVENANCE={
"strain":{"archive":"DRNAS_PGR15_deformacijske_osi.zip","sha256":"b9a4472979ed7bea275f13cf3e7ca95edff0fb64a9b36599c0858ebb1784e7a5"},
"vortices":{"archive":"DRNAS_PGR18_dinamika.zip","sha256":"1e909dd1bc9e00e943fe3181477861832b3b835ca13e9a7cd93d4f74be477cce"},
"bands":{"archive":"DRNAS_PGR21_srednje_skale.zip","sha256":"b9ee2c0433fb4b8599fad7c38d69324ba0e4b7758ab80d659fa3ceb33aa42771"},
"combined":{"base24.json":"7ffe58cbc788bc0e60136b9994098dd330e781a597a11ba2c338f639031c5479",
"midminus24.json":"d61ba86739ebab3441de257860edd79faf39d77cef4e000ac9db6cd900e47b8e",
"midminus36.json":"eb516f4f5d5b5658fc1573806a2ab71c033b42257af7e4bae5ecad980edd84d5"},
"scope":"Local archives and extraction code are delivered separately; this repository stores their frozen compressed sign histograms, not the original raw arrays."
}
def parse_terms(s):
    return {k.lstrip("!"):not k.startswith("!") for k in s.split()}
QUERIES={
"strain":[("negative_pressure_local_growth","alpha_p_negative local_growth"),
("negative_axis_pressure_axis_rate_not_negative","axis_p_negative !axis_rate_negative"),
("strain_weakens_local_growth","alpha_rate_negative local_growth"),
("joint_negative_feedback_growth","axis_p_negative alpha_rate_negative local_growth global_Z_fall"),
("global_decay_next_M_growth","global_Z_fall next_M_growth"),
("energy_fall_local_growth","energy_fall local_growth")],
"vortices":[("backscatter_pressure_negative","axis_p_negative backscatter"),
("backscatter_local_growth","backscatter local_growth_est"),
("backscatter_next_M_growth","backscatter next_M_growth"),
("negative_pressure_no_backscatter","axis_p_negative !backscatter"),
("all_feedback_local_growth","axis_p_negative backscatter global_Z_fall local_growth_est"),
("control_no_backscatter_next_M_growth","!backscatter next_M_growth")],
"bands":[("mid_gain_high_loss","mid_gain high_loss"),
("mid_gain_local_growth","mid_gain local_growth_est"),
("mid_gain_next_M_growth","mid_gain next_M_growth"),
("mid_gain_no_high_loss","mid_gain !high_loss"),
("all_feedback_local_growth","mid_gain high_loss global_Z_fall local_growth_est"),
("control_no_mid_gain_next_M_growth","!mid_gain next_M_growth")],
"combined":[("full_feedback_growth","pressure_negative strain_weakens mid_gain high_loss global_Z_fall local_growth"),
("pressure_and_growth","pressure_negative local_growth"),
("full_feedback_nominal_growth","pressure_negative strain_weakens mid_gain high_loss global_Z_fall nominal_growth")],
"combined_fine":[("full_feedback_growth_fine","pressure_negative strain_weakens mid_gain high_loss global_Z_fall local_growth")]
}
def serialize(r):
    return {"coeff":[str(x) for x in r[0]],"strict":r[1]}
def row(strict=False,**kw):
    return tuple(F(kw.get(k,0)) for k in NAMES+("constant",)),strict

# Integrated along one material trajectory where |omega|>0:
# q1-q0 = integral D_t alpha - (gamma1-gamma0) = P+R-G.
# Map native FM coordinates a,g,b,q,p,e,nu -> q0,q1,P,R,G,unused,unused.
# Pressure P and all remaining strain-rate terms R are integrated on the
# SAME trajectory, not on a changing high-vorticity region.
def theory(s):
    if s=="feedback":
        base=[row(g=1,a=-1,b=-1,q=-1,p=1),row(g=-1,a=1,b=1,q=1,p=-1)]
        atoms={"q0_nonpositive":row(a=-1),"q1_positive":row(True,g=1),
          "pressure_nonpositive":row(b=-1),"other_nonpositive":row(q=-1),
          "strain_integral_nonpositive":row(b=-1,q=-1),"damping_nondecreasing":row(p=1)}
        queries=[("persistent_growth_after_full_negative_feedback","q0_nonpositive strain_integral_nonpositive damping_nondecreasing q1_positive"),
          ("pressure_alone_excludes_growth","q0_nonpositive pressure_nonpositive q1_positive"),
          ("negative_pressure_and_other_exclude_growth","q0_nonpositive pressure_nonpositive other_nonpositive damping_nondecreasing q1_positive"),
          ("positive_start_can_remain_positive","!q0_nonpositive strain_integral_nonpositive damping_nondecreasing q1_positive"),
          ("damping_drop_allows_growth","q0_nonpositive strain_integral_nonpositive !damping_nondecreasing q1_positive")]
        variables=["q0","q1","integral_pressure","integral_other","damping_change","unused1","unused2"]
    else:
        # a,g,b,q,p = Tlow,Tmid,Thigh,Dhigh,Ehigh_dot.
        base=[row(a=1,g=1,b=1),row(a=-1,g=-1,b=-1),
              row(p=1,b=-1,q=1),row(p=-1,b=1,q=-1),row(q=1)]
        atoms={"mid_gain":row(True,g=1),"high_transfer_nonpositive":row(b=-1),
          "low_transfer_nonnegative":row(a=1),"high_energy_growth":row(True,p=1),
          "nonlinear_energy_creation":row(True,a=1,g=1,b=1)}
        queries=[("high_energy_growth_despite_outflow","high_transfer_nonpositive high_energy_growth"),
           ("middle_gain_alone_allows_high_growth","mid_gain high_energy_growth"),
           ("middle_low_gain_force_high_loss","mid_gain low_transfer_nonnegative !high_transfer_nonpositive"),
           ("nonlinear_total_energy_creation","nonlinear_energy_creation")]
        variables=["Tlow","Tmid","Thigh","Dhigh","Ehigh_dot","unused1","unused2"]
    return base,atoms,queries,variables

def run_core(out,name,n,clauses,query,models,seconds):
    src=out/(name+".cnf");cert=out/(name+".cert")
    cs=clauses+[(i if v else -i,) for i,v in query.items()]
    src.write_text("p cnf %d %d\n"%(n,len(cs))+"".join(" ".join(map(str,c))+" 0\n" for c in cs))
    valid=[bits for bits in models if all(bits[i-1]==v for i,v in query.items())]
    p=subprocess.run([sys.executable,str(ROOT/"runtime/core/run.py"),str(src),str(cert),
          "--seconds",str(seconds),"--audit-seconds","15"],text=True,capture_output=True,timeout=seconds+25)
    try:a=json.loads(p.stdout)
    except ValueError:a={}
    st=a.get("status","UNKNOWN")
    result={"native":{k:a.get(k) for k in ("status","solve_s","audit_s","certificate")},
      "cnf_sha256":hashlib.sha256(src.read_bytes()).hexdigest(),"status":"UNKNOWN"}
    if p.returncode==0 and st=="SAT":
        t=cert.read_text().split();assert t[0]=="v"
        pos={int(k) for k in t[1:] if int(k)>0}
        bits=tuple(i in pos for i in range(1,n+1));assert bits in valid
        result.update(status="SAT",bits=list(bits),witness=models[bits])
    elif p.returncode==0 and st=="UNSAT":
        assert not valid;result.update(status="UNSAT")
    elif st not in ("UNKNOWN","TIMEOUT","AUDIT_LIMIT"):raise RuntimeError((name,st,p.stderr))
    if cert.exists():result["certificate_sha256"]=hashlib.sha256(cert.read_bytes()).hexdigest()
    return result

def finite(out,seconds):
    results=[]
    for group,(ks,hist) in DATA.items():
        keys=ks.split();n=len(keys)
        models={tuple(c=="1" for c in mask):int(count) for mask,count in (x.split(":") for x in hist.split(","))}
        assert sum(models.values())=={"strain":180,"vortices":150,"bands":210,"combined":33,"combined_fine":11}[group]
        allbits=list(itertools.product((False,True),repeat=n))
        clauses=[tuple(-i if v else i for i,v in enumerate(bits,1)) for bits in allbits if bits not in models]
        assert all(all(any(bits[abs(k)-1]==(k>0) for k in c) for c in clauses)==(bits in models) for bits in allbits)
        for label,s in QUERIES[group]:
            q={keys.index(k)+1:v for k,v in parse_terms(s).items()}
            hits=sum(c for bits,c in models.items() if all(bits[i-1]==v for i,v in q.items()))
            r=run_core(out,group+"_"+label,n,clauses,q,models,seconds)
            r.update(group=group,query=label,observed_count=hits,conditions=parse_terms(s),
              scope="finite archived numerical sample",interpretation={"SAT":"SAT_OBSERVED","UNSAT":"UNSAT_SAMPLE"}.get(r["status"],"UNKNOWN"))
            results.append(r);print("NSFB06_SAMPLE",json.dumps(r),flush=True)
    return results

def continuous(out,seconds):
    results=[]
    for scenario in ("feedback","bands"):
        base,atoms,queries,variables=theory(scenario);keys=list(atoms);clauses={};models={}
        allbits=list(itertools.product((False,True),repeat=len(keys)))
        for bits in allbits:
            rows=base+[atoms[k] if v else negate(atoms[k]) for k,v in zip(keys,bits)]
            x,proof=fm(rows)
            if x is not None:
                assert all(satisfies(r,x) for r in rows);models[bits]={k:str(y) for k,y in zip(variables,x)};continue
            a,strict,w=proof;indices=[i for i in range(len(keys)) if w[len(base)+i]>0]
            kept=list(range(len(base)))+[len(base)+i for i in indices]
            short=tuple(w[i] for i in kept);audit_proof([rows[i] for i in kept],(a,strict,short))
            c=tuple(-(i+1) if bits[i] else i+1 for i in indices)
            clauses.setdefault(c,dict(clause=list(c),inputs=[serialize(rows[i]) for i in kept],weights=[str(v) for v in short],
                 result=[str(y) for y in a],strict=strict))
        assert all(all(any(bits[abs(k)-1]==(k>0) for k in c) for c in clauses)==(bits in models) for bits in allbits)
        (out/(scenario+"_real_lemmas.json")).write_text(json.dumps(list(clauses.values()),indent=2))
        for label,s in queries:
            q={keys.index(k)+1:v for k,v in parse_terms(s).items()}
            r=run_core(out,scenario+"_real_"+label,len(keys),list(clauses),q,models,seconds)
            r.update(scenario=scenario,query=label,conditions=parse_terms(s),
              scope="conditional continuous real relaxation",
              interpretation={"SAT":"SAT_RELAXATION","UNSAT":"UNSAT_REAL_THEORY"}.get(r["status"],"UNKNOWN"))
            results.append(r);print("NSFB06_REAL",json.dumps(r),flush=True)
    return results

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);p.add_argument("--seconds",type=float,default=10);a=p.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    (out/"frozen_signs.json").write_text(json.dumps(dict(data=DATA,provenance=PROVENANCE),indent=2))
    sample=finite(out,a.seconds);real=continuous(out,a.seconds)
    result=dict(sample=sample,real=real,universal_regularity="UNKNOWN",registered_nhc_certificate=False,
       note="No universal result from sampled UNSAT. No claim of independent trajectory enclosure. No raw-data recomputation in CI.")
    (out/"summary.json").write_text(json.dumps(result,indent=2))
    print("NSFB06_SUMMARY",json.dumps({g:{k:sum(r["status"]==k for r in rows) for k in ("SAT","UNSAT","UNKNOWN")} for g,rows in (("sample",sample),("real",real))}),flush=True)
if __name__=="__main__":main()
