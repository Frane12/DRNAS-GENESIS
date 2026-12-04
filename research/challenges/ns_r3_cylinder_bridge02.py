#!/usr/bin/env python3
"""Two-sided analytic cylinder adapter; no new native solve or sampled PDE."""
from fractions import Fraction as F
import argparse, copy, hashlib, json
from pathlib import Path
import ns_r3_continuous_bridge01 as parent

PIN="dcf0ecd63d7119c8a10a02f1c086a4d06e8ca98b"
BLOB="707c562de1a8d4d2f15c873c5f5a5110d8f64c13"
SCOPE="R3_LOCAL_CONTINUUM_MAJORANT_PENDING_ANALYTIC_REVIEW"
def require(ok,why):
    if not ok: raise ValueError(why)
def source_hash():
    raw=Path(parent.__file__).read_bytes()
    require(hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()==BLOB,"parent blob changed")
    return hashlib.sha256(raw).hexdigest()

def bridge(row, depth=17):
    require(parent.replay(row),"parent admission")
    require(type(depth) is int and 2<=depth<=65,"depth")
    nu,m,h,eps,T,B=map(F,(row[k] for k in ("nu","amplitude","h","epsilon","T","motion")))
    require(eps<=m/10**6,"restricted initial neighborhood")
    r0=nu*h
    require(r0*r0==nu*T,"slab and radius")
    err=B/4+7*m*r0*r0
    lo=7*m/5-err; hi=10*m/7+err
    require(lo>0,"positive lower gradient required")
    # pi cancels in the analytic contraction; rational volume bounds for handoff.
    theta=(hi/lo)**2/16
    require(theta<F(3,40),"contraction margin")
    radii=[r0/2**j for j in range(depth)]
    bounds=[[str(4*lo**2*r**5/nu),str(F(88,21)*hi**2*r**5/nu)] for r in radii]
    # lower product bound in physical, unnormalized L2; valid for this neighborhood.
    product=F(864*3456)*m**4/nu**4
    require(product>36864,"outside both sufficient small-data tests")
    data=dict(schema="DRNAS_R3_DISSIPATION_CYLINDERS_V1",domain="R3",forcing="zero",
              mass="integral_dx_dt_grad_u_squared",
              source=f"Analytic two-sided bounds, not measurements; fixed solution in parent TG lift neighborhood {PIN}; order {row['order']}; epsilon {eps}; review PENDING",
              nu=str(nu),r0=str(r0),centers=[dict(x=[0,0,0],t=str(T),bounds=bounds)])
    return dict(scope=SCOPE,parent_revision=PIN,parent_blob=BLOB,parent_source_sha256=source_hash(),
                parent_row=row,depth=depth,gradient_lower=str(lo),gradient_upper=str(hi),
                theta_upper=str(theta),all_center_D_coefficient=str(F(88,21)*(7*m/2+B/4)**2/nu**2),
                physical_initial_product_over_nu4_lower=str(product),
                data=data,continuous_field_evaluated=False,independent_analytic_review="PENDING",
                native_new_decision="NOT_RUN",universal_regularity="UNKNOWN")

def replay(z):
    require(z["scope"]==SCOPE and z["parent_revision"]==PIN and z["parent_blob"]==BLOB and
            z["parent_source_sha256"]==source_hash() and z["independent_analytic_review"]=="PENDING" and
            z["native_new_decision"]=="NOT_RUN" and z["universal_regularity"]=="UNKNOWN" and
            z["continuous_field_evaluated"] is False,"source/scope")
    p=z["parent_row"]
    require(parent.replay(p),"parent replay")
    n,m,h,e,t,b=map(F,[p[k] for k in ("nu","amplitude","h","epsilon","T","motion")])
    require(e<=m/10**6,"epsilon")
    d=z["data"]; c=d["centers"]
    require(d["schema"]=="DRNAS_R3_DISSIPATION_CYLINDERS_V1" and d["domain"]=="R3" and
            d["forcing"]=="zero" and d["mass"]=="integral_dx_dt_grad_u_squared" and PIN in d["source"] and
            len(c)==1 and c[0]["x"]==[0,0,0] and F(c[0]["t"])==t and F(d["nu"])==n,"fixed center")
    R=F(d["r0"]); require(R==n*h and R**2==n*t,"radius")
    L,H=map(F,(z["gradient_lower"],z["gradient_upper"]))
    # Expanded independent identities.
    require(4*L==F(28,5)*m-b-28*m*R**2 and 28*H==40*m+7*b+196*m*R**2 and L>0,"gradient")
    theta=F(z["theta_upper"])
    require(16*theta*L**2==H**2 and theta<F(3,40),"theta")
    require(F(z["all_center_D_coefficient"])*21*n*n==88*(7*m/2+b/4)**2,"all-center")
    require(F(z["physical_initial_product_over_nu4_lower"])*n**4==864*3456*m**4 and
            F(z["physical_initial_product_over_nu4_lower"])>36864,"large data")
    depth=z["depth"]; pairs=c[0]["bounds"]
    require(type(depth) is int and 2<=depth<=65 and len(pairs)==depth,"depth")
    prev=None; count=0; worst=F(0)
    for j,pair in enumerate(pairs):
        x,y=map(F,pair); r=R/2**j
        require(0<x<=y and x*n==4*L**2*r**5 and 21*y*n==88*H**2*r**5,"mass")
        if prev is not None:
            v=2*y/prev
            require(v==F(22,21)*theta and v<F(3,40),"finite handoff margin")
            worst=max(worst,v); count+=1
        prev=x
    return count,worst

def run():
    rows=[]; total=0; worst=F(0); analytic=F(0)
    for nu,m in parent.CASES:
        for eps in (F(0),m/10**6):
            for order in parent.ORDERS:
                z=bridge(parent.evaluate(order,nu,m,1/(128*m),eps))
                count,cap=replay(z); total+=count; worst=max(worst,cap)
                analytic=max(analytic,F(z["theta_upper"])); rows.append(z)
    stress=next(z for z in rows if z["parent_row"]["nu"]=="1" and z["parent_row"]["amplitude"]=="16" and
                z["parent_row"]["epsilon"]!="0" and z["parent_row"]["order"]==8)
    negatives=0
    for target,key,value in [("root","universal_regularity","SAT"),("root","continuous_field_evaluated",True),
          ("root","parent_blob","0"),("root","gradient_lower","0"),("root","theta_upper","0"),
          ("data","domain","T3"),("data","r0","1"),("data","forcing","nonzero"),
          ("row","r",[]),("row","epsilon","0"),("center","x",[1,0,0]),("center","t","0"),
          ("center","bounds",[["1","1"]]*17)]:
        q=copy.deepcopy(stress)
        obj={"root":q,"data":q["data"],"row":q["parent_row"],"center":q["data"]["centers"][0]}[target]
        obj[key]=value
        try: replay(q)
        except (ValueError,TypeError,KeyError,ZeroDivisionError): negatives+=1
        else: raise AssertionError("tamper accepted "+key)
    # Scalar countercontrols are not trajectories. A plateau M(r)=r gives D constant.
    for j in range(1,17):
        require(2*F(1,2**j)/F(1,2**(j-1))==1,"critical plateau")
        # M(r)=r^5 initially, critical M(r) proportional to r after j=8.
        mass=lambda k: F(1,2**(5*min(k,8)+max(k-8,0)))
        require(2*mass(j)/mass(j-1)==(F(1,16) if j<=8 else F(1)),"late cascade")
    catalog=dict(schema="DRNAS_CRITICAL_POINT_CATALOG_V1",entries=[dict(id="tg_lift_M16_nonzero_error_local_candidate",kind="cylinders",data=stress["data"])])
    summary=dict(scope=SCOPE,rows=len(rows),finite_windows=total,negative_controls=negatives,
        scalar_negative_controls=32,analytic_theta_max=float(analytic),rational_handoff_theta_max=float(worst),
        stress_T=stress["parent_row"]["T"],stress_r0=stress["data"]["r0"],
        stress_theta=float(F(stress["theta_upper"])),stress_mass0=[float(F(x)) for x in stress["data"]["centers"][0]["bounds"][0]],
        native_new_decision="NOT_RUN",independent_analytic_review="PENDING",universal_regularity="UNKNOWN")
    return summary,rows,catalog

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path);a=p.parse_args()
    summary,rows,catalog=run()
    print("CYLINDER_BRIDGE02_SUMMARY",json.dumps(summary,sort_keys=True))
    if a.out:
        a.out.mkdir(parents=True,exist_ok=False)
        for name,obj in [("summary",summary),("rows",rows),("proposed_catalog",catalog)]:
            (a.out/(name+".json")).write_text(json.dumps(obj,sort_keys=True,indent=2)+"\n")
        (a.out/"source_sha256.txt").write_text(hashlib.sha256(Path(__file__).read_bytes()).hexdigest()+"\n")
if __name__=="__main__": main()
