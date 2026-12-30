#!/usr/bin/env python3
"""NEMESIS replay of the exact undivided early marker on public archived histories.
A sampled trajectory is not continuum certification; no discarded flags or silent future predictions.
"""
import argparse, hashlib, io, json, pathlib, urllib.request, zipfile
import numpy as np
import pandas as pd

ROOT="https://github.com/Frane12/DRNAS-GENESIS/releases/download/"
SOURCES=[
("zadom/DRNAS-1797926141601-48x3.csv","008aee2a798812d5bacaf3cb19aedca4fc6b93ab01065eef616c02add8092f22"),
("zadom/DRNAS-1797926289648-96x3.csv","c93e847c32d0047a147e128e12d8e89eba967c5ce96fda4a6197b21f08aec65d"),
("zadotsona/DRNAS-1798009467946-96x3.csv","ba249188aa736d29bebe48006b751b9eea21eeed399d9a1021c384d628d45e33"),
("zadotsona/DRNAS-1798010177689-128x3.csv","316762daf38c2b3b4158f1ee9878ccd359ae580c89c993a625dd6e6c27b598c5"),
("zadotsona/DRNAS-1798010715193-160x3.csv","b4f669876284298118fab68713eeb33ed759703a783f1bd812f9a4f6472d4553"),
("zadt/DRNAS-1798051733318-64x3.csv","844a6b16691f38bb4674ee240d5db78cf6b0382b4078fb7477c47de4db5248da"),
("zadotsona/DRNAS-1798654265967-96x3-1798654315241.zip","016041913ac6183536484d943d64e68501174004ad27b2c6fc72817dd4d15385"),
("zadotsona/DRNAS-1798657883161-192x3-1798658255136.zip","79164daffe81484b44e4e8f136e68ca8c82c109c4dced733ff4f64957a398aa2")
]
COLS=["N","scene","nu","perturbation","k","t","energy_mean","enstrophy_mean","Y","Ydot","H","G_dt","quality_mask","stretch2","pressure_iso","pressure_aniso","visc_omega","visc_strain","Ddot","R_center","R_mac"]
def digest(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda:f.read(1024*1024),b""):h.update(chunk)
    return h.hexdigest()
def get(path,sha,cache):
    p=cache/path.rsplit("/",1)[1]
    if not p.exists():urllib.request.urlretrieve(ROOT+path,p)
    if digest(p)!=sha:raise ValueError("archive SHA mismatch "+path)
    if p.suffix==".zip":
        with zipfile.ZipFile(p) as z:
            with z.open("history.csv") as f:return pd.read_csv(f,usecols=COLS)
    return pd.read_csv(p,usecols=COLS)
def sign_cross(t,x,a,b,direction):
    # Consecutive nonzero samples; retain zeros/plateaus and their uncertainty.
    result=[];prev=None
    for i in range(a,b):
        if x[i]==0:continue
        if prev is not None and np.sign(x[prev])==-direction and np.sign(x[i])==direction:
            if i==prev+1:at=t[prev]-x[prev]*(t[i]-t[prev])/(x[i]-x[prev])
            else:at=(t[prev+1]+t[i-1])/2
            result.append({"t_est":float(at),"left":int(prev),"right":int(i),"bracket":[float(t[prev]),float(t[i])],"zero_plateau":i>prev+1})
        prev=i
    return result
def scan(h,path,sha):
    # Preserve complete history; expected unique k and monotone actual time.
    h=h.sort_values("k")
    assert h.k.is_unique and np.all(np.diff(h.t)>0)
    if not np.all(np.isfinite(h[COLS].to_numpy(dtype=float))):raise ValueError("nonfinite data")
    t=h.t.to_numpy();Z=h.enstrophy_mean.to_numpy();Y=h.Y.to_numpy();Q=h.Ydot.to_numpy();E=h.energy_mean.to_numpy();F=Z*Q-2*Y*Y;qual=h.quality_mask.to_numpy(dtype=np.int64)
    assert np.all(Z>0)
    vals=np.stack([h.stretch2,h.pressure_iso+h.pressure_aniso,h.visc_omega+h.visc_strain-h.Ddot,h.R_center+h.R_mac],axis=1)
    events=[];pos=Y>0;episodes=np.where(np.diff(np.r_[False,pos,False].astype(int))!=0)[0].reshape(-1,2)
    for a,b in episodes:
        down=sign_cross(t,F,a,b,-1);up=sign_cross(t,F,a,b,1);turn=sign_cross(t,Q,a,b,-1)
        pair=[];used=[]
        for c in turn:
            prior=[s for s in down if s["t_est"]<c["t_est"]]
            prior_up=[s for s in up if s["t_est"]<c["t_est"]]
            if prior and (not prior_up or prior[-1]["t_est"]>prior_up[-1]["t_est"]):
                s=prior[-1];ts=s["t_est"];tc=c["t_est"];q0=float(np.interp(ts,t,Q))
                if q0<=0:raise ValueError("early marker without positive acceleration")
                cs=np.array([np.interp(ts,t,vals[:,j]) for j in range(4)])
                cc=np.array([np.interp(tc,t,vals[:,j]) for j in range(4)])
                yy=float(np.interp(ts,t,Y));zz=float(np.interp(ts,t,Z));ee=float(np.interp(ts,t,E));nu=float(h.nu.iloc[0])
                cap=(ee/nu)/(zz+np.sqrt(zz*zz+yy*ee/nu))
                pair.append({"s":s,"c":c,"lead":tc-ts,"signed_channel_changes_over_Qs":((cc-cs)/q0).tolist(),"normalized_total":float(np.sum(cc-cs)/q0),"energy_deadline":cap,"quality_or":int(np.bitwise_or.reduce(qual[s["left"]:c["right"]+1]))})
                used.append(s["t_est"])
            else:pair.append({"c":c,"status":"NO_FRESH_MARKER_OBSERVED_OR_INHERITED"})
        events.append({"entry":"INITIAL_OR_TRUNCATED" if a==0 else "FROM_Y_ZERO_SAMPLED","completion":"OPEN_PREFIX" if b==len(t) else "END_Y_ZERO_SAMPLED","sample_span":[float(t[a]),float(t[b-1])],"peakY":float(np.max(Y[a:b])),"quality_or":int(np.bitwise_or.reduce(qual[a:b])),"F2_down":down,"F2_up":up,"Q_down":turn,"pairs":pair,"unpaired_marker_times":[r["t_est"] for r in down if r["t_est"] not in used]})
    return {"source":path,"sha256":sha,"N":int(h.N.iloc[0]),"scene":int(h.scene.iloc[0]),"nu":float(h.nu.iloc[0]),"perturbation":float(h.perturbation.iloc[0]),"rows":len(h),"end":float(t[-1]),"quality_counts":{str(k):int(v) for k,v in zip(*np.unique(qual,return_counts=True))},"max_H_identity_error":float(np.max(np.abs(h.H-Y/(2*Z*Z)))),"max_G_identity_error":float(np.max(np.abs(h.G_dt-Q/(2*Z*Z)))),"max_signed_native_error":float(np.max(np.abs(vals.sum(axis=1)-Q))),"episodes":events,"status":"FINITE_SAMPLED_HISTORY_ONLY"}
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--cache",type=pathlib.Path,default=pathlib.Path("archive_cache"));p.add_argument("--out",type=pathlib.Path,default=pathlib.Path("early_event_archive_result.json"));p.add_argument("--skip192",action="store_true");a=p.parse_args();a.cache.mkdir(exist_ok=True,parents=True)
    # Exact zero/plateau and reactivation regression, synthetic test of bookkeeping ONLY.
    test=sign_cross(np.arange(6.),np.array([1.,0.,0.,-1.,1.,-1.]),0,6,-1);assert len(test)==2 and test[0]["zero_plateau"] and not test[1]["zero_plateau"]
    rows=[scan(get(path,sha,a.cache),path,sha) for path,sha in SOURCES if not(a.skip192 and "192x3" in path)]
    result={"scope":"actual archived scalar logs, each finite mesh/time history; no continuum PASS","status":"GLOBAL_REGULARITY_OPEN","rows":rows}
    a.out.write_text(json.dumps(result,indent=2,allow_nan=False))
    for r in rows:print(r["N"],r["scene"],r["nu"],"episodes",len(r["episodes"]),"identity errors",r["max_H_identity_error"],r["max_G_identity_error"],r["max_signed_native_error"],flush=True)
