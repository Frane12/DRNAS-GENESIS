#!/usr/bin/env python3
"""HO07 reproducible numerical campaign + native classical conservation certificate."""
import json, sys, subprocess
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter
ROOT=Path(__file__).resolve().parents[2]
OUT=Path(sys.argv[1]).resolve();OUT.mkdir(parents=True,exist_ok=True)
h=.8;T=12.;L=7.;sig=.52
def V(x,y,c):return .25*((x*x-2.25)**2+(y*y-2.25)**2)+c*x*y+.12*x*x*y*y
def run(n,dt,c):
    dx=2*L/n;x=np.arange(n)*dx-L;X,Y=np.meshgrid(x,x,indexing='ij')
    k=2*np.pi*np.fft.fftfreq(n,dx);K=k[:,None]**2+k[None,:]**2;v=V(X,Y,c)
    p=np.exp(-((X+1.65)**2+(Y+1.35)**2)/(4*sig**2)+1j*(2*X+1.45*Y)/h)
    p/=np.sqrt(np.sum(abs(p)**2)*dx*dx)
    a=np.exp(-.5j*v*dt/h);b=np.exp(-.5j*h*K*dt)
    def metrics(p):
        r=abs(p)**2;return [float(r.sum()*dx*dx),float((np.sum(v*r)+np.sum(.5*h*h*K*abs(np.fft.fft2(p,norm='ortho'))**2))*dx*dx)]
    ini=metrics(p);snap=[];steps=round(T/dt);targets=set(np.rint(np.linspace(0,steps,240)).astype(int))
    for i in range(steps+1):
        if i in targets:snap.append(p.copy())
        if i<steps:p=a*np.fft.ifft2(b*np.fft.fft2(a*p))
    return np.asarray(snap),ini,metrics(p)
def classical(n,dt,c):
    N=50000;rng=np.random.default_rng(74621)
    x=rng.normal(-1.65,sig,N);y=rng.normal(-1.35,sig,N);px=rng.normal(2,h/(2*sig),N);py=rng.normal(1.45,h/(2*sig),N)
    def F(x,y):return -x*(x*x-2.25)-c*y-.24*x*y*y,-y*(y*y-2.25)-c*x-.24*y*x*x
    E=lambda:float(np.mean(.5*(px*px+py*py)+V(x,y,c)))
    ini=E();dx=2*L/n;hist=[];steps=round(T/dt);targets=set(np.rint(np.linspace(0,steps,240)).astype(int))
    for i in range(steps+1):
        if i in targets:hist.append(gaussian_filter(np.histogram2d(x,y,bins=n,range=[[-L,L],[-L,L]])[0]/(N*dx*dx),1))
        if i<steps:
            a,b=F(x,y);px+=dt*a/2;py+=dt*b/2;x+=dt*px;y+=dt*py;a,b=F(x,y);px+=dt*a/2;py+=dt*b/2
    return np.asarray(hist),ini,E()
# Exact classical energy identity, with coordinate order x,y,px,py.
def term(c,*e):return [str(c),list(e)]
def proof(c):
    task={"kind":"mathphy","op":"conservation","variables":["x","y","px","py"],
          "field":[[term(1,0,0,1,0)],[term(1,0,0,0,1)],
          [term("-1",3,0,0,0),term("9/4",1,0,0,0),term("-"+c,0,1,0,0),term("-6/25",1,2,0,0)],
          [term("-1",0,3,0,0),term("9/4",0,1,0,0),term("-"+c,1,0,0,0),term("-6/25",2,1,0,0)]],
          "law":[term("1/2",0,0,2,0),term("1/2",0,0,0,2),term("1/4",4,0,0,0),term("1/4",0,4,0,0),
          term("-9/8",2,0,0,0),term("-9/8",0,2,0,0),term(c,1,1,0,0),term("3/25",2,2,0,0)]}
    req={"schema_version":"1.0","action":"execute","user_message":"HO07 energy conservation","summary":"Exact energy check","assumptions":["Dimensionless polynomial classical model"],"task":task}
    path=OUT/"energy_input.json";path.write_text(json.dumps(req))
    p=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(path),"--out",str(OUT/"core"),"--seconds","30"],capture_output=True,text=True,timeout=45)
    (OUT/"energy_result.json").write_text(p.stdout);r=json.loads(p.stdout)
    assert r["verdict"]=="VERIFIED_CLAIMS" and r["claims"][0]["claim"]=="POLYNOMIAL_CONSERVATION_LAW"
    return r["claims"][0]
claim=proof("7/20")
rows=[]
for c in [0.,.35,.7]:
    n=160;dt=.02;dx=2*L/n;p,qi,qf=run(n,dt,c);fine,_,_=run(n,dt/2,c)
    cl,ci,cf=classical(n,dt,c);rho=abs(p)**2
    overlap=float(abs(np.vdot(fine[-1],p[-1]))*dx*dx)
    purity=float(np.sum(abs((p[-1]*dx)@(p[-1]*dx).conj().T)**2))
    l1=np.sum(abs(rho-cl),axis=(1,2))*dx*dx
    row={"coupling":c,"norm_error":abs(qf[0]-1),"energy_relative_drift":(qf[1]-qi[1])/qi[1],"classical_energy_relative_drift":(cf-ci)/ci,
         "half_step_overlap":overlap,"density_l1_final":float(l1[-1]),"density_l1_max":float(l1.max()),"reduced_purity":purity}
    assert row["norm_error"]<1e-8 and abs(row["energy_relative_drift"])<.01 and overlap>.99
    rows.append(row);print(json.dumps(row),flush=True)
    if c==.35:np.savez_compressed(OUT/"ho07_frames.npz",quantum=p.astype(np.complex64),classical=cl.astype(np.float32),t=np.rint(np.linspace(0,round(T/dt),240))*dt)
(OUT/"campaign.json").write_text(json.dumps({"classification":"NUMERICAL_SIMULATION_NOT_QUANTUM_PROOF","classical_energy_certificate":claim,"results":rows},indent=2))
