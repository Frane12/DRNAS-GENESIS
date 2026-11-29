"""Conditional relativistic equation discovery; not discovery from dimensions alone."""
import itertools as it, json, random, sqlite3, hashlib
from pathlib import Path
import sympy as s
import numpy as np
P=Path(__file__).resolve().parent
rng=random.Random(54026)
cat=json.loads((P/'catalog.json').read_text());db=sqlite3.connect(P/'memory.sqlite')
prev={i:json.loads(r) for i,r in db.execute('select id,record from experiments')}
assert 'YM52-Schrodinger' in prev and 'YM53-Maxwell' in prev
D=s.Matrix.hstack(*(s.Matrix(cat[x]) for x in ('hbar','mass','c')))
E=s.Matrix([1,2,-2,0,0]);time=s.Matrix([0,0,-1,0,0]);space=s.Matrix([0,-1,0,0,0])
# E^2 phi = sum b_r hbar^a m^b c^c Laplacian^r phi
terms=[]
for r in range(5):
    x=D.gauss_jordan_solve(2*E-2*r*space)[0];assert D*x+2*r*space==2*E
    terms.append((r,tuple(x)))
tcoef=D.gauss_jordan_solve(2*E-2*time)[0];assert tuple(tcoef)==(2,0,0)
def sample(): return tuple(s.Rational(rng.randint(1,12),rng.randint(1,7)) for _ in range(4))
def feats(row):
    h,m,c,k=row
    return [s.prod(a**b for a,b in zip((h,m,c),x))*(-k*k)**r for r,x in terms]
def target(row):
    h,m,c,k=row;return (h*c*k)**2+(m*c*c)**2
train=[sample() for _ in range(16)]; hold=[sample() for _ in range(64)]
X=s.Matrix([feats(a) for a in train]);Y=s.Matrix([target(a) for a in train]);assert X.rank()==5
co=X.gauss_jordan_solve(Y)[0];assert all(sum(a*b for a,b in zip(co,feats(row)))==target(row) for row in hold)
# First-order Dirac: infer dimensions of derivative and mass coefficients, then require H^2=E^2 I.
dgrad=D.gauss_jordan_solve(E-space)[0];dmass=D.gauss_jordan_solve(E)[0]
assert tuple(dgrad)==(1,0,1) and tuple(dmass)==(0,1,2)
I=s.eye(2);X2=s.Matrix([[0,1],[1,0]]);Y2=s.Matrix([[0,-s.I],[s.I,0]]);Z2=s.diag(1,-1)
pauli=dict(zip('IXYZ',(I,X2,Y2,Z2)));basis={a+b:s.kronecker_product(A,B) for a,A in pauli.items() for b,B in pauli.items() if a+b!='II'}
keys=list(basis);zero=s.zeros(4);eye=s.eye(4)
anti={(a,b):basis[a]*basis[b]+basis[b]*basis[a]==zero for a,b in it.combinations(keys,2)}
cliques=[q for q in it.combinations(keys,4) if all(anti[a,b] for a,b in it.combinations(q,2))]
# select a diagonal beta, then lexicographically prefer an off-diagonal block representation
options=[]
for q in cliques:
    for b in q:
        if basis[b].is_diagonal():options.append((b,tuple(a for a in q if a!=b)))
# prefer beta with contiguous positive then negative blocks; deterministic ranking
beta_name,alpha_names=min(options,key=lambda z:(tuple(basis[z[0]].diagonal())!=(1,1,-1,-1),z[1],z[0]))
A=[basis[k] for k in alpha_names];B=basis[beta_name];mats=A+[B]
assert all(M.H==M and M*M==eye for M in mats)
assert all(M*N+N*M==zero for M,N in it.combinations(mats,2))
for _ in range(64):
    px,py,pz,m,c=sample()+ (s.Rational(rng.randint(1,8),3),)
    H=sum((c*p*M for p,M in zip((px,py,pz),A)),s.zeros(4))+m*c*c*B
    assert (H*H-(c*c*(px*px+py*py+pz*pz)+m*m*c**4)*eye).applyfunc(s.simplify)==zero
# Check the implied gamma algebra as well.
gam=[B]+[B*M for M in A]; metric=[1,-1,-1,-1]
for i,j in it.product(range(4),repeat=2):assert gam[i]*gam[j]+gam[j]*gam[i]==(2*metric[i] if i==j else 0)*eye
# Memory transfer: compare positive-energy expansion with stored Schrodinger free operator.
p,m,c=s.symbols('p m c',positive=True);expansion=s.series(s.sqrt(m*m*c**4+p*p*c*c)-m*c*c,p,0,6).removeO()
old=[r for r in prev['YM52-Schrodinger']['terms'] if r['laplacian_power']==1 and r['exponents']['V']==0][0]
assert s.Rational(old['coefficient'])==-s.Rational(1,2) and s.expand(expansion).coeff(p,2)==1/(2*m)
# Massless dispersion matches the Maxwell vacuum wave speed already in memory.
mx=prev['YM53-Maxwell']['coefficients']; speed_squared=-c*c/(mx['displacement']*mx['faraday']); assert speed_squared==c*c
assert s.sqrt((c*p)**2)==c*p
# Numerical exact spectral evolution using discovered coefficients/matrices, dimensionless hbar=m=c=1.
N=32;L=32.; dx=L/N;k=2*np.pi*np.fft.fftfreq(N,d=dx);K=np.meshgrid(k,k,k,indexing='ij');k2=sum(q*q for q in K);vol=dx**3
w2=sum(float(b)*(-k2)**r for b,(r,_) in zip(co,terms));w=np.sqrt(w2)
rg=np.random.default_rng(54026);mask=np.logical_and.reduce([abs(q)<0.7 for q in K]);f0=np.fft.fftn(rg.normal(size=(N,)*3))*mask;g0=np.fft.fftn(rg.normal(size=(N,)*3))*mask*.2
AA=[np.array(M.tolist(),complex) for M in A];BB=np.array(B.tolist(),complex)
H=sum(q[...,None,None]*M for q,M in zip(K,AA))+BB;H2=H@H;herr=float(np.max(abs(H2-w2[...,None,None]*np.eye(4))))
f=np.fft.fftn(rg.normal(size=(N,N,N,4))+1j*rg.normal(size=(N,N,N,4)),axes=(0,1,2))*mask[...,None]; f/=np.sqrt(np.sum(abs(f)**2)*vol/N**3);Hf=np.einsum('...ij,...j->...i',H,f)
rows=[]
for t in np.linspace(0,10,41):
    F=f0*np.cos(w*t)+g0*np.sin(w*t)/w;G=-f0*w*np.sin(w*t)+g0*np.cos(w*t)
    e=float(np.sum(abs(G)**2+w2*abs(F)**2)*vol/(2*N**3))
    U=f*np.cos(w*t)[...,None]-1j*Hf*(np.sin(w*t)/w)[...,None];Ut=-f*(w*np.sin(w*t))[...,None]-1j*Hf*np.cos(w*t)[...,None]
    norm=float(np.sum(abs(U)**2)*vol/N**3);res=float(np.linalg.norm(1j*Ut-np.einsum('...ij,...j->...i',H,U))/np.linalg.norm(U))
    psi=np.fft.ifftn(U,axes=(0,1,2));pt=np.fft.ifftn(Ut,axes=(0,1,2));rhot=2*np.real(np.sum(psi.conj()*pt,axis=-1));div=np.zeros_like(rhot)
    for q,M in zip(K,AA):
        j=np.einsum('...i,ij,...j->...',psi.conj(),M,psi).real;div+=np.fft.ifftn(1j*q*np.fft.fftn(j)).real
    cont=float(np.max(abs(rhot+div)));rows.append([t,e,norm,res,cont])
rows=np.array(rows);np.savetxt(P/'evolution.csv',rows,delimiter=',',header='t,KG_energy,Dirac_norm,Dirac_relative_spectral_residual,continuity_max_residual',comments='')
kg={'status':'conditional_reconstruction','candidates':len(terms),'train':len(train),'holdout':len(hold),'exact_error':0,'time_coefficient':list(map(str,tcoef)),'terms':[{'laplace_power':r,'powers':list(map(str,x)),'coefficient':str(b)} for (r,x),b in zip(terms,co)],'equation':'(1/c^2)d_t^2 phi - Laplacian phi + (mc/hbar)^2 phi = 0','assumptions':['E^2=p^2 c^2+m^2 c^4','E=hbar omega; p=hbar k','plane-wave phase','linear isotropic scalar local ansatz'],'max_relative_energy_drift':float(np.max(abs(rows[:,1]/rows[0,1]-1)))}
dirac={'status':'conditional_reconstruction','searched_sets':len(list(it.combinations(keys,4))),'anticommuting_sets':len(cliques),'alpha':list(alpha_names),'beta':beta_name,'gamma_clifford_controls':16,'exact_holdout':64,'matrix_square_error':herr,'max_norm_error':float(np.max(abs(rows[:,2]-1))),'max_relative_residual':float(rows[:,3].max()),'max_continuity_residual':float(rows[:,4].max()),'assumptions':['same relativistic dispersion','Hermitian linear first-order Hamiltonian','Pauli tensor product candidate library'],'equation':'i hbar d_t psi=(-i hbar c alpha dot grad + mc^2 beta) psi','nonrelativistic_expansion':str(expansion),'memory_links':['YM52-Schrodinger','YM53-Maxwell'],'maxwell_speed_squared':str(speed_squared),'development_note':'Initial matrix comparison needed exact symbolic simplification; corrected comparison, no changed physical model.','grid':N**3,'times':len(rows)}
for i,r in [('YM54-Klein-Gordon',kg),('YM54-Dirac',dirac)]:
    db.execute('insert or replace into experiments values(?,?,?)',(i,r['status'],json.dumps(r,indent=2)))
summary={'KG':kg,'Dirac':dirac,'relations_preserved':db.execute('select count(*) from relations').fetchone()[0],'experiments':db.execute('select count(*) from experiments').fetchone()[0]}
(P/'summary54.json').write_text(json.dumps(summary,indent=2))
for name in ['discover54.py','summary54.json','evolution.csv']:
    data=(P/name).read_bytes();db.execute('insert or replace into documents values(?,?,?,?)',('YM54',name,hashlib.sha256(data).hexdigest(),data))
db.commit();db.close();db=sqlite3.connect(P/'memory.sqlite');assert db.execute('pragma integrity_check').fetchone()[0]=='ok';print(json.dumps(summary,indent=2));db.close()
