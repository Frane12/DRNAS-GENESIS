#!/usr/bin/env python3
"""Actual stored P4 moment-polynomial signed source certificate for new centers.
No PDE reconstruction and no endpoint inference. Original accepted polynomial
moment metadata and residual norm/hash ledger, exact H1/H2/H3 affine carry.
P_v = P0 - <Dv,Dr_poly>, GA_v = GA0 - <L v,L r_poly>;
P0=Z'/2+nu*A, GA0=A'/2+nu*B for the exact polynomial center.
Here r_poly=v_t-nu Delta v-N(v,v), and the stored residual polynomial is
r_stored=r_poly+nu Delta(t_p) s^p, so ||D r_poly||<=R1(s)+nu ||D³t_p|| s^p.
Actual heat center differs from polynomial by certified thermal remainders.
G=UA-Z²,F=UB−ZA; common signed center numerator
Gamma_v=2(G GA0−F P0)-2<Dr_poly,(G L−F)Dv>.
Cauchy only AFTER the common contraction:
|delta Gamma_res|<=2||D r_poly|| sqrt(G² B+F² Z−2 G F A).
Apply exact no-C4 cubic perturbation expansion to true error (including tail).
Periodic original trajectory only; no R3 claim; physical D3 untouched.
"""
import json,sys,hashlib,math
from fractions import Fraction as Q
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
def decode(x):
    if isinstance(x,dict):
        if set(x)=={'exact','preview'}:return Q(x['exact'])
        return {k:decode(v) for k,v in x.items()}
    if isinstance(x,list):return [decode(v) for v in x]
    return x
def enc(x):
    if isinstance(x,Q):return str(x)
    if isinstance(x,dict):return {k:enc(v) for k,v in x.items()}
    if isinstance(x,list):return [enc(v) for v in x]
    return x
def digest(x):return hashlib.sha256(json.dumps(enc(x),sort_keys=True,separators=(',',':')).encode()).hexdigest()
def up(x,d=10**14):
    assert x>=0
    z=-(-x.numerator*d*d//x.denominator); r=math.isqrt(z)
    return Q(r+(r*r<z),d)
def pol(c,t):return sum(x*t**i for i,x in enumerate(c))
def trim(a):
    while len(a)>1 and not a[-1]:a.pop()
    return a
def addp(a,b,f=Q(1)):
    r=[Q(0)]*max(len(a),len(b))
    for k,x in enumerate(a):r[k]+=x
    for k,x in enumerate(b):r[k]+=f*x
    return trim(r)
def mult(a,b):
    r=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):r[i+j]+=x*y
    return trim(r)
def scale(a,f):return trim([x*f for x in a])
def diff(a):return trim([Q(i)*a[i] for i in range(1,len(a))] or [Q(0)])
def interval(poly,l,h):
    lo=hi=Q(0)
    for i,x in enumerate(poly):
        a,b=x*l**i,x*h**i
        lo+=min(a,b);hi+=max(a,b)
    return [lo,hi]
def muliv(a,b):
    if a is None or b is None:return None
    vals=[x*y for x in a for y in b];return [min(vals),max(vals)]
def diviv(a,b):
    if a is None or b is None or b[0]<=0:return None
    return muliv(a,[1/b[1],1/b[0]])
def subiv(a,b):
    if a is None or b is None:return None
    return [a[0]-b[1],a[1]-b[0]]
def sign(iv):
    if iv is None:return 'undecided'
    return 'positive' if iv[0]>0 else ('negative' if iv[1]<0 else 'undecided')
checkpoint=json.load(open(sys.argv[1]));payload=checkpoint.pop('payload_sha256');assert digest(checkpoint)==payload
state=decode(checkpoint['accepted_state']);segs=state['segments']
chain=json.load(open(sys.argv[2]));assert chain['checkpoint_payload']==payload and len(chain['rows'])==2136 and len(segs)==53
dyn=json.load(open(sys.argv[3]));assert dyn['checkpoint_payload']==payload and dyn['chain_terminal']==chain['terminal_hash']
assert len(dyn['rows'])==2136
# Chronological exact prefix from original 52/2127 certified proof.
assert chain['rows'][2126]['row_hash']=='1de29b8160e9433fa0f4d41e74827fa305fc1dbf65673754b74832d234069fd0'
assert Q(chain['rows'][2126]['end'])==Q(2127,10000)
nu=Q(1,1000);rows=[];proofs=[];counts={x:{y:0 for y in ('positive','negative','undecided')} for x in ('Gamma','P','GA','ellP')}
for i in range(52,53):
    old=segs[i];d=old['data'];start=old['start'];duration=old['end']-start;p=d['degree']
    assert p==4 and old['status']=='accepted_recenter'
    proof=chain['segment_proofs'][i];assert proof['center_input']==old['center_input_hash'] and proof['center_output']==old['change']['new_hash']
    assert proof['residual_hashes']==d['residual_hashes']
    assert len(d['center_moment_polynomials'])==4 and all(len(z)==2*p+1 for z in d['center_moment_polynomials'])
    assert len(d['center_coefficient_supports'])==p+1 and len(d['center_moment_tail_remainder_coeff'])==4 and len(d['center_tail_top_derivative_l1mom'])==4
    rem=d['center_moment_tail_remainder_coeff'];assert rem[:3]==d['tail_remainder_coeff']
    U,Z,A,B=map(trim,[list(z) for z in d['center_moment_polynomials']])
    P0=addp(scale(diff(Z),Q(1,2)),scale(A,nu));GA0=addp(scale(diff(A),Q(1,2)),scale(B,nu))
    G=addp(mult(U,A),mult(Z,Z),Q(-1));F=addp(mult(U,B),mult(Z,A),Q(-1))
    Gamma0=scale(addp(mult(G,GA0),mult(F,P0),Q(-1)),Q(2))
    common=addp(addp(mult(mult(G,G),B),mult(mult(F,F),Z)),mult(mult(G,F),A),Q(-2))
    K=2*max(d['center_coefficient_supports']);offset=int(start/Q(1,10000));loc=[]
    for k,ch in enumerate(chain['rows'][offset:offset+old['steps']]):
        ix=offset+k;assert ch['segment']==i and ch['local_index']==k and ch['barrier_proof_hash']==proof['proof_hash']
        dr=dyn['rows'][ix];assert dr['dependency']==ch['row_hash'] and dr['segment']==i
        l,h=Q(ch['start'])-start,Q(ch['end'])-start
        E,X,Ys,Ws=map(Q,ch['within_bounds']);Y,W=Q(dr['Y']),Q(dr['W']);assert Y<=Ys and W<=Ws
        # Exact polynomial-center error bounds including true heat discrepancy.
        radii=[E+rem[0]*h**(p+1),X+rem[1]*h**(p+1),Y+rem[2]*h**(p+1),W+rem[3]*h**(p+1)]
        Ep,Xp,Yp,Wp=radii;D_e=13*up(Yp*Wp)
        moment=[interval(v,l,h) for v in (U,Z,A,B)];hi=[max(Q(0),v[1]) for v in moment];n=list(map(up,hi))
        # Stored actual residual polynomial excludes -nu Delta(t_p) s^p.
        # Full polynomial residual for derivative identities includes it.
        r1=pol(d['R1'],h)+nu*d['center_tail_top_derivative_l1mom'][1]*h**p
        pv=interval(P0,l,h);gav=interval(GA0,l,h)
        rp=n[1]*r1;rga=n[3]*r1
        Piv=[pv[0]-rp,pv[1]+rp];GAiv=[gav[0]-rga,gav[1]+rga]
        common_iv=interval(common,l,h);assert common_iv[1]>=0
        residual_Gamma=2*r1*up(common_iv[1])
        gamma0iv=interval(Gamma0,l,h);center_gamma=[gamma0iv[0]-residual_Gamma,gamma0iv[1]+residual_Gamma]
        cross=[Ep,Xp,min(K*Xp,Yp),min(K*K*Xp,K*Yp,Wp)]
        delta=[2*v*c+r*r for v,c,r in zip(n,cross,radii)]
        du,dz,da,db=delta
        dg=hi[2]*du+hi[0]*da+2*hi[1]*dz+du*da+dz*dz
        df=hi[3]*du+hi[0]*db+hi[2]*dz+hi[1]*da+du*db+dz*da
        Giv=interval(G,l,h);Fiv=interval(F,l,h)
        M1=pol(d['M0l1'][1],h);M2=pol(d['M2'],h)
        dP=3*M1*n[1]*Xp+3*M1*Xp**2+D_e*Xp**2
        dGA=Xp*(6*M1*n[3]+8*M2*n[2])+9*M2*Xp*Yp+3*M1*Yp**2+3*Yp**2*D_e
        absmax=lambda v:max(map(abs,v))
        parts=[2*(max(Q(0),Giv[1])+dg)*dGA,2*(max(Q(0),Fiv[1])+df)*dP,2*dg*absmax(GAiv),2*df*absmax(Piv)]
        gamma=[center_gamma[0]-sum(parts),center_gamma[1]+sum(parts)]
        true_mom=[[max(Q(0),v[0]-dd),v[1]+dd] for v,dd in zip(moment,delta)]
        Ptrue=[Piv[0]-dP,Piv[1]+dP];GAtrue=[GAiv[0]-dGA,GAiv[1]+dGA]
        Gtrue=[max(Q(0),Giv[0]-dg),Giv[1]+dg];Ftrue=[max(Q(0),Fiv[0]-df),Fiv[1]+df]
        Uiv,Ziv,Aiv,Biv=true_mom;m=diviv(Aiv,Ziv);c=diviv(Ziv,Uiv);Delta=subiv(m,c);V=subiv(diviv(Biv,Aiv),m)
        ell=diviv(Ftrue,Gtrue);ellP=muliv(ell,Ptrue);CN=subiv(diviv(GAtrue,Aiv),diviv(Ptrue,Ziv));SoA=diviv(gamma,muliv([Q(2),Q(2)],muliv(Aiv,Gtrue)))
        signs={key:sign(x) for key,x in [('Gamma',gamma),('P',Ptrue),('GA',GAtrue),('ellP',ellP)]}
        for key,z in signs.items():counts[key][z]+=1
        row=dict(index=ix,segment=i,start=l+start,end=h+start,dependency=ch['row_hash'],center_hash=old['center_input_hash'],
            actual_center_error_radii=[E,X,Y,W],error_radii=radii,
            center_moments=moment,center_P=Piv,center_GA=GAiv,center_Gamma=center_gamma,
            center_P0=pv,center_GA0=gav,center_Gamma0=gamma0iv,common_residual_norm_square=common_iv,
            polynomial_residual_H1_upper=r1,center_residual_P=rp,center_residual_GA=rga,center_residual_Gamma=residual_Gamma,
            delta_moments=delta,delta_P=dP,delta_GA=dGA,delta_Gram1=dg,delta_Gram2=df,Gamma_defect=sum(parts),
            true_moments=true_mom,true_P=Ptrue,true_GA=GAtrue,true_G=Gtrue,true_F=Ftrue,true_Gamma=gamma,sign=signs['Gamma'],signs=signs,
            m=m,c=c,Delta=Delta,V=V,ell=ell,ellP=ellP,C_N=CN,S_o_over_A=SoA)
        rows.append(row);loc.append(row)
        print('NEW_SIGN',ix,i,signs,float(gamma[0]),float(gamma[1]),flush=True)
    proofs.append(dict(segment=i,start=start,end=old['end'],center_hash=old['center_input_hash'],recentered_hash=old['change']['new_hash'],
        residual_hashes=d['residual_hashes'],polynomial=dict(U=U,Z=Z,A=A,B=B,P0=P0,GA0=GA0,G=G,F=F,Gamma0=Gamma0,common=common),
        support=K,tail_remainder_coeff=rem,interval_count=len(loc),Gamma_range=[min(r['true_Gamma'][0] for r in loc),max(r['true_Gamma'][1] for r in loc)]))
    print('NEW_CENTER_CERTIFICATE_PASS',i,len(loc),float(proofs[-1]['Gamma_range'][0]),float(proofs[-1]['Gamma_range'][1]),flush=True)
assert len(rows)==9 and [r['index'] for r in rows]==list(range(2127,2136)) and len(proofs)==1
print('NEW_9_CERTIFICATE_FINAL',counts,flush=True)
json.dump(enc(dict(scope='same actual periodic P4 stored polynomial centers, rigorous residual-contraction signed source intervals; no R3 claim',
    checkpoint_payload=payload,chain_terminal=chain['terminal_hash'],prior2127_chain_hash=chain['rows'][2126]['row_hash'],
    proofs=proofs,intervals=rows,counts=counts)),
    open(sys.argv[4],'w'),sort_keys=True,separators=(',',':'))

# Compact directed rational hull (still exact, no float rounding) for the
# appended integration reducer; keep full exact proof separately.
D=10**24
def floor(x):return Q(x.numerator*D//x.denominator,D)
def ceil(x):return Q(-(-x.numerator*D//x.denominator),D)
def hull(iv):return None if iv is None else [floor(iv[0]),ceil(iv[1])]
compact=[]
for r in rows:
    a={k:r[k] for k in ('index','segment','start','end','dependency','center_hash','sign','signs')}
    for k in ('true_P','true_GA','true_G','true_F','true_Gamma','m','c','Delta','V','ell','ellP','C_N','S_o_over_A','center_P','center_GA','center_Gamma'):
        a[k]=hull(r[k])
    for k in ('true_moments','center_moments'):
        a[k]=[hull(x) for x in r[k]]
    for k in ('delta_moments','actual_center_error_radii','error_radii'):
        a[k]=[ceil(x) for x in r[k]]
    for k in ('delta_P','delta_GA','delta_Gram1','delta_Gram2','Gamma_defect'):
        a[k]=ceil(r[k])
    assert sign(a['true_Gamma'])==r['sign']
    for k,v in [('Gamma','true_Gamma'),('P','true_P'),('GA','true_GA'),('ellP','ellP')]:assert sign(a[v])==r['signs'][k]
    compact.append(a)
json.dump(enc(dict(scope='same certified directed rational hull of exact source proof; no R3 claim',checkpoint_payload=payload,
    chain_terminal=chain['terminal_hash'],prior2127_chain_hash=chain['rows'][2126]['row_hash'],
    proofs=[dict(segment=p['segment'],start=p['start'],end=p['end'],center_hash=p['center_hash'],recentered_hash=p['recentered_hash'],residual_hashes=p['residual_hashes'],support=p['support'],interval_count=p['interval_count'],Gamma_range=hull(p['Gamma_range'])) for p in proofs],
    intervals=compact,counts=counts,directed_denominator=D)),open(sys.argv[5],'w'),sort_keys=True,separators=(',',':'))
print('COMPACT_DIRECTED_HULL_PASS',len(compact),D,flush=True)
