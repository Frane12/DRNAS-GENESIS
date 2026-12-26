#!/usr/bin/env python3
"""Artifact-only signed Gram refinement from tighter finite-time H2/H3 error
radii and no-C4 cubic perturbation expansion. Center maps not reconstructed.
All unchanged original signed moment/P/GA polynomials remain exact and signed.
For polynomial center v, e=u-v:
T(a,b,c)=int Delta a_i(2 d_j b_k d_jk c_i+Delta c_k d_k b_i)
GA=-T(u,u,u). Linear e terms integrate Delta e or D²e once:
 T(e,v,v) <= X(3M1 sqrt(Bv)+3M2 sqrt(Av))
 T(v,e,v) <= (2+sqrt3)M2 X sqrt(Av)
 T(v,v,e) <= X(3M1 sqrt(Bv)+M2 sqrt(Av)) (first part integrate in k,
 divergence-free d_j d_k v_k=0).
Quadratic T(e,e,v)+T(v,e,e) <= (2+4sqrt3) M2 X Y<9M2XY.
T(e,v,e)<=3M1Y²; T(e,e,e)<=3Y²||De||inf.
Hence delta GA <= X(6M1 sqrt(Bv)+8M2 sqrt(Av))+9M2XY+3M1Y²+3Y²De.
P is cubic in first gradients; exactly three linear and three quadratic
terms plus pure e give delta P <=3M1 sqrt(Zv)X+3M1X²+De X².
M1,M2 are actual polynomial-center sup tensor bounds, not assumed smoothness
of u. De<=13 sqrt(YW) with previously certified norm radii. All differences
relative polynomial include exact thermal remainder, if any.
"""
import json,sys,math,hashlib,gc
from fractions import Fraction as Q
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
def interval(c,l,h):
    lo=hi=Q(0)
    for i,x in enumerate(c):
        x=Q(x);a=x*l**i;b=x*h**i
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
checkpoint=json.load(open(sys.argv[1]));payload=checkpoint.pop('payload_sha256');assert digest(checkpoint)==payload
state=decode(checkpoint['accepted_state']);segs=state['segments']
chain=json.load(open(sys.argv[2]));assert chain['checkpoint_payload']==payload
dyn=json.load(open(sys.argv[3]));assert dyn['checkpoint_payload']==payload and dyn['chain_terminal']==chain['terminal_hash']
bydep={r['dependency']:r for r in dyn['rows']};assert len(bydep)==len(dyn['rows'])
covered=set();out=[];summary={};covered_proofs=set();Yverify=Wverify=Q(0);nu=Q(1,1000);offsetverify=0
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
def scale_p(a,z):return trim([x*z for x in a])
for source in sys.argv[5:]:
    obj=json.load(open(source))
    # Legacy signed proofs use previous exact payload for immutable prefix;
    # every row dependency is checked against the new independently verified chain.
    proofs={p['segment']:p for p in obj['proofs']}
    assert len(proofs)==len(obj['proofs'])
    for i,proof in proofs.items():
        assert i not in covered_proofs;covered_proofs.add(i)
        old=segs[i];d=old['data']
        assert proof['center_hash']==old['center_input_hash'] and proof['recentered_hash']==old['change']['new_hash']
        assert Q(proof['start'])==old['start'] and Q(proof['end'])==old['end']
        assert proof['residual_hashes']==d['residual_hashes']
        assert len(proof['coefficient_hashes'])==d['degree']+1 and proof['coefficient_hashes'][0]==old['center_input_hash']
        # First original full-build ledger stores coefficient hashes. Later
        # retained ledger stores exact residual hashes and core/tail/recenter
        # hashes rather than every coefficient hash; reconstructed hashes
        # are archived, not falsely equated to absent historic fields.
        if 'coeff_hashes' in d:assert proof['coefficient_hashes']==d['coeff_hashes']
        poly=proof['polynomial']
        U,Z,A,B,P,GA=[list(map(Q,poly[k])) for k in ('U','Z','A','B','P','GA')]
        G=list(map(Q,poly.get('G',poly.get('G1'))));F=list(map(Q,poly.get('F',poly.get('G2'))))
        Gamma=list(map(Q,poly['Gamma']))
        assert trim(G)==addp(mult(U,A),mult(Z,Z),Q(-1))
        assert trim(F)==addp(mult(U,B),mult(Z,A),Q(-1))
        assert trim(Gamma)==scale_p(addp(mult(G,GA),mult(F,P),Q(-1)),Q(2))
        print('ORIGINAL_SIGNED_PROOF_AND_GRAM_IDENTITY_PASS',i,old['center_input_hash'],flush=True)
    for row in obj['intervals']:
        k=row['index'];i=row['segment'];assert k not in covered;covered.add(k)
        ch=chain['rows'][k];assert ch['row_hash']==row['dependency'] and Q(ch['start'])==Q(row['start']) and Q(ch['end'])==Q(row['end'])
        dr=bydep[row['dependency']];assert dr['index']==k
        proof=proofs[i];d=segs[i]['data'];assert proof['center_hash']==segs[i]['center_input_hash']
        start=segs[i]['start'];l=Q(row['start'])-start;h=Q(row['end'])-start
        M1=pol(d['M0l1'][1],h);M2=pol(d['M2'],h)
        # Revalidate uninterrupted original H1 carry and independent H2/H3
        # segment bound; local audit error tube can only be smaller.
        base=list(map(Q,row['actual_center_error_radii']))
        globalr=list(map(Q,ch['within_bounds']))
        assert base[:2]==globalr[:2] and all(x<=y for x,y in zip(base,globalr))
        d0,d1,d2=[x*h**(d['degree']+1) for x in d['tail_remainder_coeff']]
        # Independently validate the original local stationary barriers and
        # actual carried radii, chronologically across all disjoint artifacts.
        assert k==offsetverify;offsetverify+=1
        e0,x0,y0,w0=base;assert x0>0 and y0>0
        L0,L1,L2=[pol(z,h) for z in d['M0l1']]
        alpha=pol(d['M1'],h)+d1;HV2=pol(d['M2'],h)+d2
        r1=pol(d['R1'],h)+d1*L1+d0*L2+L1*d1+L0*d2+d1*d1+d0*d2
        V3=proof['support']*HV2;r2=proof['residual_support']*r1
        # Global stationary tube is independently valid; if the local audit
        # uses a smaller radius, reproduce strict inward margin from carried
        # previous certified radius (not a fresh initial error).
        assert y0>=Yverify and w0>=Wverify
        if y0<globalr[2]:
            assert nu*y0**4/x0**2>6*alpha*y0**2+6*HV2*x0*y0+(HV2*e0+r1+52*up(x0*y0**3))**2/nu
        if w0<globalr[3]:
            assert nu*max(w0**4/y0**2,w0**3/x0)>(8*alpha+338*up(y0*w0))*w0**2+(12*HV2*y0+8*V3*x0)*w0+(V3*e0+r2)**2/nu
        if 'recenter' in ch:
            rj=ch['recenter']
            Yverify=min(y0+Q(rj['J2_upper']),Q(ch['output_bounds'][2]))
            Wverify=min(w0+Q(rj['J3_upper']),Q(ch['output_bounds'][3]))
            assert Yverify==Q(proof['postjump_Y']) and Wverify==Q(proof['postjump_W'])
        else:Yverify,Wverify=y0,w0
        assert list(map(Q,row['error_radii']))==[base[0]+d0,base[1]+d1,base[2]+d2,base[3]+proof['support']*d2]
        radii=[min(Q(a),Q(b)) for a,b in zip(row['error_radii'],dr['poly_radii'])]
        E,X,Y,W=radii;D_e=13*up(Y*W)
        moments=[[Q(x) for x in z] for z in row['center_moments']]
        hi=[max(Q(0),v[1]) for v in moments];n=[up(x) for x in hi]
        K=proof['support'];cross=[E,X,min(K*X,Y),min(K*K*X,K*Y,W)]
        delta=[min(Q(old),2*v*c+r*r) for old,v,c,r in zip(row['delta_moments'],n,cross,radii)]
        ut,zt,at,bt=[x+y for x,y in zip(hi,delta)];du,dz,da,db=delta
        dg1=min(Q(row['delta_Gram1']),hi[2]*du+hi[0]*da+2*hi[1]*dz+du*da+dz*dz)
        dg2=min(Q(row['delta_Gram2']),hi[3]*du+hi[0]*db+hi[2]*dz+hi[1]*da+du*db+dz*da)
        poly=proof['polynomial']
        G1=interval(poly.get('G',poly.get('G1')),l,h);G2=interval(poly.get('F',poly.get('G2')),l,h)
        Piv=list(map(Q,row['center_P']));GAiv=list(map(Q,row['center_GA']))
        assert moments==[interval(poly[k],l,h) for k in ('U','Z','A','B')]
        assert Piv==interval(poly['P'],l,h) and GAiv==interval(poly['GA'],l,h)
        assert list(map(Q,row['center_Gamma']))==interval(poly['Gamma'],l,h)
        dP_new=3*M1*n[1]*X+3*M1*X*X+D_e*X*X
        dGA_new=X*(6*M1*n[3]+8*M2*n[2])+9*M2*X*Y+3*M1*Y*Y+3*Y*Y*D_e
        dP_old=zt*D_e+M1*X*(up(zt)+n[1]);dGA_old=3*at*D_e+3*M1*Y*(up(at)+n[2])
        dP=min(Q(row['delta_P']),dP_new,dP_old);dGA=min(Q(row['delta_GA']),dGA_new,dGA_old)
        absmax=lambda v:max(map(abs,v))
        new_parts=[2*(max(Q(0),G1[1])+dg1)*dGA,2*(max(Q(0),G2[1])+dg2)*dP,2*dg1*absmax(GAiv),2*dg2*absmax(Piv)]
        olddg1=Q(row['delta_Gram1']);olddg2=Q(row['delta_Gram2'])
        old_parts=[2*(max(Q(0),G1[1])+olddg1)*Q(row['delta_GA']),2*(max(Q(0),G2[1])+olddg2)*Q(row['delta_P']),2*olddg1*absmax(GAiv),2*olddg2*absmax(Piv)]
        assert sum(old_parts)==Q(row['Gamma_defect'])
        center=list(map(Q,row['center_Gamma']));oldtrue=list(map(Q,row['true_Gamma']))
        assert oldtrue==[center[0]-sum(old_parts),center[1]+sum(old_parts)]
        true=[max(oldtrue[0],center[0]-sum(new_parts)),min(oldtrue[1],center[1]+sum(new_parts))]
        assert true[0]<=true[1]
        sign='positive' if true[0]>0 else ('negative' if true[1]<0 else 'undecided')
        oldsign=row['sign'];assert oldsign=='undecided' or sign==oldsign
        true_mom=[[max(Q(0),v[0]-dd),v[1]+dd] for v,dd in zip(moments,delta)]
        Ptrue=[Piv[0]-dP,Piv[1]+dP];GAtrue=[GAiv[0]-dGA,GAiv[1]+dGA]
        Gtrue=[max(Q(0),G1[0]-dg1),G1[1]+dg1];Ftrue=[max(Q(0),G2[0]-dg2),G2[1]+dg2]
        U,Z,A,B=true_mom;m=diviv(A,Z);c=diviv(Z,U);Delta=subiv(m,c);V=subiv(diviv(B,A),m)
        ell=diviv(Ftrue,Gtrue);ellP=muliv(ell,Ptrue);CN=subiv(diviv(GAtrue,A),diviv(Ptrue,Z));SoA=diviv(true,muliv([Q(2),Q(2)],muliv(A,Gtrue)))
        item=dict(index=k,segment=i,start=Q(row['start']),end=Q(row['end']),dependency=row['dependency'],
            center_moments=moments,center_P=Piv,center_GA=GAiv,center_Gamma=center,error_radii=radii,
            delta_moments=delta,delta_P=dP,delta_GA=dGA,delta_Gram1=dg1,delta_Gram2=dg2,Gamma_defect=sum(new_parts),
            true_Gamma=true,sign=sign,old_true_Gamma=oldtrue,old_sign=oldsign,
            old_width_parts=old_parts,new_width_parts=new_parts,center_width=center[1]-center[0],
            true_moments=true_mom,true_P=Ptrue,true_GA=GAtrue,true_G=Gtrue,true_F=Ftrue,m=m,c=c,Delta=Delta,V=V,ell=ell,ellP=ellP,C_N=CN,S_o_over_A=SoA)
        out.append(item)
        stats=summary.setdefault(i,dict(rows=0,old_positive=0,new_positive=0,new_negative=0,new_undecided=0,
            old_width=Q(0),new_width=Q(0),old_parts=[Q(0)]*4,new_parts=[Q(0)]*4,center_width=Q(0)))
        stats['rows']+=1;stats['old_positive']+=oldsign=='positive';stats['new_'+sign]+=1
        stats['old_width']+=oldtrue[1]-oldtrue[0];stats['new_width']+=true[1]-true[0];stats['center_width']+=center[1]-center[0]
        for j in range(4):stats['old_parts'][j]+=old_parts[j];stats['new_parts'][j]+=new_parts[j]
    del obj,proofs;gc.collect()
out.sort(key=lambda r:r['index'])
assert covered==set(range(1884)) and covered_proofs==set(range(32))
print('FULL_ORIGINAL_1884_COVERAGE_HASH_CARRY_PASS',len(covered),len(covered_proofs),flush=True)
for i,z in sorted(summary.items()):
    print('SIGNED_REFINEMENT_SEGMENT',i,z['rows'],z['old_positive'],z['new_positive'],z['new_negative'],z['new_undecided'],
        float(z['old_width']),float(z['new_width']),[float(x) for x in z['old_parts']],[float(x) for x in z['new_parts']],flush=True)
counts={s:sum(r['sign']==s for r in out) for s in ('positive','negative','undecided')}
oldcounts={s:sum(r['old_sign']==s for r in out) for s in ('positive','negative','undecided')}
rank=sorted(out,key=lambda r:r['true_Gamma'][1]-r['true_Gamma'][0],reverse=True)[:30]
print('SIGNED_REFINEMENT_FINAL',len(out),oldcounts,counts,flush=True)
json.dump(enc(dict(scope='same periodic P4 signed center artifacts; no R3 claim',checkpoint_payload=payload,chain_terminal=chain['terminal_hash'],
    intervals=out,counts=counts,old_counts=oldcounts,segment_summary=summary,
    largest_remaining=[dict(index=r['index'],segment=r['segment'],dependency=r['dependency'],width=r['true_Gamma'][1]-r['true_Gamma'][0]) for r in rank])),
    open(sys.argv[4],'w'),sort_keys=True,separators=(',',':'))
