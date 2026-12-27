import subprocess,hashlib,io,zipfile,json
from fractions import Fraction as F
from pathlib import Path
pins=[[18008395330,"30072ae33928f3f534d9403216eb74de7c6edebaa840921b2e6a04bcdc9ab9a2"],[18008031060,"67e05f46222aff8ef3bcae1becad0b10bd676851061a42c244b5ddbc35c600e7"],[18008010835,"074e3e55bddbda7b7553ac420a8269e9636ad115e1f7c8b34c636308317269ac"],[18007836058,"d6e6b66a0864bf474ac744b6201b38ba6aef1958a8105c446f1a060e47fe9075"],[18005844934,"ddb32bd09112920d6859d41d6063a365b1b5ea21d1378eb946be897e780e3f6f"]]
allrows=[]
for aid,digest in pins:
    data=subprocess.check_output(['gh','api','/repos/Frane12/DRNAS-GENESIS/actions/artifacts/%s/zip'%aid]);assert hashlib.sha256(data).hexdigest()==digest
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        d=json.loads(z.read(next(n for n in z.namelist() if n.endswith('summary.json'))))
    allrows.extend(d['rows'])
assert len(allrows)==25 and all(r['status']=='PASS_CONDITIONAL_IEEE_EULER' for r in allrows)
def absmin(a):return F(0) if a[0]<=0<=a[1] else min(abs(a[0]),abs(a[1]))
def absmax(a):return max(abs(a[0]),abs(a[1]))
out=[];counts={x:dict(mixed=0,ratio1e6=0,ratio1e9=0,ratio1e12=0,scalar_stealth=0) for x in ('Qsp','QKsp')}
mxA=mxR=F(0);mxD=F(0)
for r in allrows:
    a,b=r['result']['rows'];assert a['N']==b['N']
    I=[]
    for i in range(3):
        c,d=F(a['values'][i]),F(b['values'][i]);ea=F(a['analytic_error'][i])+F(a['arithmetic_error'][i]);eb=F(b['analytic_error'][i])+F(b['arithmetic_error'][i])
        I.append((max(c-ea,d-eb),min(c+ea,d+eb)));assert I[-1][0]<=I[-1][1]
        mxA=max(mxA,F(a['analytic_error'][i]),F(b['analytic_error'][i]));mxR=max(mxR,F(a['arithmetic_error'][i]),F(b['arithmetic_error'][i]));mxD=max(mxD,abs(c-d))
    one=dict(id=r['id'],N=a['N'],intervals=[[str(x) for x in z] for z in I],mutation={})
    for name,i in [('Qsp',0),('QKsp',1)]:
        c,d=I[i],I[2];mixed=(c[1]<0<d[0] or d[1]<0<c[0]);rr=F(0);stealth=False
        if mixed:
            counts[name]['mixed']+=1;s=(c[0]+d[0],c[1]+d[1]);den=absmax(s);num=absmin(c)+absmin(d)
            if den:rr=num/den
            for key,scale in [('ratio1e6',10**6),('ratio1e9',10**9),('ratio1e12',10**12)]:counts[name][key]+=rr>=scale or (not den and num>0)
            stealth=2*den<=F(1,10**10);counts[name]['scalar_stealth']+=stealth
        one['mutation'][name]=dict(mixed=mixed,ratio_lower=str(rr),scalar_stealth=stealth)
    out.append(one)
s=dict(rows=len(out),counts=counts,max_analytic=float(mxA),max_arithmetic=float(mxR),max_shift_discrepancy=float(mxD),scope='Only two nonzero Euler leaves; other physical leaves zero exactly at nu0, no aggregate repeated; no high-ratio claim unless achieved')
print('CORE512_EULER_INTERVAL_MUTATION_SUMMARY '+json.dumps(s))
Path('core512_Euler_interval_mutations.json').write_text(json.dumps(dict(summary=s,rows=out),indent=2))
