import json,sys,collections
from pathlib import Path
src=json.load(open(sys.argv[1])); coords=sorted({x['coordinate'] for x in src['rows']})
assert len(coords)==16 # only coordinate names with original unresolved ownership
nus=['1/100','1/10000','1/1000000','1/100000000','0']
code={'EXACT_ZERO':'0','PROVEN_POS':'+','PROVEN_NEG':'-','UNRESOLVED':'?'}
fields=collections.defaultdict(dict);shas={}
for x in src['rows']:
    k=(x['nu'],x['coordinate']);f=x['id']
    assert k not in fields[f]
    fields[f][k]=code[x['classification']];shas[f]=x['field_sha']
counts=collections.Counter();out=[]
for f in sorted(fields):
    masks=[''.join(fields[f].get((nu,k),'.') for k in coords) for nu in nus]
    counts.update(''.join(masks).replace('.',''))
    out.append(dict(id=f,field_sha=shas[f],masks=masks))
assert len(out)==512 and dict(counts)=={'0':11040,'?':1076,'-':290,'+':168}
for i in range(8):
    part=dict(legend={'.':'not original unresolved','0':'EXACT_ZERO','+':'PROVEN_POS','-':'PROVEN_NEG','?':'UNRESOLVED'},coordinates=coords,nu_order=nus,fields=out[i*64:(i+1)*64])
    print('EXACT_SIGN_ROSTER_F%d '%i+json.dumps(part,separators=(',',':')),flush=True)
    Path('roster_%d.json'%i).write_text(json.dumps(part,indent=2))
