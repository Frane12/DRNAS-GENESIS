import json,sys,math
from pathlib import Path
out={}
ref=None
for lane in ('mix64','mix64dt2','mix96'):
    p=Path(sys.argv[1])/('handover-'+lane)/'capture'
    read=lambda f:json.loads((p/f).read_text())
    stream=lambda f:[json.loads(s) for s in (p/f).read_text().splitlines()]
    status=read('handover_status.json');assert status['complete']
    initial=read('initial_alignment.json')
    rr=stream('handover.jsonl');native=stream('stream.jsonl')
    times=[x['t'] for x in rr];assert len(times)==151
    key=initial['rounded_fourier_sha256']
    if ref is None:ref=(key,times)
    assert key==ref[0] and max(abs(a-b) for a,b in zip(times,ref[1]))<1e-11
    episodes=[];running=0.;part=None
    for row in native:
        if row['P']>row['D']:
            if part is None:
                part=dict(first_sample=row['t'],last_sample=row['t'],record_rows=0,right_censored=False)
                episodes.append(part)
            part['last_sample']=row['t']
            if row['Z']>running:part['record_rows']+=1
        else:part=None
        running=max(running,row['Z'])
    if part is not None:part['right_censored']=True
    out[lane]=dict(status=status,initial=initial,episodes=episodes,tail=max(x['tail_enstrophy'] for x in native),
        minimum_handover_slack=min(x['handover_slack'] for x in rr),
        max_quadrature_defect=max(abs(x['W3prime_full_reconstruction_defect']) for x in rr))
print(json.dumps(out,indent=2,allow_nan=False))
