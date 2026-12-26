"""Select only real saved N256/N320 fields, with exact native coefficient/metadata provenance."""
from pathlib import Path
import argparse, csv, json, os, re, shutil
import numpy as np
from archive_signed_sources import sha
LABELS=('256-primary','256-half','320-primary','320-half')
ANCHOR_SHA='d48de882b6b9314f84926e04cf2ab414e0c3c76ce0942861d8cf1a30ea0c76d0'
def unique(root,name):
    xs=list(Path(root).rglob(name));assert len(xs)==1,(root,name,xs);return xs[0]
def write(path,d):Path(path).write_text(json.dumps(d,indent=2))
def key(t):return round(float(t),11)
def same_anchor(path,anchor):
    """Check all full-complex native coefficients in both grids, not just scalar invariants."""
    with np.load(path) as a,np.load(anchor) as b:
        n=int(a['n']);m=int(b['n']);cut=int(b['cut']);U=a['u'];V=b['u']
        assert n>=m and abs(float(a['t'])-float(b['t']))<1e-14
    ix=np.arange(-cut,cut+1);ixn=ix%n;ixm=ix%m
    kv=np.rint(np.fft.fftfreq(n,1/n)).astype(int)
    km=np.rint(np.fft.fftfreq(m,1/m)).astype(int)
    diff=maxU=maxV=0.
    # Small plane buffers only; no giant advanced-indexing copy of complete fields.
    for z,k in enumerate(kv):
        u=U[...,z].copy()
        if abs(k)<=cut:
            v=V[...,k%m]
            ua=u[:,ixn[:,None],ixn[None,:]]
            va=v[:,ixm[:,None],ixm[None,:]]
            diff=max(diff,float(np.max(abs(ua-va))))
            u[:,ixn[:,None],ixn[None,:]]=0
        maxU=max(maxU,float(np.max(abs(u))))
    for z,k in enumerate(km):
        v=V[...,z].copy()
        if abs(k)<=cut:v[:,ixm[:,None],ixm[None,:]]=0
        maxV=max(maxV,float(np.max(abs(v))))
    del U,V
    return dict(max_abs_common_coefficient_diff=diff,max_abs_extra_native_mode=maxU,max_abs_anchor_outside_copied_box=maxV,
        exact_same_polynomial=(diff==0 and maxU==0 and maxV==0))
def inspect(root,label,anchor):
    # Terminal preferred. If resource stop before final metadata, use only actual saved
    # state NPZ+JSON pairs from progress metadata, explicitly label lack of terminal.
    terminal=list(root.rglob('terminal.json'))
    if terminal:
        assert len(terminal)==1;meta=json.loads(terminal[0].read_text());base=terminal[0].parent;is_terminal=True
    else:
        p=unique(root,'progress.json');meta=json.loads(p.read_text());base=p.parent;is_terminal=False
    n=int(label.split('-')[0]);lane=label.split('-')[1]
    expected_dt=3e-5 if lane=='primary' else 1.5e-5
    assert meta['n']==n and abs(meta['dt']-expected_dt)<1e-14 and meta['anchor_sha256']==ANCHOR_SHA
    if 'anchor_time' in meta:assert abs(meta['anchor_time']-.07305)<1e-14
    rows={int(r['step']):r for r in meta['rows']}
    records={}
    for step in meta['snapshots']:
        step=int(step);p=base/f'state_{step:06d}.npz';j=p.with_suffix('.json')
        assert p.is_file() and j.is_file(),(label,step,p)
        m=json.loads(j.read_text())
        assert m['row']==rows[step] and m['step']==step and m['anchor_sha256']==ANCHOR_SHA
        assert m['n']==n and abs(m['dt']-expected_dt)<1e-14
        assert m['row']['tail']<=m['gate']+1e-14
        tt=key(m['row']['t']);assert tt not in records
        records[tt]=dict(path=p,meta=m,metadata_path=j,step=step,t=m['row']['t'],sha256=m['checkpoint_sha256'])
    assert records and key(.07305) in records
    start=records[key(.07305)];assert sha(start['path'])==start['sha256']
    equiv=same_anchor(start['path'],anchor)
    last=records[max(records)]
    if is_terminal:
        assert abs(last['t']-meta['time'])<1e-14 and last['step']==meta['accepted_steps']
    return records,dict(label=label,n=n,dt=expected_dt,terminal_metadata_present=is_terminal,
        stop_reason=meta.get('reason') if is_terminal else 'not terminal: last actual saved progress field',
        accepted_terminal_time=meta.get('time') if is_terminal else None,last_actual_saved_time=last['t'],
        start=equiv,anchor_sha256=meta['anchor_sha256'])
def desc(r):return {k:r[k] for k in ('step','t','sha256')}
def main():
    p=argparse.ArgumentParser();p.add_argument('--inputs',required=True);p.add_argument('--out',required=True)
    p.add_argument('--inventory',required=True);p.add_argument('--github-output',required=True);a=p.parse_args()
    inputs=Path(a.inputs);out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    inventory=json.loads(Path(a.inventory).read_text());assert inventory['parent_run']==51639966885
    anchor=unique(inputs/'anchor','anchor.npz');assert sha(anchor)==ANCHOR_SHA
    aj=json.loads(anchor.with_suffix('.json').read_text());assert aj['checkpoint_sha256']==ANCHOR_SHA and abs(aj['row']['t']-.07305)<1e-14
    records={};lanes={};missing=[]
    for label in LABELS:
        root=inputs/label
        if not root.is_dir():
            missing.append(label);continue
        r,m=inspect(root,label,anchor);records[label]=r;lanes[label]=m
        lanes[label]['artifact_id']=inventory['artifacts'][label]['id']
    assert records
    common=set.intersection(*(set(r) for r in records.values()))
    # Cross-resolution and temporal comparisons only from actual stored fields.
    common_all=max(common) if common else None
    pair_common={}
    for lane in ('primary','half'):
        labels=[f'{n}-{lane}' for n in (256,320)]
        if all(x in records for x in labels):
            cc=set(records[labels[0]])&set(records[labels[1]])
            pair_common[lane]=max(cc) if cc else None
        else:pair_common[lane]=None
    # For equal resolution primary/half control retain latest actual matched time too.
    time_common={}
    for n in (256,320):
        labels=[f'{n}-{lane}' for lane in ('primary','half')]
        if all(x in records for x in labels):
            cc=set(records[labels[0]])&set(records[labels[1]])
            time_common[n]=max(cc) if cc else None
        else:time_common[n]=None
    # The latest all-lane intersection is the main common comparison. Prefer that and
    # latest same-lane spatial overlap; keep distinct actual gates. Source starts are
    # not recomputed if bitwise coefficient-equivalent to the N224 anchor.
    selected={};matrix=[]
    for label,r in records.items():
        n=int(label.split('-')[0]);lane=label.split('-')[1];chosen={}
        def add(tt,reason):
            if tt is not None and tt in r:chosen.setdefault(tt,[]).append(reason)
        if not lanes[label]['start']['exact_same_polynomial']:add(key(.07305),'start differs; audit actual native field')
        add(key(.07395),'early aligned actual field')
        if common_all!=key(.07305):add(common_all,'latest common all available lanes')
        if pair_common[lane]!=key(.07305):add(pair_common[lane],'latest common spatial pair')
        # Same-resolution dt/2 latest common time is useful if one stops before another.
        if time_common[n]!=key(.07305):add(time_common[n],'latest matched time-step pair')
        end=max(r)
        if end!=key(.07305) or not lanes[label]['start']['exact_same_polynomial']:add(end,'actual terminal/gate or last saved')
        selected[label]=[dict(**desc(r[tt]),reasons=why) for tt,why in sorted(chosen.items())]
        lanes[label]['available']=[desc(v) for _,v in sorted(r.items())]
        if not chosen:continue
        directory=out/label;directory.mkdir()
        for tt,why in sorted(chosen.items()):
            v=r[tt];assert sha(v['path'])==v['sha256']
            shutil.copyfile(v['path'],directory/v['path'].name);shutil.copyfile(v['metadata_path'],directory/v['metadata_path'].name)
            assert sha(directory/v['path'].name)==v['sha256']
        write(directory/'lane_plan.json',dict(parent_run=51639966885,anchor_run=51643804441,anchor_time=.07305,source=lanes[label],selected=selected[label]))
        matrix.append(dict(label=label,n=n,lane=lane))
    full=dict(parent_run=51639966885,artifact_inventory=inventory,missing_lanes=missing,
        anchor_sha256=ANCHOR_SHA,anchor_source_audit_run=51643804441,
        common_times=sorted(common),latest_common_all=common_all,latest_common_spatial_pair=pair_common,
        latest_common_timestep_pair=time_common,lanes=lanes,selected=selected,
        note='Actual existing saved native NPZ+metadata only. Equal-polynomial starts reference exact N224 audit; no inferred intermediate state or complete recharge cycle.')
    write(out/'selection.json',full);print('EXTREME_PLAN',json.dumps(full),flush=True)
    with open(a.github_output,'a') as f:
        print('matrix='+json.dumps({'include':matrix},separators=(',',':')),file=f)
        print('has_audits='+('true' if matrix else 'false'),file=f)
        for label in LABELS:print('has_'+label.replace('-','_')+'='+('true' if any(x['label']==label for x in matrix) else 'false'),file=f)
if __name__=='__main__':main()
