"""Read-only signed reconstruction of the six not-yet-audited N224 native fields.
Exclude anchor/mid/gate by actual SHA of the completed source audit.
Compare every new reconstruction against the already accepted full-stock audit.
"""
from pathlib import Path
import argparse, csv, json, os
from archive_signed_sources import run,sha

def read_one(root,name):
    paths=list(Path(root).rglob(name))
    assert len(paths)==1,(root,name,paths)
    return paths[0],json.loads(paths[0].read_text())
def atomic(path,d):
    tmp=path.with_suffix('.tmp');tmp.write_text(json.dumps(d,indent=2));os.replace(tmp,path)
def select(native,prior,stock):
    term_path,terminal=read_one(native,'terminal.json');root=term_path.parent
    rows=terminal['rows']
    assert len(rows)==9 and terminal['accepted_steps']==len(terminal['accepted_h'])
    assert terminal['n']==224 and terminal['anchor_sha256']=='64be688da15e7b5a0196d9a302a01e34a6c4062e2cd0efff77efd3de6b0c7580'
    _,done=read_one(prior,'summary.json');_,stocks=read_one(stock,'summary.json')
    assert len(done)==3 and len(stocks)==9
    previous={str(x['native_checkpoint_sha256']):x for x in done}
    oldstock={str(x['sha256']):x for x in stocks}
    assert len(previous)==3 and len(oldstock)==9
    records=[]
    for row in rows:
        meta=json.loads((root/f"state_{row['step']:06d}.json").read_text())
        path=root/f"state_{row['step']:06d}.npz"
        digest=sha(path)
        assert meta['checkpoint_sha256']==digest and meta['row']==row
        assert meta['anchor_sha256']==terminal['anchor_sha256']
        assert oldstock[digest]['native_row']==row
        records.append((path,meta,digest,oldstock[digest]))
    expected=[records[i][2] for i in (0,len(records)//2,len(records)-1)]
    assert set(previous)==set(expected),(list(previous),expected)
    for path,meta,digest,st in records:
        if digest in previous:
            assert previous[digest]['native_row']==meta['row']
    remaining=[x for x in records if x[2] not in previous]
    assert len(remaining)==6 and len(set(x[2] for x in remaining))==6
    return terminal,records,remaining
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--native',required=True);p.add_argument('--prior',required=True);p.add_argument('--stock',required=True)
    p.add_argument('--lane',choices=('primary','half'),required=True);p.add_argument('--batch',choices=(0,1),type=int,required=True)
    p.add_argument('--out',required=True);p.add_argument('--workdir',required=True)
    p.add_argument('--native-artifact-id',type=int,required=True);p.add_argument('--prior-artifact-id',type=int,required=True);p.add_argument('--stock-artifact-id',type=int,required=True)
    a=p.parse_args();out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    assert (a.native_artifact_id,a.prior_artifact_id,a.stock_artifact_id)=={'primary':(17788715475,17791083338,17788198789),'half':(17789431338,17789818596,17790255885)}[a.lane]
    term,all_records,rem=select(a.native,a.prior,a.stock)
    target=rem[a.batch*3:(a.batch+1)*3]
    assert abs(term['dt']-({'primary':4.5e-5,'half':2.25e-5}[a.lane]))<1e-14
    def desc(x):return dict(step=x[1]['row']['step'],t=x[1]['row']['t'],sha256=x[2])
    plan=dict(lane=a.lane,batch=a.batch,parent_run=51632873032,prior_signed_run=51639775981,stock_run=51637285352,
        artifact_ids=dict(native=a.native_artifact_id,prior_signed=a.prior_artifact_id,stock=a.stock_artifact_id),
        available=[desc(x) for x in all_records],remaining=[desc(x) for x in rem],selected=[desc(x) for x in target],
        excluded=[desc(all_records[i]) for i in (0,4,8)],
        reason='read-only no duplicate signed reconstruction; actual SHA-bound stored fields')
    atomic(out/'plan.json',plan);print('REMAINING_PLAN',json.dumps(plan),flush=True)
    results=[]
    for path,meta,digest,stock in target:
        d=run(path,a.workdir,strain_centroid=True)
        assert d['sha256']==digest
        row=meta['row'];assert abs(d['t']-row['t'])<1e-14
        for key in ('E','Z','P','D','H'):
            assert abs(d[key]-row[key])<1e-8*max(1.,abs(row[key])),(key,d[key],row[key])
        for key in ('E','Z','D','F0','gradient_B0_norm2','gram_anisotropic_norm2','gram_left_deviatoric','gram_misalignment','mixed_visc_pressure','mixed_visc_strain'):
            assert abs(d[key]-stock[key])<1e-8*max(1.,abs(stock[key])),(key,d[key],stock[key])
        # Exact stock components for isolated strain square, from prior accepted full-field audit.
        for value,ref in [(d['A_F'],stock['strain_fourth']/3),(d['A_G'],stock['gradient_A0_norm2'])]:
            assert abs(value-ref)<1e-8*max(1.,abs(ref)),(value,ref)
        d.update(native_row=row,native_reason=meta['reason'],native_checkpoint_sha256=digest,lane=a.lane,batch=a.batch,
            already_audited_full_stock=True,remaining_visc_after_quarter=stock['remaining_visc_after_quarter'])
        atomic(out/f"state_{row['step']:06d}.json",d)
        results.append(d)
        keys=('t','H','Pprime_direct','Hprime','F0','F0prime_direct','nonlinear_source','transport_comm','nl_pressure_joint','nl_deformation','nl_rotation',
                'joint_heat','mixed_visc_pressure','mixed_visc_strain','gradient_half_dot_direct','grad_transport_comm','grad_transport_strain','grad_nl_pressure_joint',
                'grad_nl_pressure_cubic','grad_nl_deformation','grad_nl_rotation','centroid_kappa_prime_direct','centroid_transport_comm','centroid_transport_strain',
                'centroid_nl_pressure_joint','centroid_nl_pressure_cubic','centroid_nl_deformation','centroid_nl_rotation','centroid_joint_heat','centroid_mixed_visc_pressure','centroid_mixed_visc_strain',
                'A_grad_direct','A_grad_pressure','A_grad_deformation','A_grad_rotation','A_grad_heat','A_grad_mixed','A_grad_transport_strain','A_centroid_prime_direct',
                'Pprime_residual','F0prime_residual','gradient_tangent_residual','gram_rate_residual','A_grad_residual','A_centroid_residual')
        print('SIGNED_REMAINING',json.dumps({k:d[k] for k in keys}),flush=True)
    atomic(out/'summary.json',results)
    keys=[k for k,v in results[0].items() if not isinstance(v,(dict,list))]
    with open(out/'summary.csv','w') as f:
        writer=csv.DictWriter(f,fieldnames=keys);writer.writeheader()
        for d in results:writer.writerow({k:d[k] for k in keys})
    print('COMPLETE',len(results),flush=True)
if __name__=='__main__':main()
