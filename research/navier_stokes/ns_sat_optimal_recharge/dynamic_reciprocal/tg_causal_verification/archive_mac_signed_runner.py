"""Read-only signed reconstruction of actual selected MAC crossing snapshots."""
from pathlib import Path
import argparse,csv,json,math,os,re
import numpy as np
from archive_signed_sources import run,sha
from tg_mac import MAC,align_project,reconstruct

def atom(path,d):
    tmp=path.with_suffix('.tmp');tmp.write_text(json.dumps(d,indent=2));tmp.replace(path)
def rows(p):
    with open(p) as f:return list(csv.DictReader(f))
def near(x,t):return abs(float(x['t'])-t)
def cross_brackets(rs,key):
    return [{'left':float(a['t']),'right':float(b['t']),'H_left':float(a[key]),'H_right':float(b[key]),'step_left':int(a['step']),'step_right':int(b['step'])}
            for a,b in zip(rs,rs[1:]) if float(a[key])>0>=float(b[key])]
def main():
    p=argparse.ArgumentParser();p.add_argument('input');p.add_argument('output');p.add_argument('--workdir',default='.');p.add_argument('--artifact-id',required=True,type=int);a=p.parse_args()
    roots=list(Path(a.input).rglob('summary.json'));assert len(roots)==1,roots
    root=roots[0].parent;out=Path(a.output);out.mkdir(parents=True,exist_ok=True)
    manifest=json.loads((root/'SHA256.json').read_text())
    def verify(path):
        actual=sha(path);assert actual==manifest[path.name],(path.name,actual,manifest[path.name]);return actual
    for name in ('summary.json','diagnostics.csv','native_steps.csv'):verify(root/name)
    summary=json.loads((root/'summary.json').read_text());diag=rows(root/'diagnostics.csv');native=rows(root/'native_steps.csv');n=int(summary['n'])
    assert summary['status']=='complete' and abs(summary['t']-8)<1e-8
    native_by_step={int(r['step']):r for r in native};diag_by_step={int(r['step']):r for r in diag}
    deep=[r for r in diag if (root/f"field_{int(r['step']):06d}.npz").is_file()]
    nb=cross_brackets(native,'H_MAC');cb=cross_brackets(diag,'H');fb=cross_brackets(deep,'H')
    selected={}
    def addfile(p,why):
        p=root/p;assert p.is_file(),p
        if p.name.startswith('crossing_left_'):
            same_step=root/p.name.replace('crossing_left_','field_')
            if same_step.is_file():p=same_step
        selected.setdefault(p,[]).append(why)
    # Closest actual later positive→negative crossing to t=5; retain both native states.
    if nb:
        c=min(nb,key=lambda b:abs(b['right']-5))
        addfile(f"crossing_left_{c['step_left']:06d}.npz",'native crossing left')
        addfile(f"field_{c['step_right']:06d}.npz",'native crossing right')
    # Continuum reconstruction bracket with actual full fields; sampled bracket separately.
    if fb:
        c=min(fb,key=lambda b:abs(b['right']-5))
        addfile(f"field_{c['step_left']:06d}.npz",'full saved reconstructed crossing left')
        addfile(f"field_{c['step_right']:06d}.npz",'full saved reconstructed crossing right')
    for target in (5.,5.5,6.):
        x=min(deep,key=lambda r:near(r,target));addfile(f"field_{int(x['step']):06d}.npz",f'nearest actual field to {target:g}')
    plan=dict(artifact_id=a.artifact_id,n=n,dt=summary['dt'],summary_sha256=manifest['summary.json'],diagnostics_sha256=manifest['diagnostics.csv'],
        native_crossings=nb,reconstructed_sampled_crossings=cb,reconstructed_saved_field_crossings=fb,selected={x.name:y for x,y in selected.items()},
        note='Actual existing saved native face fields + independently re-aligned projected Fourier reconstruction. No new integration.')
    atom(out/'plan.json',plan);print('AUDIT_PLAN',json.dumps(plan),flush=True)
    result=[]
    for path,reason in sorted(selected.items(),key=lambda z:int(re.search(r'(\d+)\.npz$',z[0].name).group(1))):
        digest=verify(path);step=int(re.search(r'(\d+)\.npz$',path.name).group(1));nr=native_by_step[step]
        with np.load(path) as f:
            u=f['u_faces'];U=f['u'];stored_p=f['p_MAC'];t=float(f['t']);assert int(f['n'])==n
            assert abs(float(f['dt'])-summary['dt'])<1e-14 and abs(float(f['nu'])-.01)<1e-14
        assert abs(float(nr['t'])-t)<1e-10
        g=MAC(n,2);tangent=g.tangent(u);native_check=g.native(u,tangent)
        # Recomputed discrete Poisson pressure and face alignment from saved native fields.
        precomputed=tangent[1]
        assert np.max(np.abs(precomputed-stored_p))<1e-9*max(1.,np.max(np.abs(precomputed)))
        f,k,q,aligned,Pmac,alignment=align_project(g,u,stored_p)
        recon_rel=float(np.linalg.norm(U-aligned)/max(np.linalg.norm(aligned),1e-300))
        assert recon_rel<1e-12
        for key in ('E_MAC','Z_MAC','P_MAC','D_MAC','H_MAC'):
            assert abs(native_check[key]-float(nr[key]))<1e-9*max(1.,abs(float(nr[key]))),(key,native_check[key],nr[key])
        # Only native crossing-left may not have a deep common diagnostics row.
        dr=diag_by_step.get(step) if path.name.startswith('field_') else None
        deep_meta=dr if dr is not None else reconstruct(g,u,stored_p,False)
        d=run(path,a.workdir,rectangular=True,strain_centroid=True)
        for key in ('E','Z','P','D','H'):
            assert abs(d[key]-float(deep_meta[key]))<1e-8*max(1.,abs(float(deep_meta[key]))),(key,d[key],deep_meta[key])
        for original,key in [('F0','F0'),('GB','gradient_B0_norm2')]:
            if deep_meta.get(original) not in ('',None):assert abs(d[key]-float(deep_meta[original]))<1e-8*max(1.,abs(float(deep_meta[original]))),(key,d[key],deep_meta[original])
        d.update(native_step=step,selected_reason=reason,artifact_id=a.artifact_id,checkpoint_sha256=digest,alignment_reproduction_rel_L2=recon_rel,
            native_pressure_replay_max=float(np.max(np.abs(precomputed-stored_p))),native_diagnostics=native_check,native_row=nr,
            native_projection_metadata=alignment,original_common_diagnostics=deep_meta,
            pressure_reconstruction_rel_L2=(float(deep_meta['pressure_reconstruction_rel_L2']) if deep_meta.get('pressure_reconstruction_rel_L2') not in ('',None) else None))
        result.append(d);atom(out/(path.stem+'.json'),d)
        keys=('t','H','P','D','Hprime','Pprime_stretch','Pprime_pressure','Pprime_visc_curl','Pprime_visc_strain','Dprime','F0','F0prime_direct','nonlinear_source','joint_heat','mixed_visc_pressure','mixed_visc_strain','gram_anisotropic_norm2','gram_normprime_half_deformation','gram_normprime_half_rotation','gram_normprime_half_pressure','gram_normprime_half_viscosity','gradient_B0_norm2','gradient_half_dot_direct','centroid_kappa_prime_direct','A_G','A_grad_direct','A_grad_pressure','A_grad_deformation','A_grad_rotation','A_grad_heat','A_grad_mixed','A_grad_transport_strain','A_centroid','A_centroid_prime_direct','A_centroid_pressure','A_centroid_deformation','A_centroid_rotation','A_centroid_heat','A_centroid_mixed','A_centroid_transport_strain','Pprime_residual','F0prime_residual','gram_rate_residual','gradient_tangent_residual','A_grad_residual','A_centroid_residual')
        print('MAC_SIGNED_AUDIT',json.dumps({'step':step,'H_MAC':native_check['H_MAC'],'reason':reason,**{k:d[k] for k in keys}}),flush=True)
        del u,U,stored_p,tangent,precomputed,f,k,q,aligned,Pmac
    result.sort(key=lambda d:d['t']);atom(out/'summary.json',result)
    keys=[key for key,v in result[0].items() if not isinstance(v,(dict,list))]
    with open(out/'summary.csv','w') as f:
        writer=csv.DictWriter(f,fieldnames=[*keys,'H_MAC','J_MAC','E_MAC']);writer.writeheader()
        for d in result:writer.writerow({**{k:d[k] for k in keys},**{k:float(d['native_row'][k]) for k in ('H_MAC','J_MAC','E_MAC')}})
    # Actual energy/J changes across saved intervals only (native and sampled reconstructed).
    intervals=[]
    for d,e in zip(result,result[1:]):
        intervals.append(dict(t_left=d['t'],t_right=e['t'],native_energy_loss=float(d['native_row']['E_MAC'])-float(e['native_row']['E_MAC']),
          native_delta_J=float(e['native_row']['J_MAC'])-float(d['native_row']['J_MAC']),reconstructed_energy_loss=d['E']-e['E']))
    atom(out/'actual_interval_costs.json',intervals)
    import matplotlib;matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    tt=[d['t'] for d in result]
    fig,axes=plt.subplots(4,1,figsize=(11,15),sharex=True)
    axes[0].plot([float(r['t']) for r in diag],[float(r['H']) for r in diag],label='sampled continuum reconstructed H')
    axes[0].plot([float(r['t']) for r in native],[float(r['H_MAC']) for r in native],label='native MAC H')
    axes[0].scatter(tt,[d['H'] for d in result],color='k',label='actual signed fields')
    groups=[('Pprime_stretch','Pprime_pressure','Pprime_visc_curl','Pprime_visc_strain','Hprime'),('A_grad_pressure','A_grad_deformation','A_grad_rotation','A_grad_heat','A_grad_mixed','A_grad_transport_strain','A_grad_direct'),('A_centroid_pressure','A_centroid_deformation','A_centroid_rotation','A_centroid_heat','A_centroid_mixed','A_centroid_transport_strain','A_centroid_prime_direct')]
    for ax,group in zip(axes[1:],groups):
        for k in group:ax.plot(tt,[d[k] for d in result],marker='o',label=k)
        ax.set_yscale('symlog',linthresh=1e-4)
    for ax in axes:ax.axhline(0,color='k',linewidth=.5);ax.legend(fontsize=7);ax.grid(alpha=.2)
    axes[0].set_xlim(min(tt)-.1,max(tt)+.1);axes[-1].set_xlabel('Actual saved time')
    fig.suptitle(f'TG MAC {n}³, Δt={summary["dt"]}, common instantaneous source attribution');fig.tight_layout();fig.savefig(out/'MAC-signed-sources.png',dpi=150)
    print('COMPLETE',len(result),flush=True)
if __name__=='__main__':main()
