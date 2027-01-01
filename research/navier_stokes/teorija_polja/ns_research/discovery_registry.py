"""Read-only registry of scoped observations and previously reviewed R³ classes."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]
THEORY = HERE.parent/'sustavi_4_0/systems_adversarial'
BUNDLE = THEORY/'r3_multiband_core'
# Human-reviewed analytical premises for THIS class only. This is a source binding,
# not a machine proof of the PDE derivation. No submitted PASS flag is sufficient.
REVIEWED = {
    'R3_HELICAL_SHELL_CORE_CLASSES.md':'fa05d88da10499f7ca3f54cf62a66e53f17dd9d2ebcef3b1d06f12d564204425',
    'R3_MULTIBAND_HELICAL_CORE_EXPANSION.md':'a7b129cda94f12264fe1d234142380699a55d9cd9d12e6dc7834ae4659e23d46',
    'r3_multiband_core/r3_multiband_core.py':'b869e42803ce8bd68287935b2f8b6ffe4efb904e8ce98dd50b8a976783a734e6',
    'r3_multiband_core/replay_certificates.py':'0f19e89f3abbf3a056e17e1f010da87f4ef6390e64994958f0b8159dbfadc7e5',
}
CERTS = 'f684d804fa8af6824479e3ffcc0dc16c08b9a5617382835a76287affd73b5115'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def prior():
    files = sorted((BUNDLE/'certificates').glob('*.json'))
    require(len(files)==21 and hashlib.sha256(b''.join(p.read_bytes() for p in files)).hexdigest()==CERTS,
            'historical bundle differs')
    require(all(digest(THEORY/name)==sha for name,sha in REVIEWED.items()),'unreviewed analysis or kernel')
    core = REPO/'runtime/core'
    env = dict(os.environ,PYTHONPATH=os.pathsep.join(map(str,[core, core/'physics/genesis_bundle/DRNAS_GENESIS_0_13'])))
    env.pop('PYTHONOPTIMIZE',None)
    output = subprocess.run([sys.executable,'-B',str(BUNDLE/'replay_certificates.py')],env=env,cwd=BUNDLE,
                            capture_output=True,text=True,timeout=240,check=True)
    records = {}
    for path in files:
        d = read(path)
        case = d['verdict']['case']['id']
        status = d['verdict']['status']
        require(case==path.stem and case not in records and status in {'PASS','UNKNOWN'}
                and d['task']['source']['domain']=='R3'
                and d['task']['source']['norms']=='full_chi_euclidean'
                and case+' '+status in output.stdout.splitlines(),'class or rational replay mismatch')
        records[case] = dict(status=status,sha256=digest(path))
    return dict(id='CORE-R3-MULTIBAND-HELICAL-SAFE-v1',scope='EXISTING_CLASSES_ONLY',
                full_frequency_premises=REVIEWED,certificate_bundle=CERTS,records=records)


def registry(campaign,cartesian):
    receipt = read(campaign.parent/'result.json')
    audit = campaign.parent/'campaign-audit.json'
    result = read(campaign/'results.json')
    require(receipt['job_state']=='COMPLETED' and receipt['proof_memory'] is False
            and receipt['summary']==result and digest(audit)==receipt['audit_sha256']
            and read(audit)['status']=='PASS' and result['proof'] is False and not result['verified_claims']
            and result['R3']['status']=='UNKNOWN' and result['regularity_all_data']=='OPEN',
            'unverified numerical evidence')
    require(digest(campaign/'manifest.json')==receipt['manifest_sha256'] and
            all(digest(campaign/k)==v for k,v in read(campaign/'manifest.json')['files'].items()),
            'modified campaign')
    comparison = read(cartesian/'results.json')
    require(comparison['model']==digest(campaign/'frozen.json') and comparison['proof'] is False
            and all(digest(cartesian/k)==v for k,v in comparison['raw'].items()),'Cartesian mismatch')
    # A warning changes the resolution request. It cannot certify or refute an R³ property.
    members = {k:v['status'] for k,v in result['tests'].items()}
    members.update({'cartesian/'+k:v['gate']['status'] for k,v in comparison['tests'].items()})
    resolution = [k for k,v in members.items() if v=='REFINE']
    for k,item in result['rollouts'].items():
        if max(item['max_tail'].values())>.01:
            resolution.append('rollout/'+k)
    rows = {k:('UNKNOWN' if v=='REFINE' else v) for k,v in members.items()}
    require(set(rows.values())<={'PASS','UNKNOWN','REFUTED'},'unknown classification')
    return dict(schema='DRNAS_DISCOVERY_REGISTRY_2',regularity_all_data='OPEN',verified_new_claims=[],
                T3=dict(id='T3-DISCOVERY-2',predicate='frozen correction improves on R0',
                        models=digest(campaign/'frozen.json'),records=rows,refine=resolution,
                        audit=digest(audit),benchmark=digest(cartesian/'results.json')),
                R3_discovery=dict(status='UNKNOWN',reason='No continuum premises or all-frequency certificate'),
                R3_prior=prior())


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('campaign','cartesian','out'):
        parser.add_argument(name,type=Path)
    args = parser.parse_args()
    result = registry(args.campaign,args.cartesian)
    with args.out.open('x') as out:
        json.dump(result,out,indent=2,ensure_ascii=False)
        out.write('\n')
