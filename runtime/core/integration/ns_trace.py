"""Bounded sampled NS data adapter. Samples never become continuum intervals.

The CSV importer is a local preparation CLI. The CORE worker receives inline
data only and runs under the Controller's shared deadline.
"""
import argparse
import csv
from fractions import Fraction as Q
import hashlib
import io
import json
from pathlib import Path
import re

MAX_SAMPLES = 2048
HEX = re.compile(r'[0-9a-f]{64}')
DECIMAL = re.compile(r'[+-]?\d{1,20}(?:\.\d{1,20})?(?:[eE][+-]?\d{1,2})?')


def need(ok, message):
    if not ok:
        raise ValueError(message)


def number(x):
    """Exact value of a printed measurement, not an error enclosure."""
    need(type(x) in (str,int) and len(str(x)) <= 48, 'bounded numeric string required')
    s = str(x)
    need(bool(DECIMAL.fullmatch(s) or re.fullmatch(r'[+-]?\d{1,20}/[1-9]\d{0,19}',s)),
         'finite decimal or rational required')
    value = Q(s)
    need(max(value.numerator.bit_length(),value.denominator.bit_length()) <= 384, 'numeric magnitude limit')
    return value


def digest(value):
    return hashlib.sha256(json.dumps(value,sort_keys=True,separators=(',',':'),
                                     ensure_ascii=False,allow_nan=False).encode()).hexdigest()


def parse(task):
    from .critical_bound import NAMES
    need(type(task) is dict and set(task)=={'domain','normalization','cases'}, 'sample task fields')
    need(task['domain']=='PERIODIC_2PI' and task['normalization']=='VOLUME_MEAN',
         'only periodic 2pi volume-mean data are supported; R3 requires a separate adapter')
    cases = task['cases']
    need(type(cases) is list and 2 <= len(cases) <= 32, '2..32 sampled cases')
    identifiers, groups, initial_states, sources, fingerprints = set(), {}, {}, {}, {}
    rows, parsed, count = [], [], 0
    for case in cases:
        need(type(case) is dict and set(case)=={'id','split','family_id','initial_condition_sha256',
              'source_sha256','viscosity','samples'}, 'sampled case fields')
        name, family, split = case['id'], case['family_id'], case['split']
        need(all(type(v) is str and 0 < len(v) <= 80 for v in (name,family)), 'case/family ID')
        need(name not in identifiers and split in ('train','holdout'), 'unique case ID and split')
        identifiers.add(name)
        nu = number(case['viscosity'])
        need(nu > 0, 'positive viscosity')
        for field in ('initial_condition_sha256','source_sha256'):
            need(type(case[field]) is str and HEX.fullmatch(case[field]), 'SHA-256 provenance required')
        # Both metadata grouping and actual measurement fingerprints are checked.
        # The origin of caller-supplied metadata remains an explicit premise.
        for registry,key in ((groups,family),(initial_states,case['initial_condition_sha256']),
                             (sources,case['source_sha256'])):
            need(registry.get(key,split)==split, 'train/holdout leakage: shared family, initial condition or source')
            registry[key] = split
        samples = case['samples']
        need(type(samples) is list and 2 <= len(samples) <= 512, '2..512 samples per case')
        count += len(samples)
        need(count <= MAX_SAMPLES, 'sample count limit')
        previous, data = None, []
        for sample in samples:
            required = {'t','Z','P','D','features'}
            need(type(sample) is dict and required <= set(sample)
                 and not set(sample)-required-{'E','peak','high_enstrophy_fraction'}, 'sample fields')
            t,z,p,d = (number(sample[k]) for k in ('t','Z','P','D'))
            need(t>=0 and (previous is None or t>previous) and z>0 and d>=0,
                 'increasing sample times, Z>0 and D>=0 required')
            previous = t
            features = sample['features']
            need(type(features) is dict and set(features)<=set(NAMES)-{'nu'}, 'invalid sampled features')
            values = {k:number(v) for k,v in features.items()}
            need(all(v>0 for v in values.values()), 'features must be positive')
            values['nu'] = nu
            optional = {k:number(sample[k]) for k in ('E','peak','high_enstrophy_fraction') if k in sample}
            need(all(v>=0 for v in optional.values()), 'negative measurement')
            need(optional.get('high_enstrophy_fraction',Q(0))<=1, 'invalid high-mode fraction')
            rate = p-d
            label = 'GROWTH' if rate>0 else 'DECAY' if rate<0 else 'UNRESOLVED'
            row = dict(t=t,Z=z,P=p,D=d,rate=rate,label=label,values=values,**optional)
            data.append(row)
            rows.append(dict(case=name,split=split,label=label,values={k:(v,v) for k,v in values.items()}))
        # Canonical rational normalization prevents 1.0 versus 1 from hiding a duplicate.
        physical = [[str(r[k]) for k in ('t','Z','P','D')] for r in data]
        fingerprint = digest({'nu':str(nu),'measurements':physical})
        need(fingerprints.get(fingerprint,split)==split, 'train/holdout leakage: duplicate measurements')
        fingerprints[fingerprint] = split
        parsed.append(dict(id=name,split=split,family_id=family,nu=nu,samples=data,
                           source_sha256=case['source_sha256'],measurement_sha256=fingerprint))
    need({c['split'] for c in parsed}=={'train','holdout'}, 'both train and holdout required')
    return parsed, rows


def analyze(task):
    from .critical_bound import discover, discovery_diagnostics
    parsed, rows = parse(task)
    reports, followups = {}, []
    for case in parsed:
        data, nu = case['samples'], case['nu']
        log_integral = Q(0)
        log_max = Q(0)
        events, residuals = [], []
        last_sign = None
        for r in data:
            if r['label'] != 'UNRESOLVED':
                if last_sign and r['label'] != last_sign['label']:
                    events.append({'time_bracket':[last_sign['t'],r['t']],
                                   'event':'SAMPLED_RETURN_TO_GROWTH' if r['label']=='GROWTH' else 'SAMPLED_TURNOVER'})
                last_sign = r
        for a,b in zip(data,data[1:]):
            dt = b['t']-a['t']
            log_integral += dt*(a['rate']/a['Z']+b['rate']/b['Z'])/2
            log_max = max(log_max,log_integral)
            defect = b['Z']-a['Z']-dt*(a['rate']+b['rate'])/2
            relative = abs(defect)/max(a['Z'],b['Z'])
            residual = {'t':[a['t'],b['t']], 'enstrophy_trapezoid_defect':defect,
                        'relative_enstrophy_defect':relative}
            if 'E' in a and 'E' in b:
                residual['energy_trapezoid_defect'] = b['E']-a['E']+nu*dt*(a['Z']+b['Z'])
            residuals.append(residual)
            if case['split']=='train':
                followups.append({'case':case['id'],'t':residual['t'],
                                  'priority':relative,'reason':'CHECK_TIME_STEP_AND_BALANCE',
                                  'scope':'training data diagnostic; not an error certificate'})
        if case['split']=='train':
            for event in events:
                followups.append({'case':case['id'],'t':event['time_bracket'],'priority':Q(0),
                                  'reason':'REFINE_SIGN_CHANGE','scope':'training samples only'})
        high_modes = [r['high_enstrophy_fraction'] for r in data if 'high_enstrophy_fraction' in r]
        reports[case['id']] = {
            'split':case['split'],'family_id':case['family_id'],'sample_count':len(data),
            'source_sha256':case['source_sha256'],'measurement_sha256':case['measurement_sha256'],
            'time':[data[0]['t'],data[-1]['t']], 'events':events,
            'sampled_log_growth_trapezoid':log_integral,'sampled_log_prefix_max':log_max,
            'max_relative_enstrophy_defect':max(r['relative_enstrophy_defect'] for r in residuals),
            'balance_residuals':residuals,
            'high_mode_fraction_max':max(high_modes) if high_modes else None,
            'high_mode_samples':len(high_modes),
            'time_enclosure':'NOT_CERTIFIED', 'quadrature_error':'NOT_BOUNDED',
            'measurement_error':'NOT_BOUNDED',
        }
    trained = discover(rows)
    for candidate in trained:
        candidate['status'] = {'FINITE_HOLDOUT_SUPPORTED':'FINITE_SAMPLED_HOLDOUT_SUPPORTED',
                               'REFUTED_ON_SUPPLIED_WINDOWS':'REFUTED_ON_SAMPLES'}.get(candidate['status'],candidate['status'])
    followups.sort(key=lambda x:(x['reason']!='REFINE_SIGN_CHANGE',-x['priority'],x['case'],x['t'][0]))
    return {'status':'UNKNOWN','scope':'sampled periodic NS observations; not continuum enclosures',
            'physical_validation':False,'global_regularity':'OPEN','memory':{'write':'NOT_STORED'},
            'input_sha256':digest(task),'interval_source':'NONE_SAMPLES_ONLY',
            'split_audit':{'family_overlap':False,'initial_condition_overlap':False,
                           'source_overlap':False,'duplicate_measurements':False,
                           'metadata_origin_verified':False},
            'cases':reports,'candidates':trained,'next_experiments':followups[:8],
            'discovery_diagnostics':discovery_diagnostics(rows),
            'open_obligations':['WHOLE_TIME_WINDOW_ENCLOSURES','SPATIAL_CONTINUUM_ERROR',
                                'ARBITRARY_INITIAL_DATA','INFINITE_TIME_OR_TERMINAL_TAIL']}


def import_csv(path, metadata):
    """Import actual global measurements; never substitute peak contributions."""
    path = Path(path)
    need(path.stat().st_size<=2_000_000, 'CSV exceeds 2 MB')
    raw = path.read_bytes()
    reader = csv.DictReader(io.StringIO(raw.decode('utf-8')))
    required = {'t','Z_mean','P_mean','D_mean'}
    need(reader.fieldnames is not None and required<=set(reader.fieldnames),
         'global Z_mean, P_mean and D_mean required; local stretch/viscous are not substitutes')
    need(len(reader.fieldnames)==len(set(reader.fieldnames)), 'duplicate CSV columns')
    samples = []
    for row in reader:
        need(None not in row and all(v is not None for v in row.values()), 'malformed CSV row')
        sample = dict(t=row['t'],Z=row['Z_mean'],P=row['P_mean'],D=row['D_mean'],features={})
        for source,target in (('E_mean','E'),('peak_grid','peak'),('high_enstrophy_fraction','high_enstrophy_fraction')):
            if source in row and row[source]!='':
                sample[target] = row[source]
        for source,target in (('r50','r'),('h50','h'),('circ50','Gamma'),('max_speed','U')):
            if source in row and row[source]!='':
                value = abs(number(row[source])) if target=='Gamma' else number(row[source])
                if value>0:
                    sample['features'][target] = str(value)
        samples.append(sample)
        need(len(samples)<=512,'CSV sample limit')
    return dict(metadata,source_sha256=hashlib.sha256(raw).hexdigest(),samples=samples)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--manifest',type=Path,required=True,help='Local JSON list of CSV paths and case metadata')
    p.add_argument('--out',type=Path,required=True)
    args = p.parse_args()
    need(args.manifest.stat().st_size<=100_000,'manifest size limit')
    entries = json.loads(args.manifest.read_text())
    need(type(entries) is list and 2<=len(entries)<=32,'2..32 CSV entries')
    cases = []
    for entry in entries:
        need(type(entry) is dict and set(entry)=={'csv','id','split','family_id','initial_condition_sha256','viscosity'},'manifest entry fields')
        cases.append(import_csv(args.manifest.parent/entry['csv'],{k:v for k,v in entry.items() if k!='csv'}))
    task = dict(domain='PERIODIC_2PI',normalization='VOLUME_MEAN',cases=cases)
    parse(task)
    proposal = {'schema_version':'1.0','action':'execute','user_message':'Analiziraj uzorkovane NS bilance.',
                'summary':'Vremenske bilance i provjera pragova na odvojenim početnim uvjetima.',
                'assumptions':['Mjerenja su diskretni uzorci; pogreška kontinuuma nije omeđena.'],
                'task':{'kind':'critical_bound','task':{'sampled_traces':task}}}
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(proposal,ensure_ascii=False,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'cases':len(cases),'proposal_sha256':digest(proposal),'status':'SAMPLES_ONLY'}))


if __name__=='__main__':
    main()
