"""Reviewed adapters only. Other indexed archives remain reference material."""
import json
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def py(name):return {'argv':['@python',name]}
def cc(source,target):return {'argv':['g++','-std=c++17','-O2',source,'-o',target]}
def exe(name,stdin,stdout):return {'argv':['./'+name],'stdin':stdin,'stdout':stdout}

ADAPTERS={
 'ym123_generator_teorija':dict(title='YM123 · generator i sinteza izraza',cwd='YM123',steps=[py('run.py')],products=['results.json','trajectory.csv'],requirements=['numpy','scipy','sympy'],audit='generator'),
 'ym124_mehanizam':dict(title='YM124 · rekonstrukcija brijega i opruge',cwd='YM124',steps=[cc('search.cpp','search'),{'argv':['./search'],'stdout':'results.csv'},py('verify.py')],products=['results.csv','audit.json','tolerances.csv','cam_profile.csv'],requirements=['numpy','scipy','sympy','mpmath','pandas'],audit='mechanism'),
 'energy03':dict(title='ENERGY03 · toplinsko prikupljanje energije',cwd='.',steps=[py('energy03.py'),py('verify.py')],products=['results.json','designs.csv','holdout.csv','verification.json'],requirements=['numpy','scipy'],audit='thermal'),
 'ym118_ucenje_iz_pogresaka':dict(title='YM118 · korekcije iz reziduala',cwd='.',steps=[py('run.py'),py('phase_transfer.py')],products=['summary.json','phase_summary.json','holdout_symmetric.csv','holdout_asymmetric.csv','holdout_loss_and_asymmetry.csv','holdout_incoherent.csv','holdout_complex_characteristic_impedance.csv','holdout_phase_averaged.csv'],requirements=['numpy','sympy'],audit='repair'),
 'ym118_adaptivna_rekurzija':dict(title='YM118 · adaptivni razvoj i granica pogreške',cwd='.',steps=[cc('previous/engine.cpp','old_engine'),exe('old_engine','previous/input.txt','replay.csv'),cc('engine.cpp','engine'),py('test.py')],products=['replay.csv','results.csv','adaptation.csv','certificates.json','tasks.json'],requirements=['numpy','scipy','sympy','mpmath'],audit='recurrence',system_requirements=['g++','Boost headers']),
 'ym117_prijenos_metoda':dict(title='YM117 · prijenos baze metoda',cwd='.',steps=[py('prepare.py'),cc('engine.cpp','engine'),exe('engine','input.txt','results.csv'),exe('engine','input.txt','repeat.csv'),py('verify.py')],products=['basis.json','input.txt','tasks.json','results.csv','repeat.csv','audit.csv'],requirements=['numpy','sympy','mpmath'],audit='transfer'),
 'ym122_optimalna_pretvorba':dict(title='YM122 · grupiranje termoelektričnih modula',cwd='YM122',steps=[py('run.py'),py('audit_bypass.py')],products=['summary.json','bypass_summary.json','holdout.csv','partition_audit.csv','system_sweep.csv','bypass_sweep.csv'],requirements=['numpy','scipy','sympy'],audit='conversion'),
 'ym122_fizikalno_povezivanje':dict(title='YM122 · povezivanje potencijala i optički model',cwd='.',steps=[py('run.py'),py('gaussian.py'),py('verify.py')],products=['summary.json','gaussian_summary.json','verification.json','matches.csv','gravity.csv','optical.csv','gaussian.csv'],requirements=['numpy','scipy','sympy','mpmath'],audit='optics'),
 'k12_ew2_i_konvencije':dict(title='K12 · EW2 i konvencije masa',cwd='DRNAS_K12',steps=[py('run.py')],products=['results.json'],requirements=['numpy','scipy','mpmath'],audit='ew',uses_archived_inputs=['Nested K10 hadronic/QCD kernel is fixed input; not recomputed by this adapter'])
}

def index():return json.loads((ROOT/'component_index.json').read_text())
def lookup(key):
    e=next((x for x in index()['components'] if x['id']==key),None)
    if e is None:raise ValueError('unknown component')
    if key not in ADAPTERS:raise ValueError('component is catalogued only; no reviewed executable adapter')
    return e,ADAPTERS[key]
def list_components():
    return [{'id':e['id'],'title':ADAPTERS.get(e['id'],{}).get('title',e['filename']),
      'state':'EXECUTABLE_ADAPTER' if e['id'] in ADAPTERS else 'REFERENCE_ONLY',
      'source_version':e['version_id'],'sha256':e['sha256']} for e in index()['components']]
def plan():return [{'id':'update_'+k,'kind':'component','component':k} for k in ADAPTERS]
