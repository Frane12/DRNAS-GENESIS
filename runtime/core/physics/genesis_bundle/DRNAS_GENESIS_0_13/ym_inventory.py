"""Inventory of visible library names + materialized archive content. No proof import."""
import csv,hashlib,json,re,zipfile
from pathlib import Path
R=Path(__file__).resolve().parent; A=R.parent/'research_archive';D=A/'ym'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
names=(A/'ym_library_inventory_names.txt').read_text().splitlines()
assert len(names)==len(set(names))==165
native={'DRNAS_YM55_Yang_Mills_i_memorija.zip':('YM55','ym_su2'),'DRNAS_YM95_CPP_paket.zip':('YM95',''),'DRNAS_YM110_autonomni_automat.zip':('YM110',''),'DRNAS_YM118_ucenje_iz_pogresaka.zip':('YM118',''),'DRNAS_YM127_univerzalna_jezgra.zip':('YM127','ym_dimension'),'DRNAS_YM128_nelokalna_gravitacija.zip':('YM128','ym_static_mixture'),'DRNAS_YM130_adaptivno_istrazivanje.zip':('YM130','ym_hamiltonian'),'DRNAS_YM139_gravitacijska_sprega.zip':('YM139','ym_tidal')}
rows=[];nested=[];found=set();direct=set();pins={}
for name in names:
 match=re.match(r'(?:DRNAS[-_]?)?YM(\d+)',name)
 if match:direct.add(int(match.group(1)))
 p=D/name;row={'library_name':name,'direct_zip_number':int(match.group(1)) if match else '', 'state':'LIBRARY_NAME_ONLY','sha256':'','size_bytes':'','members':'','native_replay':'','scoped_nhc_route':''}
 if p.is_file():
  h=sha(p);pins[name]=h;row.update(state='ARCHIVED_NOT_EXECUTED',sha256=h,size_bytes=p.stat().st_size)
  with zipfile.ZipFile(p) as z:
   row['members']=len(z.infolist())
   for f in z.namelist():
    if f.lower().endswith('.zip'):
     n=re.search(r'(?:DRNAS[-_]?)?YM(\d+)',Path(f).name,re.I)
     if n:found.add(int(n.group(1)))
     nested.append({'parent':name,'member':f,'ym_number':int(n.group(1)) if n else None,'state':'NESTED_NOT_EXECUTED'})
  if name in native:
   module,route=native[name];report=json.loads((R/(module.lower()+'_native_result.json')).read_text());row.update(state='NATIVE_REPLAY_'+report['research_state'],native_replay=module,scoped_nhc_route=route)
 elif any(item['member']==name for item in nested):row['state']='NESTED_ARCHIVE_NOT_EXECUTED'
 rows.append(row)
# Nested archive availability may be discovered after direct row; distinguish names from actual bytes.
for row in rows:
 if row['state']=='LIBRARY_NAME_ONLY' and any(Path(x['member']).name==row['library_name'] for x in nested):row['state']='NESTED_ARCHIVE_NOT_EXECUTED'
with (A/'ym_inventory.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
(A/'ym_nested_inventory.json').write_text(json.dumps(nested,indent=2))
summary={'direct_library_zip_names':len(rows),'distinct_direct_ym_numbers':len(direct),'materialized_top_level_archives':len(pins),'nested_zip_entries':len(nested),'numbers_seen_in_direct_or_nested_names':len(direct|found),'numbers_not_seen_in_direct_or_inspected_nested_names':[i for i in range(1,140) if i not in direct|found],'native_modules':len(native),'native_completed':sum(r['state']=='NATIVE_REPLAY_COMPLETED' for r in rows),'ym_scoped_nhc_routes':sum(bool(r['scoped_nhc_route']) for r in rows),'note':'Visible Library metadata snapshot with DRNAS_YM, DRNAS-YM, YM-number and YangMills filenames, not a proof of completeness of all historical files. Nested contents are listed, not recursively verified. Raw memory and documents not promoted.'}
(A/'ym_inventory_summary.json').write_text(json.dumps(summary,indent=2));(R/'ym_archive_pins.json').write_text(json.dumps(pins,indent=2));print(json.dumps(summary,indent=2))
