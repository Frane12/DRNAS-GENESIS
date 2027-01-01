import os,json,gzip,glob,zipfile
from pathlib import Path
root=Path(__file__).parent
os.chdir(root)
raw={}
for f in sorted(glob.glob('screen/*.json')+glob.glob('fine/*.json')):
 try:d=json.load(open(f))
 except ValueError:continue
 if not d['rows']:continue
 if d['rows'][-1]['t']<d['T']-1e-8 and d.get('termination')=='time horizon':d['termination']='partial computational checkpoint'
 raw[f]=d
with gzip.open('worst_replays_final.json.gz','wt',compresslevel=9) as f:json.dump(raw,f,separators=(',',':'),allow_nan=False)
with zipfile.ZipFile('DRNAS_najtezi_troosni_NS_full.zip','w',zipfile.ZIP_DEFLATED,compresslevel=9) as z:
 for k,d in raw.items():z.writestr(k,json.dumps(d,separators=(',',':'),allow_nan=False))
 for f in ['WORST_THREE_AXIS_NS.md','worst3d.py','energy_enstrophy_opt.py','mark_ic.py','compact_packet.py','plot_worst3d.py','DRNAS_najtezi_troosni_NS.png','ic/optimization.json','fluid3d/__init__.py','fluid3d/simultaneous/__init__.py','fluid3d/simultaneous/flow.py']:z.write(f)
 for f in sorted(glob.glob('ic/*.npz')):
  if f in ['ic/packet_box2.npz','ic/packet_box1_N96.npz']:continue # reproduce these from same compact_packet.py
  z.write(f)
with zipfile.ZipFile('DRNAS_najtezi_troosni_NS_full.zip') as z:assert z.testzip() is None
print('zip',os.stat('DRNAS_najtezi_troosni_NS_full.zip').st_size,'raw',os.stat('worst_replays_final.json.gz').st_size,'runs',len(raw))
