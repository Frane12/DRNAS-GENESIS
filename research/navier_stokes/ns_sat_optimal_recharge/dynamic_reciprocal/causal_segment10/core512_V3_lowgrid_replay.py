# Same frozen field, same actual integrands; deliberately below certified degree.
from pathlib import Path
src=Path(__file__).with_name('core512_V3_certified_representative.py').read_text()
import json
rows=[]
for N0 in (24,40,56,72):
    code=src.replace('m=171; N=350',f'm=171; N={N0}')
    code=code.replace('assert err<F(1,10**12) and N>2*m+6','assert err<F(1,10**12)')
    code=code.replace("'quadrature_difference_bound':str(err)","'quadrature_difference_bound':None")
    code=code.replace("'quadrature_difference_preview':float(err)","'quadrature_difference_preview':None")
    code=code.replace("'diagnosis_pass':bool(abs(sums[0]-sums[1])+LD('5.1e-11')<LD('1e-10'))","'diagnosis_pass':None")
    ns={'__file__':str(Path(__file__))};exec(compile(code,'<low-grid direct replay>','exec'),ns)
    rows.append(ns['out'])
Path('core512_V3_lowgrid_replay.json').write_text(json.dumps(rows,indent=2))
print('CORE512_V3_LOWGRID_REPLAY '+json.dumps(rows))
