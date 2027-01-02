"""Small offline comparison. Values come only from the joint archive."""
import csv
import gzip
import json
from pathlib import Path
import sys
import numpy as np


def export(root,dest):
    book=json.loads((root/'registry.json').read_text())
    panel={}
    for name in book['groups']['K5']['lanes']:
        seq=json.loads(gzip.decompress((root/(name+'.json.gz')).read_bytes()))['rows']
        series=[]
        for row in seq:
            d=row['view']
            a=d['axes'][0]
            m=a['motion']
            b=d['spectral']
            gate=d['rotation_gate'][0]
            pencil=row['miller']['moving']
            resolved=pencil.get('block')==1
            series.append(dict(t=d['t'],relative=a['relative'],slope=max(a['slope_block']),
                    rho=a['oblique']['rho'],capacity=a['capacity'],tailD=d['tailD'],
                    R=pencil['R'][0][0] if resolved else None,
                    R_diagonal=sum(pencil['gram'][i][i][0][0] for i in range(4)) if resolved else None,
                    R_adv_p=2*pencil['gram'][0][1][0][0] if resolved else None,
                    without_projection_and_label=gate['without_residuals'][-1],
                    rotation_threshold=gate['threshold'],speed2=m['speed2'],
                    separate_squares=float(np.trace(m['gram'])),pressure_advection=2*m['gram'][0][1],
                    core=d['rate'][0],near=d['rate'][1],other=d['rate'][2],
                    band=b['G'],self=b['self'],mixed=b['mixed'],outside=b['outside_pair'],
                    viscosity=b['viscous'],moving_boundary=b['boundary'],tail=d['tail']))
        panel[name]=series
    with (dest/'miller.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=['control',*series[0]],lineterminator='\n')
        writer.writeheader()
        for name,rows in panel.items():
            writer.writerows(dict(control=name,**row) for row in rows)
    (dest/'miller.html').write_text(PAGE.replace('PANEL',json.dumps(panel,allow_nan=False)))


PAGE="""<!doctype html><html lang="hr"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>JOJO / Miller · CORE 0.44</title>
<style>
body{background:#f4f3ec;color:#162f38;font:16px/1.5 system-ui;margin:auto;max-width:980px;padding:24px}
h1,h2{font:normal 40px Georgia,serif;margin:14px 0}h2{font-size:23px}
header{border-top:5px solid #163f41;padding-top:10px;letter-spacing:2px;font-size:13px}
nav,section{padding:16px;background:#fffefa;margin:12px 0;border-radius:10px}
nav{display:flex;flex-wrap:wrap;gap:12px;align-items:center;background:#163f41;color:white;position:sticky;top:0}
select,input{font:inherit;accent-color:#e19056}input{flex:1}
svg{display:block;width:100%}#values{display:flex;flex-wrap:wrap;gap:24px}b{display:block;font-size:21px}
small{font-size:14px}em{color:#8f3925;font-style:normal;font-weight:bold}
</style>
<header>DRNAS CORE 0.44.0 · JOJO / MILLER · K5</header>
<h1>Može li rast promijeniti smjer dok jezgra slabi?</h1>
<p>U t = 0,325 na svim kontrolama najbrža relativna stopa jezgre pozitivna je, dok je trag G′ negativan. Iznos povrata osjetljiv je na projekcijski ostatak.</p>
<nav><select id="grid" aria-label="Kontrola"><option value="K5-80">80³</option><option value="K5-80-half">80³ · dt/2 i CFL/2</option><option selected value="K5-112">112³</option><option value="K5-144">144³</option></select>
<input type="range" id="step" min="0" max="20" value="13" aria-label="Čvor"><output id="clock"></output></nav>
<section id="values"></section>
<section><h2>Relativna stopa jezgre λ</h2><div id="rate"></div><small>Petrolejska krivulja prikazuje cijeli odziv, narančasta samo istezanje i viskoznost na istoj putanji.</small></section>
<section><h2>Proizvodnja enstrofije u pomičnom pojasu</h2><div id="band"></div>
<small>Petrolejska označava vlastitu proizvodnju, narančasta miješani dotok, ljubičasta doprinos para vanjskih modova. Siva označava viskoznost.</small></section>
<section><h2>Zakretanje optimalnih smjerova</h2><p id="cross"></p><p id="pencil"></p>
<small>Zbroj svih članova uključuje sve parove sila s predznakom. Nijedan od kvadrata nije dodatna disipacija.</small></section>
<p><em>REFINE</em> · Vrijeme potpunog slijeda ovisi o mreži i razmaku čvorova. Globalna regularnost ostaje OPEN.</p>
<script>
const data=PANEL, $=x=>document.getElementById(x),f=x=>x==null?'—':x.toLocaleString('hr',{maximumFractionDigits:4});
function chart(id,r,cols,t){
 const values=r.flatMap(x=>cols.map(c=>x[c])),lo=Math.min(0,...values),hi=Math.max(0,...values);
 const X=x=>62+1620*x,Y=y=>16+(hi-y)*154/(hi-lo||1);
 let s='<svg viewBox="0 0 900 212" style="font:14px system-ui;fill:#32484e">';
 for(const y of new Set([lo,0,hi]))s+='<path d="M62 '+Y(y)+' H872" stroke="#bccbc9"/><text x="54" text-anchor="end" y="'+(Y(y)+5)+'">'+f(+y.toFixed(1))+'</text>';
 for(let i=0;i<6;i++)s+='<text x="'+X(i/10)+'" y="201" text-anchor="middle">'+f(i/10)+'</text>';
 cols.forEach((k,i)=>{const ink=['#006967','#b64e25','#7758aa','#626873'][i];
 s+='<polyline stroke="'+ink+'" fill="none" stroke-width="2.8" points="'+r.map(v=>X(v.t)+','+Y(v[k])).join(' ')+'"/><circle fill="'+ink+'" r="5" cx="'+X(t.t)+'" cy="'+Y(t[k])+'"/>'});
 $(id).innerHTML=s+'<path d="M'+X(t.t)+' 6 V182" stroke="#333" stroke-dasharray="3,4"/></svg>'
}
function draw(){
 const r=data[$('grid').value],s=$('step'),frac=s.value/s.max;
 s.max=r.length-1;s.value=Math.round(frac*s.max);
 const d=r[s.value];$('clock').textContent='t = '+f(d.t);
 $('values').innerHTML=[['λ jezgre',d.relative],['Trag G′ jezgre',d.core],['Trag G′ okoline',d.near],['Prag zakreta',d.rotation_threshold],['ρ glavnih blokova',d.rho],['Rep Z (%)',d.tail*100],['Rep D (%)',d.tailD*100]].map(([k,v])=>'<div>'+k+'<b>'+f(v)+'</b></div>').join('');
 chart('rate',r,['relative','without_projection_and_label'],d);
 chart('band',r,['self','mixed','outside','viscosity'],d);
 $('cross').textContent='Materijalna os jezgre · Zasebni kvadrati daju '+f(d.separate_squares)+'. Križni član tlaka i advekcije iznosi '+f(d.pressure_advection)+'. Puni kvadrat brzine zakretanja iznosi '+f(d.speed2)+'.';
 $('pencil').textContent='Millerova os pojasa · Zasebni kvadrati daju '+f(d.R_diagonal)+'. Križni član tlaka i advekcije iznosi '+f(d.R_adv_p)+'. Zajednički geometrijski član iznosi '+f(d.R)+'.';
}
$('grid').onchange=draw;$('step').oninput=draw;draw();
</script></html>"""


if __name__=='__main__':
    export(Path(sys.argv[1]),Path(sys.argv[2]))
