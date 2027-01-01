"""Offline inspection of the same high receiver, without a new solve."""
import json
from pathlib import Path
import sys
import simultaneous_run as worker
import numpy as np
from fluid3d.simultaneous.jojo import TRACE
from fluid3d.simultaneous.store import read,digest,sha
from fluid3d.simultaneous.flow import need


def render(root,index,output):
    record = read(root/f'round-{index:04}/result.json')
    ref = record['results']['control']['receipt']
    case = digest(dict(spec=ref['spec'],source=record['source']))
    path = root/'cases'/case/'ledger.json.gz'
    need(sha(path)==ref['ledger'],'changed receiver')
    ledger = read(path)
    curves = {}
    for key,raw in ledger['lanes'].items():
        mass = np.asarray(raw['storage'])
        high = mass[:,1,2:].sum(1)
        rate = TRACE(np.asarray(raw['rates'])[:,4:,2:]).sum(-1)
        curves[key] = np.column_stack([raw['t'],TRACE(mass[:,0]).sum(1),TRACE(mass[:,1]).sum(1),
                      TRACE(high),np.linalg.eigvalsh(high-high[0]),rate]).round(10).tolist()
    registry = record['registry']
    rows = []
    for k,item in record['results'].items():
        metrics = item['forecast']['errors']['base']
        cols = ''.join(f"<td>{100*metrics[m][key]:.4f}</td>" for key in ('one_step','free_Z','free_rate')
                       for m in ('R0','slope'))
        rows.append(f"<tr><th>{k}</th>{cols}<td>{item['status']}</td></tr>")
    body = PAGE.replace('@DATA@',json.dumps(curves,allow_nan=False,separators=(',',':')))
    output.write_text(body.replace('@ROWS@',''.join(rows)).replace('@MODEL@',registry['active_model'])
                      .replace('@NEXT@',str(registry['next_link'])),encoding='utf-8')


PAGE = """<!doctype html><html lang="hr"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>DRNAS · povrat visokih frekvencija</title>
<style>
*{box-sizing:border-box}body{font:16px/1.5 system-ui,sans-serif;background:#f3f5f4;color:#142d37;margin:0}
main{width:min(980px,94%);margin:38px auto}h1{font-size:clamp(28px,5vw,45px);line-height:1.13;margin:14px 0}
h2{font-size:21px}small{font-weight:700;letter-spacing:.08em}p{max-width:76ch}
article{background:white;border:1px solid #d5dfdf;border-radius:12px;padding:20px;margin-top:22px}
header,.flex{display:flex;gap:12px;align-items:center;justify-content:space-between;flex-wrap:wrap}
select,button{background:white;color:#0f4e62;border:1px solid #94b5bf;border-radius:6px;padding:7px;cursor:pointer}
button:hover{background:#e8f4f4}svg,input{width:100%}input{accent-color:#086a6e}
b,td,output{font-variant-numeric:tabular-nums}output{font-size:21px;font-weight:bold}
.flex span{font-size:14px;color:#425761}.flex b{display:block;color:#102d38;font-size:20px}
table{width:100%;border-collapse:collapse;font-size:14px}td,th{padding:9px;text-align:right;border-bottom:1px solid #e6eaeb}
th:first-child{text-align:left}.scroll{overflow:auto}td:nth-child(odd){background:#f3faf9}
#eig{font:600 16px/1.7 monospace}footer{margin:18px 0;color:#52686d;font-size:14px}
</style><main><small>DRNAS CORE 0.42.0　/　3DNS　/　T³</small>
<h1>Kada se visoki pojas zaista vratio?</h1>
<p>U kontrolnom kosom polju s početnim smicanjem pratimo |k| ≥ 4. Trag može prijeći početnu vrijednost dok u jednom smjeru još postoji manjak.</p>
<article><header><output id="clock"></output>
<select aria-label="Kontrola" id="lane"><option value="time">12 × 96 × 12 · dt/2</option>
<option value="base">12 × 96 × 12 · osnova</option><option value="space">16 × 144 × 16 · finija mreža</option></select></header>
<svg id="chart" viewBox="0 0 860 280" role="img" aria-label="Ukupna i visokofrekvencijska enstrofija tijekom vremena"></svg>
<input type="range" min="0" value="0" id="time" aria-label="Trenutak">
<header><span style="color:#1966aa">━ Ukupni Z</span><span style="color:#06776f">━ Visoki Z</span>
<span>┄ Početni visoki Z</span></header>
<p><button id="low">Dno</button> <button id="trace">Povrat traga</button> <button id="psd">Povrat u svim smjerovima</button></p>
<div class="flex" id="values"></div><h2>Svojstvene vrijednosti G(t) − G(0)</h2>
<div id="eig"></div><p id="verdict"></p>
<p>Prvi doseg je izmjeren na vremenskim čvorovima. Točno vrijeme prijelaza između čvorova ostaje nepoznato.</p></article>
<article><h2>Relativna pogreška L² na osnovnoj mreži u %</h2>
<div class="scroll"><table><thead><tr><th>Polje</th><th colspan="2">Jedan korak</th><th colspan="2">Samostalni Z</th><th colspan="2">Samostalni Z′</th><th>Saldo</th></tr>
<tr><th></th><th>R₀</th><th>Nagib</th><th>R₀</th><th>Nagib</th><th>R₀</th><th>Nagib</th><th></th></tr></thead><tbody>@ROWS@</tbody></table></div>
<p>Odabir za tri unaprijed izdvojene obitelji je <b>@MODEL@</b>. Nagib koristi prethodno ubrzanje. Na prvom koraku i izvan provjerenog opsega ostaje R₀. REFINE zahtijeva daljnju provjeru rezolucije.</p>
<p>Sljedeći mehanizam u registru je <b>@NEXT@</b>.</p></article>
<footer>Numerička mjerenja · Globalna regularnost svih podataka ostaje OPEN · ¾D₃ netaknuto</footer></main>
<script>
const curves=@DATA@, $=id=>document.getElementById(id), line=$('time');
const fmt=(x,n=5)=>x.toFixed(n).replace('.',',');
let rows,scale;
function show(i){
 line.value=i;
 const a=rows[i],x=40+158*a[0];
 $('clock').textContent='t = '+fmt(a[0],2);
 $('cursor').setAttribute('x1',x);$('cursor').setAttribute('x2',x);
 $('values').innerHTML=['Energija','Ukupni Z','Visoki Z','Transport','Istezanje','Viskozni rad','Projekcija'].map(
 (k,j)=>'<span>'+k+'<b>'+(j===6?a[10].toExponential(2):fmt(a[[1,2,3,7,8,9][j]]))+'</b></span>').join('');
 $('eig').textContent=a.slice(4,7).map(v=>fmt(v,7)).join('  ·  ');
 $('verdict').textContent=(i===0?'Početno stanje.':a[4]>=0?'Svaki smjer doseže barem svoju početnu vrijednost.':
 a[3]>=rows[0][3]?'Trag je obnovljen. Postoji smjer s manjkom.':'Trag je još ispod početne vrijednosti.');
}
function draw(){
 rows=curves[$('lane').value];line.max=rows.length-1;
 const y=x=>247-33*x, x=t=>40+158*t;
 let svg='';
 for(let i=0;i<8;i++)svg+='<path stroke="#e1e9e9" d="M40 '+y(i)+'h790"/><text x="12" y="'+(5+y(i))+'">'+i+'</text>';
 for(let i=0;i<6;i++)svg+='<text x="'+x(i)+'" y="270">'+i+'</text>';
 svg+='<path stroke="#566" stroke-dasharray="6,5" d="M40 '+y(rows[0][3])+'h790"/>';
 for (let k of [2,3])svg+='<polyline stroke="'+(k===2?'#1966aa':'#06776f')+'" stroke-width="3" fill="none" points="'+rows.map(a=>x(a[0])+','+y(a[k])).join(' ')+'"/>';
 $('chart').innerHTML=svg+'<line id="cursor" y1="8" y2="247" stroke="#b6551a" stroke-width="2"/>';
 const low=rows.reduce((i,a,j)=>a[3]<rows[i][3]?j:i,0);
 const hit=k=>rows.findIndex((a,j)=>j>low&&a[k]>=(k===3?rows[0][3]:0));
 $('low').onclick=()=>show(low);$('trace').onclick=()=>show(hit(3));$('psd').onclick=()=>show(hit(4));show(hit(3));
}
line.oninput=()=>show(+line.value);$('lane').onchange=draw;draw();
</script></html>"""


if __name__=='__main__':
    root,index,output = sys.argv[1:]
    render(Path(root),int(index),Path(output))
