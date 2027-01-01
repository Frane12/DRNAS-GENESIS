"""Generate offline plots from the archived rows, with all controls on a physical clock."""
import csv
import json
from pathlib import Path
import sys
import handover_audit as audit
import numpy as np

HTML="""<!doctype html>
<html lang="hr"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Preuzimanje rasta · DRNAS</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f4f3ee;color:#192f34;font:16px/1.5 system-ui,sans-serif}
main{max-width:1120px;padding:24px;margin:auto}header{border-top:5px solid #14454b;padding-top:12px}
h1{font:normal clamp(32px,5vw,58px)/1.12 Georgia,serif;letter-spacing:-.03em;margin:20px 0}
h2{font:normal 25px Georgia,serif;margin:4px 0 16px}header b,small{font-size:12px;letter-spacing:.13em}
.row,.split,.tools,nav{display:flex;flex-wrap:wrap;justify-content:space-between;align-items:center;gap:12px}
section,.tools{margin-top:16px;border:1px solid #d5dad4;padding:20px;background:#fffefa;border-radius:10px;overflow:auto}
.split{align-items:stretch;gap:16px}.split section{flex:1 1 415px}
.tools{position:sticky;top:0;z-index:2;background:#163e45;color:white}
input{flex:auto;min-width:120px;accent-color:#eaaa61}button,select{border:1px solid #bed3cf;background:#f7faf6;color:#153942;border-radius:5px;padding:8px;font-size:14px;cursor:pointer}
output{font-variant-numeric:tabular-nums}p{max-width:85ch}svg{display:block;width:100%;height:auto}
table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums;font-size:15px}th,td{text-align:right;border-bottom:1px solid #dae2dc;padding:8px 4px}th:first-child,td:first-child{text-align:left}
aside{background:#ede5d6;padding:14px;border-left:4px solid #af5a33;margin:14px 0}#keys b{margin-right:18px}
#values{gap:16px;justify-content:flex-start}#values div{flex:1}#values strong{display:block;font:normal 25px Georgia,serif;font-variant-numeric:tabular-nums}
footer{padding:25px 0;color:#44616a}@media(max-width:600px){main{padding:12px}section{padding:12px}.tools{position:static}th,td{font-size:13px}}
</style></head>
<body><main>
<header><div class="row"><b>DRNAS CORE / 0.43.0</b><small>3DNS · K5 · ν = 10⁻⁴</small></div>
<h1>Tko preuzima rast nakon kočenja jezgre?</h1>
<p>U istoj evoluciji najprije raste proizvodnja neposredne okoline. Kad i ona prijeđe u minus, ostatak fluida nosi rast u svim smjerovima. Poslije se okolini vraća pozitivan saldo.</p></header>
<div class="tools"><select id="grid" aria-label="Mreža"><option value="K5-80">80³</option><option selected value="K5-112">112³</option><option value="K5-144">144³</option><option value="K5-80-half">80³ · dt/2 i CFL/2</option></select>
<input type="range" min="0" max="20" value="10" id="clock" aria-label="Vrijeme"><output id="time"></output>
<nav><button data-t="2">0,05</button><button data-t="7">0,175</button><button data-t="10">0,25</button><button data-t="14">0,35</button><button data-t="20">0,50</button></nav></div>
<section><div class="row" id="values"></div></section>
<section><div class="row"><h2>Potpisana proizvodnja P po početnim oznakama</h2><span id="keys"></span></div>
<div id="production"></div><table id="zones"></table>
<p>Čestica ima lokalnu gustoću proizvodnje. Zona ima prostorni doprinos ukupnom P. Pokretni maksimum ne ulazi u zbroj kao zaseban izvor.</p></section>
<div class="split"><section><h2>Kočenje jezgre i povrat okoline</h2><div id="near"></div>
<p>Samo dva unutarnja doprinosa prikazana su u većem mjerilu. Nula označava promjenu predznaka.</p></section>
<section><h2>Najslabiji smjer rasta</h2><div id="weak"></div>
<p>Najmanja svojstvena vrijednost G′ iznad nule jamči pozitivan trenutni odziv u svim fiksnim smjerovima na tom čvoru.</p></section></div>
<section><h2>Ista putanja, različita količina informacije</h2>
<p>Prirast na intervalu [0,25, 0,50] duž unaprijed zamrznutog jediničnog smjera e.</p>
<table id="versus"></table>
<p>Izotropna procjena dijeli trag s tri. Dijagonalna izostavlja križne članove. Samo puni tenzor daje eᵀΔG e.</p></section>
<div class="split"><section><h2>Koje su čestice obnovile saldo?</h2>
<p>Promjena proizvodnje okoline od 0,25 do 0,35. Retci označavaju početni, stupci završni predznak P.</p>
<table id="switch"></table><p>Uzorak od 4096 čestica s težinama fiksiranima u t = 0. Četiri disjunktne grupe čestica tvore jednu kvadraturu.</p></section>
<section><h2>Povratni tlak u jezgri</h2><p>Izvor jezgra → okolina, prenesen istim tokom do povratka. Izabrana mreža određuje prikaz.</p>
<div id="feedback"></div><p>Udio u promjeni Z jezgre s težinom 0,50 − t. Već je sadržan u punom tlaku.</p></section></div>
<aside><b>REFINE</b> · Kasni repovi, točan trenutak drugog udvostručenja i iznos povratnog tlaka još ovise o diskretizaciji. Izračun je periodički. Globalna regularnost na ℝ³ ostaje otvorena.</aside>
<footer>DRNAS-GENESIS · 58677584 · Puna neforsirana 3DNS · ¾D₃ netaknuto</footer></main>
<script>
const data=DATA_HERE;
const $=id=>document.getElementById(id);
const fmt=(x,n=4)=>Number(x).toFixed(n).replace('.',',').replace('-','−');
const colors=['#b3432a','#006976','#5948aa','#253941'];
const names=['Jezgra','Okolina','Ostatak','Ukupno'];
const table=(cols,rows)=>'<tr>'+cols.map(c=>'<th>'+c+'</th>').join('')+'</tr>'+rows.map(r=>'<tr>'+r.map(x=>'<td>'+x+'</td>').join('')+'</tr>').join('');
function chart(id,series,t,w,h,inks){
 const all=series.flat(),min=Math.min(0,...all),max=Math.max(0,...all),span=max-min||1;
 const step=span>40?20:span>18?5:span>7?2:1,lo=Math.floor(min/step)*step,hi=Math.ceil(max/step)*step;
 const X=x=>44+x*(w-65)/.5,Y=y=>16+(h-53)*(hi-y)/(hi-lo||1);
 let s='<svg viewBox="0 0 '+w+' '+h+'" style="font:13px system-ui;fill:#415e61" role="img">';
 for(let y=lo;y<=hi;y+=step)s+='<path stroke="'+(y?'#dce4df':'#8a9e97')+'" d="M44 '+Y(y)+' H'+(w-21)+'"/><text text-anchor="end" x="35" y="'+(Y(y)+4)+'">'+fmt(y,0)+'</text>';
 for(let a=0;a<=5;a++)s+='<text x="'+X(.1*a)+'" y="'+(h-10)+'" text-anchor="middle">'+fmt(.1*a,1)+'</text>';
 s+='<path stroke="#b48b59" stroke-dasharray="4 4" d="M'+X(t)+' 9 V'+(h-30)+'"/>';
 series.forEach((v,j)=>{let color=inks[j],a=Math.round(t*2*(v.length-1));s+='<polyline stroke="'+color+'" fill="none" stroke-width="2.6" points="'+v.map((y,i)=>X(.5*i/(v.length-1))+','+Y(y)).join(' ')+'"/><circle fill="'+color+'" stroke="#fff" stroke-width="1.5" r="5" cx="'+X(t)+'" cy="'+Y(v[a])+'"/>';});
 $(id).innerHTML=s+'</svg>';
}
function update(){
 const tag=$('grid').value, d=data[tag],r=d.rows, idx=+$('clock').value, row=r[idx], t=row.t;
 $('time').textContent='t = '+fmt(t,4);
 $('values').innerHTML=[['Z/Z₀',fmt(row.ratio,6)],['P čestice',fmt(row.marker,2)],['λmin(G′)',fmt(row.eig,3)],['Spektralni rep',fmt(row.tail*100,3)+' %']].map(([k,v])=>'<div>'+k+'<strong>'+v+'</strong></div>').join('');
 const p=names.map((k,j)=>r.map(z=>z.p[j]));
 $('keys').innerHTML=names.map((k,i)=>'<b style="color:'+colors[i]+'">'+k+'</b>').join('');
 chart('production',p,t,950,278,colors);chart('near',p.slice(0,2),t,460,220,colors);chart('weak',[r.map(z=>z.eig)],t,460,220,['#253941']);
 $('zones').innerHTML=table(['Zona','P','Z','eᵀG e'],names.map((k,j)=>[k,fmt(row.p[j]),fmt(row.z[j]),fmt(row.e[j])]));
 $('versus').innerHTML=table(['Mreža','Izotropno','Dijagonala','Puni tenzor'],Object.values(data).map(x=>[x.name,fmt(x.iso),fmt(x.diag),fmt(x.direct,8)]));
 $('switch').innerHTML=table(['Predznak','P ≤ 0','P > 0'],d.cohorts.map((x,j)=>[j?'P > 0':'P ≤ 0',...x.map(y=>fmt(y,6))]));
 $('feedback').innerHTML=d.loop?'<table>'+table(['Izvor','Blizu','Daleko','Zbroj'],d.loop.map((v,i)=>[i?'Svježi':'Stari',fmt(v[0],6),fmt(v[1],6),fmt(v[0]+v[1],6)]))+'</table>':'Na 144³ nije integriran dodatni zapis povratnog kanala. Odaberite 112³ ili 80³.';
}
$('grid').onchange=()=>{const el=$('clock'),frac=el.value/el.max;el.max=data[$('grid').value].rows.length-1;el.value=Math.round(frac*el.max);update()};
$('clock').oninput=update;document.querySelectorAll('button').forEach(b=>b.onclick=()=>{$('clock').value=+b.dataset.t*$('clock').max/20;update()});
update();
</script></body></html>"""


def render(root,dst):
    registry=json.loads((root/'registry.json').read_text())
    data={}
    with (dst/'transfers.csv').open('w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(['grid','t','E','Z','ratio','tail','marker_P','lambda_min','P_core','P_near',
                         'P_rest','P','Z_core','Z_near','Z_rest','eGe_core','eGe_near','eGe_rest'])
        for tag in ('K5-80','K5-112','K5-144','K5-80-half'):
            rows=audit.rows(root/tag/'nodes')
            m=audit.metrics(rows)
            out=[]
            for row in rows:
                r=row['solve']
                p=row['zone']['P']+[row['P']]
                G=np.array(row['zone']['G'])
                z=np.trace(G,axis1=1,axis2=2).tolist()
                e=(audit.E@G@audit.E).tolist()
                v=dict(t=r['t'],marker=row['marker']['P'],ratio=r['Z']/rows[0]['solve']['Z'],
                       eig=row['eigen'][0],tail=r['tail'],p=p,z=z+[sum(z)],e=e+[sum(e)])
                writer.writerow([tag,v['t'],r['E'],r['Z'],v['ratio'],v['tail'],v['marker'],v['eig'],*p,*z,*e])
                out.append(v)
            mem=registry['feedback'].get(tag)
            loop=np.array(mem['weighted'])[:,0,:].tolist() if mem else None
            name=tag[3:].replace('-half',' · dt/2')
            data[tag]=dict(name=name,rows=out,iso=m['isotropic'],diag=m['diagonal_only'],direct=m['directed'],
                           cohorts=registry['cohorts'][tag]['10-14']['estimate'],loop=loop)
    values=json.dumps(data,allow_nan=False,separators=(',',':'),default=audit.literal)
    (dst/'report.html').write_text(HTML.replace('DATA_HERE',values))


if __name__=='__main__':
    render(Path(sys.argv[1]),Path(sys.argv[2]))
