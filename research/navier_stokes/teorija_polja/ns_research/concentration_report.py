"""Generate an offline reader from the signed evidence, including missing sampling windows."""
from pathlib import Path
import csv,gzip,json,sys

def publish(root,out):
    ledger=json.loads((root/'registry.json').read_text())
    dataset={}
    for lane in sorted(ledger['lanes'],key=lambda x:tuple(map(int,x[1:].split('x')))):
        run=json.loads(gzip.decompress((root/(lane+'.json.gz')).read_bytes()))
        jets={r['t']:r for r in run['rows']['full']}
        traces={r['t']:r for r in run['rows']['pressure']}
        series=[]
        for r in run['rows']['clock']:
            t=r['t']
            jet=jets.get(t)
            v={k:r[k] for k in ('N','t','event','E','Z','M','C','C2','chi','chi_a','eta','F','Fa','W','tail')}
            v.update(dt=.005/int(lane[-1]),eta2=max(r['eta'],0)**2,
                     full=jet['full'] if jet else None,
                     projected=jet['rates']['projected']['logC'] if jet else None,
                     pressure=jet['cov'][2] if jet else None,
                     zoneA=r['zones']['Z'][0],zoneB=r['zones']['Z'][1],zoneC=r['zones']['Z'][2])
            for key in ('eta','chi','F'):
                for src in ('strain','rotation','pressure','viscosity','transport','projected'):
                    v[key+'_'+src]=jet['rates'][src][key] if jet else None
                v[key+'_remainder']=(v[key+'_projected']-sum(jet['rates'][src][key]
                    for src in jet['rates'] if src!='projected')) if jet else None
            for i,z in enumerate('ABC'):
                v['eta_zone'+z]=-3*6**.5*r['zones']['T'][i]/r['I']
            v['eta_sampling']=r['eta']-sum(v['eta_zone'+z] for z in 'ABC')
            for key in ('eta_iso','eta_dev'):
                for src in ('strain','rotation','pressure'):
                    v[key+'_'+src]=traces[t][key][src] if jet else None
            series.append(v)
        dataset[lane]=dict(series=series,records=[r['simpson'] for r in run['table']])
    with (out/'geometry.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=['lane',*series[0]],lineterminator='\n')
        writer.writeheader()
        for lane,item in dataset.items():
            writer.writerows(dict(lane=lane,**r) for r in item['series'])
    (out/'geometry.html').write_text(PAGE.replace('JSON_DATA',json.dumps(dataset,allow_nan=False)))

PAGE="""<!doctype html>
<html lang="hr"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>DRNAS · Kritična koncentracija</title>
<style>
*{box-sizing:border-box}body{max-width:1060px;padding:24px;margin:auto;color:#142e40;background:#f4f3ef;font:16px/1.5 system-ui}
header{display:flex;justify-content:space-between;border-top:4px solid #006867;letter-spacing:1px;padding:12px 0;color:#006867;font-size:13px;font-weight:650}
h1,h2{font:normal 40px/1.15 Georgia;margin:14px 0}h2{font-size:24px}section{background:white;border:1px solid #dfe1df;padding:20px;margin-top:16px;border-radius:8px}
nav{display:flex;gap:14px;align-items:center;flex-wrap:wrap}select{font-size:16px;padding:6px;border:1px solid #437678}input{accent-color:#036968;flex:1}
#values{display:flex;gap:14px;flex-wrap:wrap;margin-top:18px}#values div{flex:1;min-width:110px;border-top:1px solid #aebbbe;padding-top:7px;font-size:14px}
b{display:block;font-size:23px;font-weight:550;font-variant-numeric:tabular-nums}table{border-collapse:collapse;width:100%;text-align:right;font-size:15px}
td,th{padding:9px 5px;border-bottom:1px solid #dce5e4}th:first-child,td:first-child{text-align:left}
small{display:block;color:#465b63}svg{width:100%;display:block}.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(360px,100%),1fr));gap:16px}
strong{color:#a63615}#rows{overflow:auto}footer{margin-top:22px}
</style></head><body>
<header><span>DRNAS CORE 0.45 · K5</span><strong>REFINE</strong></header>
<h1>Koncentracija i troosna geometrija</h1>
<p>Jedna periodična putanja po kontroli. Puna 3DNS, ν = 10⁻⁴. Okomite isprekidane crte označuju prve dosege 2Z₀ i 4Z₀.</p>
<nav><label>Kontrola <select id="lane"></select></label><label for="slider">Vrijeme</label><input id="slider" type="range" min="0" max="22" value="22"><output id="time"></output></nav>
<div id="values"></div>
<div class="grid">
<section><h2>Koncentracija C</h2><div id="c"></div><small>C raste kad se disipacija sve više koncentrira u prostoru.</small></section>
<section><h2>Geometrija istog polja</h2><div id="g"></div><small>Petrolejska χ, narančasta η₊², ljubičasta F. Siva χₐ prati samo gradijent iznosa deformacije.</small></section>
</div>
<section><h2>Učinak na dva udvostručenja</h2><div id="rows"></div><small>Prosjek ponderiramo s C dμ. Omjer je težina geometrijske ograde. Jedna potrošnja energije dμ = −dE.</small></section>
<div class="grid">
<section><h2>Potpisane stope (log C)′</h2><div id="rhs"></div><small>Petrolejska označava puni RHS, narančasta projekciju, ljubičasta tlačnu kovarijancu. Točke prikazuju samo izračunane kontrole.</small></section>
<section><h2>Materijalne zone</h2><div id="zones"></div><small>Integral |S|² po zonama procijenjen na istih 7168 čestica. Lokalno se razlikuje od integrala |ω|²/2. Petrolejska A, narančasta B, ljubičasta C. Zonska kvadratura ima zaseban ostatak.</small></section>
</div>
<section><h2>Što obnavlja geometriju</h2>
<div class="grid"><div><h3>Izvori η′</h3><div id="forces"></div><small>Rotacija je petrolejska, tlak narančast, deformacija ljubičasta. Prikazani su devijatorski dijelovi. Zbroj izotropnih doprinosa je nula.</small></div>
<div><h3>Projicirane stope</h3><div id="rates"></div><small>Petrolejska χ′, narančasta η′, ljubičasta F′.</small></div></div>
<div id="signs" style="overflow:auto"></div><small>Ostatak je razlika projekcije i zbroja pet izvora na istoj kvadraturnoj mreži. Uključuje pogrešku prostorne integracije. Crtica označava neizračunanu vrijednost ili neprimjenjiv rastav. Stupac η′ već uključuje oba dijela.</small></section>
<footer>Pragovi na ℝ³ odnose se na nenormirane integrale. Ovdje su prikazani prostorni prosjeci na torusu. ¾D₃ netaknuto · globalna regularnost OPEN.</footer>
<script>
const data=JSON_DATA, el=id=>document.getElementById(id),
fmt=(v,n=4)=>v==null?'—':v.toLocaleString('hr',{minimumFractionDigits:n,maximumFractionDigits:n});
const lane=el('lane'),slider=el('slider');
lane.innerHTML=Object.entries(data).map(([k,v])=>'<option value="'+k+'">'+v.series[0].N+'³ · Δt '+fmt(v.series[0].dt,4)+'</option>').join('');
lane.value='N96x1';
function chart(id,r,current,keys,dots=false){
 const x=t=>58+375*t/r.at(-1).t,vals=r.flatMap(a=>keys.map(k=>a[k])).filter(v=>v!=null);
 const lo=Math.min(0,...vals),hi=Math.max(0,...vals),y=v=>170-146*(v-lo)/(hi-lo||1);
 let s='<svg viewBox="0 0 450 203" font-size="12" fill="#334e57">';
 for(let v of new Set([lo,hi,0]))s+='<path d="M56 '+y(v)+' H438" stroke="#d6dddb"/><text x="50" y="'+(y(v)+4)+'" text-anchor="end">'+fmt(v,2)+'</text>';
 for(let a of r.filter(v=>v.event))s+='<path d="M'+x(a.t)+' 15 V173" stroke="#839192" stroke-dasharray="4,4"/>';
 for(let t of [0,.1,.2,.3,.4,r.at(-1).t])s+='<text x="'+x(t)+'" y="194" text-anchor="middle">'+fmt(t,2)+'</text>';
 keys.forEach((k,i)=>{
  let ink=['#006967','#b64e25','#7758aa','#69757a'][i],d=r.filter(a=>a[k]!=null);
  if(!dots)s+='<polyline stroke="'+ink+'" fill="none" stroke-width="2.4" points="'+d.map(a=>[x(a.t),y(a[k])].join(',')).join(' ')+'"/>';
  for(let a of d)if(dots||a==current)s+='<circle fill="'+ink+'" cx="'+x(a.t)+'" cy="'+y(a[k])+'" r="'+(a==current?4.8:2.6)+'"/>';
 });
 el(id).innerHTML=s+'<path d="M'+x(current.t)+' 6 V174" stroke="#264446" opacity=".6"/></svg>'
}
function draw(){
 const d=data[lane.value],r=d.series;
 let j=Math.round(slider.value/slider.max*(r.length-1));slider.max=r.length-1;slider.value=j;
 const current=r[j];el('time').textContent='t = '+fmt(current.t,6);
 el('values').innerHTML=[['C',current.C],['χ',current.chi],['η',current.eta],['F',current.F],['Puni RHS',current.full],['Projekcija',current.projected],['Rep P (%)',current.tail*100]].map(([k,v])=>'<div>'+k+'<b>'+fmt(v)+'</b></div>').join('');
 chart('c',r,current,['C']);chart('g',r,current,['chi','eta2','F','chi_a']);chart('rhs',r,current,['full','projected','pressure'],true);chart('zones',r,current,['zoneA','zoneB','zoneC']);
 chart('forces',r,current,['eta_dev_rotation','eta_dev_pressure','eta_dev_strain'],true);
 chart('rates',r,current,['chi_projected','eta_projected','F_projected'],true);
 el('signs').innerHTML='<table><tr><th>Izvor</th><th>χ′</th><th>η′</th><th>η′ izotr.</th><th>η′ dev.</th><th>F′</th></tr>'+Object.entries({strain:'Deformacija',rotation:'Rotacija',pressure:'Tlak',viscosity:'Viskoznost',transport:'Transport',remainder:'Ostatak',projected:'Ukupno projicirano'}).map(([k,name])=>'<tr><td>'+name+'</td>'+['chi','eta','eta_iso','eta_dev','F'].map(key=>'<td>'+fmt(current[key+'_'+k],6)+'</td>').join('')+'</tr>').join('')+'</table>';
 el('rows').innerHTML='<table><tr><th>Rekord</th><th>∫ C dμ</th><th>∫ FC dμ</th><th>Prosjek F</th><th>Prosjek η₊²</th><th>Prosjek χ</th></tr>'+d.records.map((a,i)=>'<tr><td>'+(i+1)+'.</td><td>'+fmt(a.mass,8)+'</td><td>'+fmt(a.weighted,8)+'</td><td>'+fmt(100*a.ratio,2)+' %</td><td>'+fmt(a.eta2)+'</td><td>'+fmt(a.chi)+'</td></tr>').join('')+'</table>';
}
lane.onchange=draw;slider.oninput=draw;draw();
</script></body></html>"""

if __name__=='__main__':publish(Path(sys.argv[1]),Path(sys.argv[2]))
