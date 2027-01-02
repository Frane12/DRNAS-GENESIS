"""Portable charts and flat signed observations, without external assets."""
from pathlib import Path
import csv,gzip,json,sys,io,zipfile
import numpy as np
from regeneration_work import gram,partition,rotation_probe

def publish(root,out):
    registry=json.loads((root/'registry.json').read_text())
    panel={}
    work=dict(columns=registry["probe_order"]+["time_error"],lanes={})
    dy=Path(__file__).resolve().parent.parent/'sustavi_4_0/systems_adversarial/dyadic_escape_energy_clock'
    raw=b''.join(f.read_bytes() for f in sorted(dy.glob('*.zip.part*')))
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        with np.load(io.BytesIO(z.read('nemesis_refine/labels.npz'))) as tags:
            weight=tags['weights'][tags['labels']==1]
    refs=json.loads(gzip.decompress((root/'N96x1.json.gz').read_bytes()))['book']['nodes']
    anchor=next(r for r in refs if abs(r['t']-.4)<1.e-9)
    with np.load(root/'N96x1.npz') as z:
        fixed=z[anchor['local_sha']][0,1]>0
    lines=[]
    for lane in sorted(registry['lanes'],key=lambda s:tuple(map(int,s[1:].split('x')))):
        d=json.loads(gzip.decompress((root/(lane+'.json.gz')).read_bytes()))
        series=[]
        for kind,batch in d['book'].items():
            for node in batch:
                v=node['derived']
                z=v['zones']
                b=z['B']
                row=dict(lane=lane,source=kind,grid=node['n'],pad=node['pad'],order=node['order'],
                         **{k:v[k] for k in ('t','event','E','Z','M','C','chi','eta','F','Q','tail','sample_residual')},
                         etaB=b['eta'],Bpositive=z['B_positive_at_040']['eta'],
                         Bother=z['B_nonpositive_at_040']['eta'],Bmass=b['f'],Bshape=b['shape'],
                         Bphysical=sum(b['edot'][:4]),Bprojected=sum(b['edot']),
                         Qphysical=sum(v['R'][:5]),Qprojected=sum(v['R']),field_sha=node['field_sha'])
                for j,k in enumerate(registry['probe_order']):
                    row['Q_'+k]=v['R'][j]
                    row['B_'+k]=b['edot'][j]
                    row['eta_'+k]=v['de'][j]
                lines.append(row)
                if kind!='extra':series.append(row)
        if 'lag' in d:
            clock=[r['derived'] for r in d['book']['nodes']]
            matrices={}
            for key,period in d['ledger'].items():
                a,c=period['times']
                seq=[r for r in clock if a<=r['t']<=c]
                matrices[key]=[gram(seq,delta) for delta in (.5,.25,.0625)]
            if 'dense' in d['book']:
                seq=sorted([r for r in clock if .4-1e-10<=r['t']<=.475+1e-10]+
                           [r['derived'] for r in d['book']['dense'] if r['t']<.475],key=lambda r:r['t'])
                matrices['dense_turn']=[gram(seq,delta) for delta in (.5,.25,.0625)]
            work["lanes"][lane]=dict(turn=partition(clock),windows=matrices)
            rows=d['book']['nodes']
            with np.load(root/(lane+'.npz'),allow_pickle=False) as z:
                probes={str(round(t*1000)):rotation_probe(rows,z,weight,t) for t in (.375,.4,.425)}
                probes['fixed']=rotation_probe(rows,z,weight,fixed=fixed)
                if 'dense' in d['book']:
                    probes['dense']=rotation_probe(sorted(rows+d['book']['dense'],key=lambda r:r['t']),z,weight)
                if 'extra' in d['book']:
                    mask=z[next(r['local_sha'] for r in rows if abs(r['t']-.4)<1.e-9)][0,1]>0
                    probes['extra']=rotation_probe(d['book']['extra'],z,weight,fixed=mask)
            work["lanes"][lane]['rotation']=probes
            panel[lane]=dict(rotation=probes.get('dense',probes['400']),series=sorted(series,key=lambda a:a['t']),
                             lag=d['lag'],brackets=d.get('dense_crossings',d['crossings']),
                             counts=d.get('dense_trials',d['adversaries'])['400-475'])
    (out/'work.json').write_text(json.dumps(work,indent=2,allow_nan=False)+'\n')
    with (out/'regeneration.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(lines[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(lines)
    (out/'regeneration.html').write_text(PAGE.replace('PANEL',json.dumps(panel,allow_nan=False)))

PAGE="""<!doctype html>
<html lang="hr"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>DRNAS · Povrat zone B</title><style>
*{box-sizing:border-box}body{max-width:1060px;margin:auto;padding:20px;background:#f5f4f0;color:#142f40;font:16px/1.53 system-ui}
header{border-top:5px solid #006357;display:flex;justify-content:space-between;padding-top:10px;font-weight:650;font-size:14px}
h1,h2{font:normal 37px/1.12 Georgia}h2{font-size:23px;margin-top:3px}section{padding:18px;border:1px solid #dfe3dd;border-radius:7px;background:white;margin-top:15px;overflow:auto}
nav{display:flex;gap:14px;align-items:center;flex-wrap:wrap}select{font-size:16px;padding:7px;border-radius:3px}
input{flex:1;accent-color:#006357}#cards{display:flex;gap:15px;flex-wrap:wrap;margin-top:18px}#cards span{border-top:1px solid #abb8b8;min-width:120px;flex:1}
b{display:block;font-size:21px;font-weight:600}strong{color:#aa3e1a}small{display:block;color:#465b63}svg{display:block;width:100%}
.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(345px,100%),1fr));gap:15px}
table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums;text-align:right;font-size:15px}
td,th{padding:8px 6px;border-bottom:1px solid #dce5e4}td:first-child,th:first-child{text-align:left}footer{margin:18px 0}
</style></head><body>
<header><span>DRNAS CORE 0.46 · K5</span><strong>REFINE</strong></header>
<h1>Tko nosi povrat zone B?</h1>
<p>Čestice dijelimo prema predznaku −det S u t = 0,40 i zadržavamo te oznake. Grafovi prate promjenu od tog trenutka do 0,475. Odaberite mrežu i pomaknite vrijeme za usporedbu na istoj putanji.</p>
<nav><label>Putanja <select id="lane"></select></label><label for="slider">Vrijeme</label><input id="slider" type="range" min="0" max="30" value="30"><output id="time"></output></nav>
<div id="cards"></div>
<div class="grid">
<section><h2>Promjena doprinosa η</h2><div id="change"></div><small>Petrolejska prikazuje cijelu B, narančasta početno pozitivne, ljubičasta ostale čestice B.</small></section>
<section><h2>Utjecaj tlaka na η′ u B</h2><div id="pressure"></div><small>Petrolejska prikazuje tlačni izvor. Slabije kočenje odgovara porastu prema nuli. Točke su stvarni kontrolni čvorovi.</small></section>
</div>
<section><h2>Predznak čestica na krajevima intervala</h2><div id="cohorts"></div><p id="cross"></p><small>Prijelazi između uzoraka mogu uključivati višestruke povratke istih čestica. Oznaka − obuhvaća i nulu. Integrali tlaka su trapezne procjene.</small></section>
<section><h2>Što mijenja predznak u zoni B?</h2><div id="rotation"></div><small>Integrali doprinosa η′ od 0,400 do 0,475. Parcijalni zbroj uključuje deformaciju, tlak i viskoznost. Puni zbroj uključuje i rotaciju. Svi su članovi mjereni na istom toku. Projekcija uključuje i interpolaciju.</small></section>
<section><h2>Trošak prije i poslije poništavanja</h2><div id="budgets"></div><small>Vrijednosti su u jedinicama 10⁻⁶. J je integral FC dμ za linearni interpolant po energiji. Sljedeći stupci uzimaju pozitivan dio sve kasnije. Zadnja dva koriste omjer preostale energije δ na konačnom intervalu. R označava uzastopna udvostručenja enstrofije. Na 160³ prikazan je samo potpuno praćeni treći interval.</small></section>
<footer>Prostorni prosjeci na torusu · ν = 10⁻⁴ · ¾D₃ netaknuto · globalna regularnost OPEN</footer>
<script>
const data=PANEL,el=id=>document.getElementById(id),lane=el('lane'),slider=el('slider'),
fmt=(x,n=5)=>x.toLocaleString('hr',{minimumFractionDigits:n,maximumFractionDigits:n});
lane.innerHTML=Object.keys(data).map(k=>'<option value="'+k+'">'+k.slice(1,-2)+'³ · Δt '+fmt(.005/Number(k.at(-1)),4)+'</option>').join('');
lane.value='N96x2';
function plot(id,rows,keys,delta,index){
 const x=t=>68+(t-.4)*354/.075;
 const f=(r,k)=>r[k]-(delta?rows[0][k]:0);
 const vals=rows.flatMap(r=>keys.map(k=>f(r,k)));
 const hi=Math.max(...vals),lo=Math.min(...vals),y=v=>170-146*(v-lo)/(hi-lo||1);
 let s='<svg viewBox="0 0 450 204" font-size="12" fill="#334e57">';
 for(let v of [hi,(hi+lo)/2,lo,...(lo<0&&hi>0?[0]:[])]){
    s+='<path d="M66 '+y(v)+' H430" stroke="'+(v===0?'#889da0':'#dde6e5')+'"/>';
    if(v===0||lo*hi>0||Math.abs(v)>(hi-lo)*.1)s+='<text x="60" y="'+(y(v)+4)+'" text-anchor="end">'+fmt(v,delta?3:2)+'</text>';
 }
 for(let t of [.4,.425,.45,.475])s+='<text x="'+x(t)+'" y="194" text-anchor="middle">'+fmt(t,3)+'</text>';
 keys.forEach((k,i)=>{
 const col=['#00685e','#b74e25','#7558a8'][i];
 s+='<polyline stroke="'+col+'" fill="none" stroke-width="2.4" points="'+rows.map(r=>[x(r.t),y(f(r,k))].join(',')).join(' ')+'"/>';
 rows.forEach((r,j)=>s+='<circle fill="'+col+'" cx="'+x(r.t)+'" cy="'+y(f(r,k))+'" r="'+(j===index?4.7:2.2)+'"/>');
 });
 el(id).innerHTML=s+'<path d="M'+x(rows[index].t)+' 6 V174" stroke="#264446" opacity=".6"/></svg>'
}
const table=(cols,rows)=>'<table><tr>'+cols.map(c=>'<th>'+c+'</th>').join('')+'</tr>'+rows.map(r=>'<tr>'+r.map(v=>'<td>'+v+'</td>').join('')+'</tr>').join('')+'</table>';
function draw(){
 const d=data[lane.value],seq=d.series.filter(r=>r.t>.39999&&r.t<.47501);
 const j=Math.round(slider.value/slider.max*(seq.length-1));slider.max=seq.length-1;slider.value=j;
 const r=seq[j];el('time').textContent=fmt(r.t,4);
 el('cards').innerHTML=[['η',r.eta],['η iz B',r.etaB],['η′ iz B',r.Bprojected],['Tlak u η′ iz B',r.B_pressure],['Q = FC',r.Q],['Rep P (%)',r.tail*100]].map(([k,v])=>'<span>'+k+'<b>'+fmt(v)+'</b></span>').join('');
 plot('change',seq,['etaB','Bpositive','Bother'],true,j);plot('pressure',seq,['B_pressure'],false,j);
 el('cohorts').innerHTML=table(['Predznak','Čestica','Promjena η','Tlak na oblik','Tlak na težinu'],['-+','+-','++','--','B'].map(k=>{
 const a=d.counts[k];return [k,a.count,fmt(a.share[1]-a.share[0]),fmt(a.pressure_shape),fmt(a.pressure_mix)];}));
 const a=d.brackets.up;el('cross').textContent='Među '+a.total+' opaženih prijelaza prema pozitivnom predznaku, tlak doprinosi promjeni oblika pozitivno na oba kraja u '+a.both_positive+', negativno u '+a.both_negative+', a predznak je neodlučen u '+a.undecided+' slučajeva.';
 el('rotation').innerHTML=table(['Skupina','Parcijalno','Rotacija','Puno','Ostatak','Projicirano','Izmjereno'],[['old','Početno +'],['other','Početno − ili 0'],['B','Cijela B']].map(([key,name])=>{
 const a=d.rotation[key];return [name,...[a.partial,a.sources[1],a.physical,a.cut,a.projected,a.change].map(x=>fmt(x))]}));
 el('budgets').innerHTML=table(['Interval','J','Po izvorima','Nakon zbroja','δ = 1/2','δ = 1/16'],Object.entries(d.lag).filter(([k])=>k.startsWith('R')).map(([k,v])=>[k,...[v.J,v.split,v.point,v.horizons[0].upper,v.horizons[2].upper].map(x=>fmt(x*1e6,2))]));
}
lane.onchange=draw;slider.oninput=draw;draw();
</script></body></html>"""

if __name__=='__main__':publish(Path(sys.argv[1]),Path(sys.argv[2]))
