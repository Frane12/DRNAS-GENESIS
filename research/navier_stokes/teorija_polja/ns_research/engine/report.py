"""Portable Croatian run report. No network, script or external fonts."""
from fractions import Fraction as Q
from html import escape
import math
from common import read
from plan import read_stream

def num(x,prec=6):
    if x is None: return '—'
    return format(float(Q(x)),f'.{prec}g').replace('.',',')

def graph(rows,where):
    t=rows[-1]['t']
    v=[r['Z']/rows[0]['Z'] for r in rows]
    low=min(1.,min(v))
    hi=max(1.00001,max(v))
    pad=(hi-low)*.08
    low-=pad
    hi+=pad
    y=lambda a: 210-178*(a-low)/(hi-low)
    x=lambda a: 62+502*a/t
    points=' '.join(f'{x(r["t"]):.3f},{y(a):.3f}' for r,a in zip(rows,v))
    svg='<svg viewBox="0 0 584 252" role="img" aria-label="Enstrofija podijeljena početnom vrijednošću kroz vrijeme">'
    warning=next((r['t'] for r in rows if r['warning']),None)
    if warning is not None:
        svg+=f'<rect x="{x(warning)}" y="32" width="{564-x(warning)}" height="178" fill="#ffead5"/>'
    for i in range(5):
        val=low+(hi-low)*i/4
        svg+=f'<path d="M62 {y(val)}H564" stroke="#d9e3e3"/><text x="54" y="{y(val)+5}" text-anchor="end">{num(val,4)}</text>'
        svg+=f'<text x="{x(t*i/4)}" y="231" text-anchor="middle">{num(t*i/4,3)}</text>'
    svg+=f'<polyline points="{points}" fill="none" stroke="#00736a" stroke-linejoin="round" stroke-width="3"/><text x="62" y="20">Z / Z₀</text><text x="556" y="250">t</text></svg>'
    desc='Od prvog upozorenja na t = '+num(warning)+' područje je označeno narančasto.' if warning is not None else 'Na ovoj putanji nije prekoračen prag za rep spektra ni vremenski korak.'
    return f'<figure><h3>{where}</h3>{svg}<figcaption>{desc}</figcaption></figure>'

def discovery_section(d):
    heading = '<section><h2>Može li isti izraz predvidjeti promjenu rasta na drugom polju?</h2>'
    end = (f"<p>Iskorišteno je {d['used']} od {d['budget']} dodatnih putanja. "
           f"Razlog zaustavljanja je <code>{escape(d['stop'])}</code>.</p></section>")
    if 'frozen' not in d:
        return heading + end
    f = d['frozen']
    formulas = []
    labels = {'single':'Jednostavni', 'combined':'Kombinirani', 'physics':'R₀',
              'slope':'Nagib', 'forecast':'Odabrani'}
    for family, model in f['models'].items():
        value = num(model['intercept'])
        for w, term in zip(model['weights'], model['terms']):
            value += (' − ' if w < 0 else ' + ') + num(abs(w)) + ' · ' + ' · '.join(term)
        formulas.append(f'<li>{labels[family]} izraz <code>{escape(value)}</code></li>')
    tests = [('Izvor',d['holdout'])]
    for probe in d['probes']:
        option = d['options'][probe['option']]
        spec = option['spec']
        tag = spec['case'] + (' ' + str(spec['seed']) if 'seed' in spec else '')
        tests.append((f"{tag} · razilaženje {num(option['score'],3)}",probe))
    if 'viscosity' in d:
        tests.append(('Isto polje uz ν/2',d['viscosity']))
    rows = []
    for name, test in tests:
        for family, status in test['verdict'].items():
            cells = ''
            for axis in ('base','time','space'):
                model = test['checks'].get(axis,{}).get('models',{}).get(family,{})
                cells += f"<td>{num(model.get('relative_l2'),4)}</td>"
            rows.append(f'<tr><td>{escape(name)}</td><td>{labels[family]}</td>{cells}'
                        f'<td>{escape(status)}</td></tr>')
    return heading + f"""
    <p>GENESIS je na prvih {f['split']} intervala ispitao {f['searched']} izraza.
    Za Δ(P − D) / (Δt · (2Z)²) polazi od R₀ = Z″/(2Z)² i uči samo K u R₀ + Δt √(2Z) K.
    Odabir je <code>{escape(f['candidate'])}</code>. Koeficijenti ostaju isti
    na kasnijim intervalima i u novom pokusu jednake početne energije.</p>
    <ul>{''.join(formulas)}</ul>
    <p>CORE daje prednost početnom polju s najvećim normiranim razilaženjem prognoza.
    Tablica prikazuje relativnu pogrešku L². Pogreška iznad {num(100*d['relative_l2_limit'])} %
    ili suprotan predznak ruši prognozu na toj mreži. Za zajedničku ocjenu potrebne su
    obje kontrole bez upozorenja. Za uporabu korekcije nužna je provjera na svim
    novim obiteljima u profilu discovery. Ovdje ostaje aktivan R₀. Crtica označava da mjera nije dostupna.</p>
    <div class="table"><table><thead><tr><th>Pokus</th><th>Izraz</th><th>Osnova</th>
    <th>Kraći korak</th><th>Finija mreža</th><th>Ocjena</th></tr></thead>
    <tbody>{''.join(rows)}</tbody></table></div>""" + end


def render(folder,data):
    r=data['reports']
    j=data['jet']
    fine=r['fine']
    cfg=read(folder/'config.json')
    cards=''
    panel = data['fluid3d']
    work_rows = ''
    for name,item in sorted(r.items()):
        f = item['fluid3d']
        cells = ''.join(f'<td>{num(z)}</td>' for z in f['source_by_axis'])
        status = 'REFINE' if f['warnings'] else item['status']
        work_rows += (f'<tr><td>{escape(name)}</td><td>{f["nodes"]}</td>{cells}'
                      f'<td>{num(f["projection"])}</td><td>{num(f["Q_quadrature_residual"])}</td>'
                      f'<td>{escape(status)}</td></tr>')
    hypotheses = ''
    for group in panel['groups']:
        for c in group['candidates']:
            hypotheses += (f'<tr><td>{escape(group["trajectory"])}</td><td>{escape(c["x"])}</td>'
                           f'<td>{escape(c["y"])}</td><td>{c["lag"]}</td>'
                           f'<td>{num(c["train_r"])}</td><td>{escape(c["status"])}</td></tr>')
    for arc in data['arcs']:
        s=arc['spec']
        b=arc['bounds']
        status=arc['status']
        head={'UNKNOWN':'Otvoreno','SMALL_DATA':'Početni podatak je dovoljno malen',
              'RESIDUAL_ENTRY':'Potvrđen ulazak u područje malih podataka'}[status]
        color='green' if status!='UNKNOWN' else 'orange'
        cards+=f"""<article class="{color}"><h3>{head}</h3>
        <p>A = {s['amp']} &nbsp;·&nbsp; d = {s['d']} &nbsp;·&nbsp; ν = {s['nu']} &nbsp;·&nbsp; h = {s['h']}</p>
        <dl><dt>Početna norma, približno</dt><dd>{num(b['start_hi'],9)}</dd>
        <dt>Koeficijent ρ</dt><dd>{num(b['rho'])}</dd>
        <dt>Ograda pogreške</dt><dd>{num(b['error']) if b['error'] is not None and Q(b['error'])<Q(s['nu'])/4 else '—'}</dd>
        <dt>Gornja ograda na kraju¹</dt><dd>{num(b['end_upper'],9) if b['entry'] else '—'}</dd></dl>
        <small>{arc['file']} · {status} · {'ponderirano' if s.get('weighted') else 'osnovno'}</small></article>"""
    queries=''
    for row in data['queries']:
        name=row['name']
        if name=='balance': label='Z′ = 0 i Z″ > 0'
        else:
            lam=row['meaning'].split('>')[-1].split(' ')[0]
            label=f'H > 0 i G > {lam} H²'
            if name=='lambda_ceiling': label+=' (kontrola)'
        queries+=f"<tr><td>{label}</td><td>{len(row['indices'])} / {row['rows']}</td><td>{row['core']['status']} · {row['core']['certificate']}</td></tr>"
    runs=''
    labels={'coarse':'Osnovni slučaj','half_dt':'Pola koraka','fine':'Finija mreža',
            'interior':'Početni rast','beltrami':'Beltrami','shear':'Smicanje'}
    for key,v in r.items():
        name=labels.get(key,{'tg':'Taylor–Green','mixed':'Miješano','random':'Nasumično','recovery':'Oporavak'}.get(v['case'],key))
        status='<b class="alert">Provjeriti</b>' if v['warning'] else 'Bez upozorenja'
        runs+=f"<tr><td>{escape(name)}</td><td>{v['n']}³</td><td>{v['steps']}</td><td>{num(v['Z_max_factor'])}</td><td>{num(v['max_tail']*100,3)} %</td><td>{status}</td></tr>"
    charts=graph(read_stream(folder/'fine'),'Početna ravnoteža')
    candidates=[k for k in r if k.startswith('stress_')]
    if candidates:
        key=max(candidates,key=lambda k:r[k]['Z_max_factor'])
        charts+=graph(read_stream(folder/key),'Najveći uzorkovani rast · '+str(r[key]['n'])+'³')
    obs=data['observed']
    iterations=[]
    reasons={'SAT_CONTROL':'ponoviti opaženi događaj', 'TAIL_PRECAUTION':'provjeriti rep spektra',
             'max_tail':'smanjiti rep spektra', 'shell_error':'provjeriti bilancu po pojasevima',
             'cfl_adv':'smanjiti advekcijski CFL', 'cfl_visc':'smanjiti viskozni CFL',
             'B_identity_error':'provjeriti integral B', 'F_H_ledger_error':'provjeriti integral H'}
    states={'NEW_VIOLATION':'Novo prekoračenje', 'UNRESOLVED':'Potrebna provjera',
            'WITHIN_LIMITS':'Unutar pragova'}
    for step in data['adaptive_history']:
        screen=step['screening']
        status=screen['query']['core']['status'] if screen else 'Bez otvorenih provjera'
        task=next(iter(step['next_task']),None)
        action=('Izvedeno' if step['scheduled'] else 'Prijedlog nakon isteka budžeta') if task else 'Kraj'
        reason=step['reason'] or ''
        why=reasons.get(reason.removeprefix('RESIDUAL_'),reason)
        if reason.startswith('RESIDUAL_'):
            why='ponovno '+why
        signals=[]
        for c in screen['cases'] if screen else []:
            event=c['signal']
            if event:
                description=(f"dotok iznad K = {event['K']}" if event['kind']=='REFEED'
                             else f"oporavak od t = {num(event['start'])}")
                signals.append(f"{c['case']} · {description} pri t = {num(event['t'])}")
        iterations.append(f"<li><strong>{status}</strong> · {', '.join(signals) or 'bez kandidata'}"
                          f" · {action} {task or ''} {(' · '+why) if why else ''}</li>")
    outcomes=[]
    for a in data['adaptive_history'][-1]['attempts']:
        outcomes.append(f"<tr><td>{a['task']}</td><td>{a['metric']}</td>"
                        f"<td>{num(a['before'],4)}</td><td>{num(a['after'],4)}</td>"
                        f"<td>{num(a['limit'])}</td><td>{states[a['state']]}</td></tr>")
    balances=[]
    for key,v in r.items():
        ledger=v.get('shell_balance')
        if not ledger:
            continue
        w=ledger['worst']
        interval=f"{w['lower']} ≤ |k|" + (f" &lt; {w['upper']}" if w['upper'] else '')
        balances.append(f"<tr><td>{key}</td><td>{w['quantity']}</td><td>{interval}</td>"
                        f"<td>{num(w['t'])}</td><td>{num(w['error'],4)}</td>"
                        f"<td>{num(ledger['max_adv'],4)}</td><td>{num(ledger['max_visc'],4)}</td></tr>")
    html=f"""<!doctype html><html lang="hr"><head><meta charset="utf-8">
    <meta name="viewport" content="width=device-width, initial-scale=1"><title>DRNAS NS | Rezultati kampanje</title>
    <style>
    *{{box-sizing:border-box}} body{{margin:0;color:#163340;background:#f2f5f4;font:16px/1.53 system-ui,sans-serif}}
    main{{max-width:1060px;margin:auto;padding:28px 22px 64px}} header{{background:#103340;color:#fff;padding:clamp(22px,5vw,50px);border-radius:16px}}
    h1{{font-size:clamp(26px,4.2vw,45px);line-height:1.12;letter-spacing:-.03em;margin:19px 0}}
    header p{{color:#e2eeed;margin:0;max-width:68ch}} small{{font-size:12px;letter-spacing:.07em}}
    header small{{color:#8de1c9;font-weight:650}} section{{padding:14px 0}}h2{{margin:14px 0;font-size:23px;line-height:1.25}}
    h3{{font-size:17px;margin:0}}p{{max-width:80ch}}.cards{{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(345px,100%),1fr));gap:16px}}
    article,figure,.table{{padding:19px;background:white;border-radius:12px;margin:0;min-width:0}}
    .table{{overflow:auto;padding:6px 12px}}.green{{border-top:4px solid #007369}}.orange{{border-top:4px solid #bf6326}}
    dl{{display:grid;grid-template-columns:1fr auto;gap:6px}}dd{{margin:0;font-weight:620}}article p,figcaption,.note,small{{color:#415e68;font-size:14px}}
    .formula{{font:19px/1.7 Georgia,serif;background:#deeeeb;padding:16px;border-radius:10px;overflow-wrap:anywhere}}
    .alert{{color:#9e4512}}table{{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums}}
    td,th{{font-size:14px;text-align:right;padding:10px 8px;white-space:nowrap;border-bottom:1px solid #e1e8e8}}td:first-child,th:first-child{{text-align:left}}th{{color:#41616c}}
    svg{{display:block;width:100%;margin:12px 0;fill:#3a525c;font:14px system-ui}}details{{background:white;padding:15px 20px;margin-top:12px;border-radius:12px}}summary{{font-weight:600;cursor:pointer}}
    @media(max-width:550px){{main{{padding:12px}}article,figure{{padding:14px}}dl{{font-size:14px}}}}
    @media print{{body{{background:white}}main{{padding:0}}section,article,figure{{break-inside:avoid}}header{{color:#123;background:white;padding:0}}header p,header small{{color:#123}}}}
    </style></head><body><main>
    <header><small>DRNAS NS &nbsp; / &nbsp; 1.3 &nbsp; / &nbsp; NEFORSIRANI 3D TOK NA TORUSU</small>
    <h1>Može li se rast vrtložnosti ponovno pokrenuti?</h1>
    <p>Može. U odabranom glatkom polju istezanje i viskozno prigušenje u početku se ponište. Odmah zatim enstrofija raste. Pitanje globalne regularnosti za sve početne podatke ostaje otvoreno u ovom istraživanju.</p></header>
    <section><h2>Točan račun u početnom trenutku</h2>
    <div class="formula">u₀ = A (sin y, d sin z, sin x − cos x sin y)<br>
    A = 1 &nbsp; · &nbsp; d = {j['d']} &nbsp; · &nbsp; ν = {j['nu']}<br>
    Z(0) = {j['Z']} &nbsp; · &nbsp; Z′(0) = {j['Y']} &nbsp; · &nbsp; Z″(0) = {j['Ydot']} &gt; 0</div>
    <p>Dva izračuna Fourierovih koeficijenata daju isti rezultat. To isključuje pretpostavku da je trenutna ravnoteža trajna zapreka rastu enstrofije.</p></section>
    <section><h2>Za koje početne podatke imamo ogradu?</h2>
    <div class="cards">{cards}</div>
    <p class="note">¹ Ograda norme ∑ |ûₖ|/|k| u trenutku h. Prikazane vrijednosti su zaokružene. Zaseban program provjerava racionalne granice na svim modovima reziduala. Ako je norma ispod ν, vrijedi kriterij malih podataka. Crtica označava da test nije dao dovoljnu ogradu.</p></section>
    <section><h2>Što je zabilježio CAPTURE?</h2>
    <div class="cards">{charts}</div>
    <p>Na finijoj mreži u glavnom slučaju rastu H i enstrofija uz pozitivan neto dotok enstrofije u aktivni pojas |k| ≥ {cfg['K']} u <strong>{len(obs['indices'])} od {obs['rows']} provjerenih uzoraka</strong>. To je opažanje na konačnoj mreži.</p>
    <div class="table"><table><thead><tr><th>Pokus</th><th>Mreža</th><th>Koraci</th><th>Maks. Z/Z₀</th><th>Maks. rep Z</th><th>Ocjena</th></tr></thead><tbody>{runs}</tbody></table></div>
    <p class="note">Rep je udio enstrofije u vanjskom dijelu zadržanog spektra. Prag od 5 % služi za upozorenje. Mala vrijednost sama po sebi ne jamči točnost. Na glavnoj putanji najveća razlika u Z nakon prepolovljenog koraka iznosi {num(data['comparisons']['time']['Z'],3)}, a nakon povećanja mreže {num(data['comparisons']['space']['Z'],3)}.</p></section>
    <section><h2>Kako je CORE birao dodatne provjere?</h2>
    <ol>{''.join(iterations)}</ol>
    <div class="table"><table><thead><tr><th>Kontrola</th><th>Mjera</th><th>Prije</th><th>Poslije</th><th>Prag</th><th>Ocjena kontrole</th></tr></thead>
    <tbody>{''.join(outcomes)}</tbody></table></div>
    <p>Upozorenja o rezoluciji imaju prednost. SAT označava opažen događaj u konačnom skupu
    otvorenih pokusa. UNSAT vrijedi samo za taj upit. NEMESIS zasebno provjerava slaganje
    vremenske i prostorne kontrole na istom početnom polju.</p></section>
    <section><h2>U kojem je pojasu najveće odstupanje?</h2>
    <p>Za svaku putanju prikazan je najveći ostatak bilance energije E ili enstrofije Z u sedam
    disjunktnih pojaseva. Promjenu uspoređujemo s integralom nelinearnog doprinosa umanjenog za
    disipaciju. Ostatak dijelimo početnom ukupnom E ili Z.</p>
    <div class="table"><table><thead><tr><th>Putanja</th><th>Veličina</th><th>Pojas</th><th>Vrijeme</th>
    <th>Ostatak</th><th>Maks. CFL adv.</th><th>Maks. CFL visk.</th></tr></thead>
    <tbody>{''.join(balances)}</tbody></table></div>
    <p class="note">Pragovi za provjeru koraka iznose 0,001 za ostatak, 0,5 za advekcijski CFL
    i 2 za viskozni CFL. To su dijagnostički pragovi na konačnoj mreži.</p></section>
    <section><h2>Tri smjera istog polja</h2>
    <p>U {panel['nodes']} vremenskih uzoraka pratimo izvor odziva Sω na cijeloj mreži.
    Stupci 1–3 daju potpisani rad integriran po vremenu za rastuće svojstvene vrijednosti.
    Promjena baze prenosi odziv među smjerovima. Projekcijska korekcija iskazana je zasebno.</p>
    <div class="table"><table><thead><tr><th>Putanja</th><th>Uzorci</th><th>1</th><th>2</th><th>3</th>
    <th>Projekcija</th><th>Ostatak Q/2</th><th>Status</th></tr></thead><tbody>{work_rows}</tbody></table></div>
    <h3>GENESIS i NEMESIS · provjera na kasnijem dijelu putanje</h3>
    <p>Prve razlike, odmak u koracima početne mreže, korelacija na prvih 60 % intervala.
    Oznaka REPLICATED_NUMERICAL_PATTERN zahtijeva i kontrolu vremena i prostora. To je
    istraživački nalaz na periodičkim podacima. Uzročnost i regularnost ostaju otvorene.</p>
    <div class="table"><table><thead><tr><th>Putanja</th><th>Ulaz</th><th>Odziv</th><th>Odmak</th>
    <th>r</th><th>Provjera</th></tr></thead><tbody>{hypotheses}</tbody></table></div></section>
    {discovery_section(data["discovery"])}
    <section><h2>Koje je tvrdnje provjerio SAT?</h2>
    <div class="table"><table><thead><tr><th>Uvjet pri t = 0</th><th>Pogodci</th><th>CORE i certifikat</th></tr></thead><tbody>{queries}</tbody></table></div>
    <p>H = Z′/(2Z²) i G = Z″/(2Z³). GENESIS izvodi dH/dτ = G − 4H² za dτ = Z dt. NEMESIS traži protuprimjere na racionalnim intervalima. CORE i DRNAS SAT provjeravaju zaseban konačni katalog. Kontrolni prag je izračunat iz tog kataloga i služi provjeri programa.</p>
    <details open><summary>Sljedeći matematički korak</summary>
    <p>Na jednoj putanji treba kontrolirati kumulativni doprinos G između uzastopnih udvostručenja enstrofije. Dokaz za proizvoljan broj udvostručenja zahtijeva ogradu neovisnu o mreži. U paketu je izveden precizan dovoljan uvjet i označena nedokazana nejednakost.</p></details></section>
    <small>DRNAS CORE · DRNAS SAT · NEMESIS · GENESIS · CAPTURE</small></main></body></html>"""
    (folder/'izvjestaj.html').write_text(html,encoding='utf-8')
