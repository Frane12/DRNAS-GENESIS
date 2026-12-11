#!/usr/bin/env python3
"""Generate a cumulative PDF from the preserved 2.8 and the verified EXIT01 finding."""
import argparse, hashlib, json
from pathlib import Path
from fractions import Fraction as Q
from xml.sax.saxutils import escape
from reportlab.platypus import SimpleDocTemplate, Paragraph, Table, TableStyle, Spacer
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from pypdf import PdfReader, PdfWriter

ap=argparse.ArgumentParser()
ap.add_argument('--results',type=Path,required=True)
ap.add_argument('--base',type=Path,required=True)
ap.add_argument('--output',type=Path,required=True)
a=ap.parse_args()
a.output.mkdir(parents=True,exist_ok=True)
data=json.loads(a.results.read_text())
assert len(data['radial'])==5 and sum(r['panels'] for r in data['radial'])==17600
assert Q(data['amplitudes'][5]['upper'])<Q(16,77)
assert all(r['covered']=='973/2000' for r in data['replay'])
for n,f in [('DV','DejaVuSans.ttf'),('DVB','DejaVuSans-Bold.ttf')]:
    pdfmetrics.registerFont(TTFont(n,'/usr/share/fonts/truetype/dejavu/'+f))
ink=HexColor('#162b3a');teal=HexColor('#087b75');muted=HexColor('#526675')
styles={
'title':ParagraphStyle('title',fontName='DVB',fontSize=21,leading=26,textColor=ink,spaceAfter=12),
'h':ParagraphStyle('h',fontName='DVB',fontSize=13,leading=17,textColor=teal,spaceBefore=10,spaceAfter=7),
'p':ParagraphStyle('p',fontName='DV',fontSize=9.6,leading=14,textColor=ink,spaceAfter=7,splitLongWords=True),
'cell':ParagraphStyle('cell',fontName='DV',fontSize=9,leading=12,textColor=ink),
}
story=[]
def p(t,s='p'):story.append(Paragraph(escape(t),styles[s]))
p('DRNAS | 2.8-EXIT01','title')
p('11.12.2026. | Dopuna izvornom 2.8. Izvor: CORE-EXIT01-PAIRED-RADIAL.md. R³ opći problem ostaje otvoren.')
p('Dovoljna globalna klasa i kritični prag','h')
p('Neforsirani nestlačivi 3D NS. Za Gaussovu geometriju CORE06 i realnu solenoidalnu H^s perturbaciju, s>5/2, χ⁻¹(u₀) ≤ 1,553566228829710 A + χ⁻¹(v₀). Uz A≤0,133, ν=0,08 i χ⁻¹(v₀)≤0,001, gornja norma je 0,207624308435 < 16/77. To daje globalno H^s rješenje, glatko za pozitivna vremena, ne dokaz za proizvoljne podatke.')
p('K=77/200 > 2/(3√3), poznati kvadratni prag (Zhang/Liu, arXiv:2612.05338v1, Prop. 3–4). Miješani koeficijent ostaje 1/2. X′+νD≤KXD+M√(XD)+F. Ako X≤b<(1−δ)ν/K, X′+δνD≤M²X/[4((1−δ)ν−Kb)]+F. Negativna kontrola: neponderirani parni simbol može dosegnuti 1/√6>K.')
p('Uvjetni energetski most','h')
p('Ako je Y=χ⁻¹(u)≥ν/K na cijelom glatkom intervalu, (E²)′≤−4π²ν(ν/K)⁴. Dovoljno trajanje glatkog intervala T>E₀²K⁴/(4π²ν⁵). Potreban interval još treba dokazati; faktor 45,515 je omjer dovoljnih satova, a ne izmjereno vrijeme.')
p('Egzaktne radijalne i rezidualne kontrole','h')
p('Kutni prosjek kvadrata s w=e^(−r²/2), v=(27/8)e^(−9r²/8) iznosi (4/3)w²+(2/3)v²+2wv C(r). C(r)=−⅓∫₀¹ P₂(z)cos(√3rz)dz, |C|≤2/(9√3), |C′|≤1. Cauchy–Schwarz u kutu i racionalna kvadratura: χ⁻¹/A≤√(2/π)∫₀∞ r²√[(4/3)w²+(2/3)v²+2wv C(r)]dr. Rep r>8 ≤1,64222·10⁻¹³.')
def fmt(v):return f'{float(Q(v)):.12f}'.replace('.',',')
rows=[['Ograda','Korak','Gornja norma/A (≈)']]+[[r['mode'],r['h'],fmt(r['upper'])] for r in data['radial']]
t=Table(rows,colWidths=[140,100,235],hAlign='LEFT');t.setStyle(TableStyle([('FONTNAME',(0,0),(-1,-1),'DV'),('FONTNAME',(0,0),(-1,0),'DVB'),('FONTSIZE',(0,0),(-1,-1),9),('BACKGROUND',(0,0),(-1,0),HexColor('#e8eff2')),('ROWBACKGROUNDS',(0,1),(-1,-1),[HexColor('#f4f7f8'),HexColor('#ffffff')]),('BOTTOMPADDING',(0,0),(-1,-1),6)]));story.append(t);story.append(Spacer(1,8))
p('17.600 radijalnih ćelija; A=.134 i .2 nisu certificirani. Isti 973 segmenta A=.2, ν=.08, p₂, T=.4865: X≤'+fmt(data['replay'][0]['error'])+' uz K=.5, odnosno X≤'+fmt(data['replay'][1]['error'])+' uz K=.385 (19,44% manja ograda). Bez nove DNS i bez produljenja dostupnog prefiksa. Nova native provjera je zaseban CI izlaz.')
p('Reprodukcija: evidence/CORE-EXIT01/exit_audit.py --regen. Literatura: arXiv:2612.05338v1; Lei i Lin, DOI 10.1002/cpa.20361. Izvorne stranice 2.8 ostaju očuvane; ne uključuju se neprovjereni paralelni nalazi.')
def footer(c,d):
    c.setFont('DV',8);c.setFillColor(muted);c.drawString(50,25,'DRNAS · 2.8-EXIT01 · dodatak');c.drawRightString(545,25,str(d.page))
appendix=a.output/'DRNAS_2_8_EXIT01_dopuna.pdf'
SimpleDocTemplate(str(appendix),pagesize=A4,leftMargin=50,rightMargin=50,topMargin=46,bottomMargin=50).build(story,onFirstPage=footer,onLaterPages=footer)
basehash=hashlib.sha256(a.base.read_bytes()).hexdigest()
n0=len(PdfReader(a.base).pages);n1=len(PdfReader(appendix).pages)
combined=a.output/'DRNAS_Sinteza_2_8_EXIT01_objedinjena.pdf'
w=PdfWriter();w.append(a.base);w.append(appendix);w.add_metadata({'/Title':'DRNAS sinteza 2.8-EXIT01','/Subject':'Preserved 2.8 plus verified EXIT01 research appendix'});w.write(combined)
assert len(PdfReader(combined).pages)==n0+n1
assert hashlib.sha256(a.base.read_bytes()).hexdigest()==basehash
# Render each added page and verify earlier page count and text preservation.
import fitz
with fitz.open(a.base) as src, fitz.open(combined) as dst:
    assert len(dst)==len(src)+n1
    for i in range(len(src)):
        assert src[i].get_text()==dst[i].get_text()
    for i in range(n0,n0+n1):
        pg=dst[i];assert len(pg.get_text())>100
        assert '�' not in pg.get_text()
        pg.get_pixmap(matrix=fitz.Matrix(1.5,1.5)).save(a.output/('appendix-%d.png'%(i-n0+1)))
manifest={'source_sha256':basehash,'source_pages':n0,'appendix_pages':n1,'combined_pages':n0+n1,'appendix_sha256':hashlib.sha256(appendix.read_bytes()).hexdigest(),'combined_sha256':hashlib.sha256(combined.read_bytes()).hexdigest(),'text_preservation':True,'appendix_rendered':True,'scope':'research supplement; general R3 unknown'}
(a.output/'pdf_manifest.json').write_text(json.dumps(manifest,indent=2));print(manifest)
