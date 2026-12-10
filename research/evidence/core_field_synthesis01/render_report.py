"""Render the unified research report from README.md."""
from pathlib import Path
import html
import re

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, PageBreak, Image

ROOT=Path(__file__).parent
OUTPUT=ROOT.parent/'output'/'pdf'/'DRNAS_Teorija_polja_objedinjeno.pdf'
TEMP=ROOT.parent/'tmp'/'pdfs'
TEMP.mkdir(parents=True,exist_ok=True)
OUTPUT.parent.mkdir(parents=True,exist_ok=True)
FONTROOT=Path('/usr/share/fonts/truetype/dejavu')
for name,file in [('Sans','DejaVuSans.ttf'),('SansBold','DejaVuSans-Bold.ttf'),('Mono','DejaVuSansMono.ttf')]:
    pdfmetrics.registerFont(TTFont(name,str(FONTROOT/file)))
pdfmetrics.registerFontFamily('Sans',normal='Sans',bold='SansBold',italic='Sans',boldItalic='SansBold')
INK=colors.HexColor('#172D3B')
BLUE=colors.HexColor('#145B78')
STYLES={
 'body':ParagraphStyle('Body',fontName='Sans',fontSize=10.1,leading=14.5,spaceAfter=9,textColor=INK),
 'h1':ParagraphStyle('Title',fontName='SansBold',fontSize=21,leading=26,spaceAfter=16,textColor=INK,keepWithNext=True),
 'h2':ParagraphStyle('Subtitle',fontName='SansBold',fontSize=12.4,leading=18,spaceAfter=13,textColor=BLUE,keepWithNext=True),
 'cell':ParagraphStyle('Cell',fontName='Sans',fontSize=8.3,leading=11.5,textColor=INK),
 'headercell':ParagraphStyle('HeaderCell',fontName='SansBold',fontSize=8.3,leading=11.5,textColor=colors.white),
 'source':ParagraphStyle('Source',fontName='Sans',fontSize=8.6,leading=11.7,spaceAfter=9,textColor=INK,wordWrap='CJK'),
}

def format_text(text):
    text=html.escape(text)
    text=re.sub(r'\*\*(.*?)\*\*',r'<b>\1</b>',text)
    text=re.sub(r'`(.*?)`',r'<font name="Mono">\1</font>',text)
    text=re.sub(r'(https://[^\s]+)',r'<link href="\1" color="#145B78">\1</link>',text)
    return text


def math_image(formula,index):
    fig=plt.figure(figsize=(8,.8))
    fig.patch.set_alpha(0)
    fig.text(0,.5,'$'+formula+'$',fontsize=14,va='center',color='#145B78')
    path=TEMP/f'equation_{index}.png'
    fig.savefig(path,dpi=240,bbox_inches='tight',pad_inches=.05,transparent=True)
    plt.close(fig)
    from PIL import Image as PILImage
    w,h=PILImage.open(path).size
    width=min(w*72/240,491)
    return Image(str(path),width=width,height=width*h/w,hAlign='LEFT')


def footer(canvas,doc):
    canvas.setStrokeColor(BLUE)
    canvas.setLineWidth(.8)
    canvas.line(48,805,547,805)
    canvas.setFillColor(BLUE)
    canvas.setFont('Sans',8)
    canvas.drawString(48,815,'DRNAS / TEORIJA POLJA FLUIDA')
    canvas.setFillColor(INK)
    canvas.drawString(48,29,'Istraživačka revizija · 10. prosinca 2026.')
    canvas.drawRightString(547,29,str(doc.page))


lines=(ROOT/'README.md').read_text().splitlines()
story=[]
i=0
math_index=0
while i<len(lines):
    line=lines[i].strip()
    if not line:
        i+=1
        continue
    if line=='<!--page-->':
        story.append(PageBreak());i+=1;continue
    if line.startswith('# '):
        story.append(Paragraph(format_text(line[2:]),STYLES['h1']));i+=1;continue
    if line.startswith('## '):
        story.append(Paragraph(format_text(line[3:]),STYLES['h2']));i+=1;continue
    if line.startswith('$$'):
        math_index+=1
        story.extend([Spacer(1,3),math_image(line[2:-2],math_index),Spacer(1,13)])
        i+=1;continue
    if line.startswith('|'):
        rows=[]
        while i<len(lines) and lines[i].strip().startswith('|'):
            entries=[t.strip() for t in lines[i].strip().strip('|').split('|')]
            if not all(re.fullmatch(r'[-:]+',entry) for entry in entries):
                style=STYLES['headercell'] if not rows else STYLES['cell']
                rows.append([Paragraph(format_text(entry),style) for entry in entries])
            i+=1
        count=len(rows[0])
        widths=[499/count]*count
        if count==2:widths=[170,329]
        if count==3:widths=[105,180,214]
        table=Table(rows,colWidths=widths,repeatRows=1,hAlign='LEFT')
        table.setStyle(TableStyle([
            ('BACKGROUND',(0,0),(-1,0),BLUE),
            ('VALIGN',(0,0),(-1,-1),'TOP'),
            ('LEFTPADDING',(0,0),(-1,-1),7),('RIGHTPADDING',(0,0),(-1,-1),7),
            ('TOPPADDING',(0,0),(-1,-1),7),('BOTTOMPADDING',(0,0),(-1,-1),7),
            ('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.HexColor('#EDF3F5'),colors.white]),
            ('LINEBELOW',(0,0),(-1,0),.5,BLUE),
        ]))
        story.extend([table,Spacer(1,13)])
        continue
    paragraph=[line];i+=1
    while i<len(lines) and lines[i].strip() and not lines[i].startswith(('#','|','$$','<!--')):
        paragraph.append(lines[i].strip());i+=1
    text=' '.join(paragraph)
    style=STYLES['source'] if re.match(r'^\[\d+\]',text) else STYLES['body']
    story.append(Paragraph(format_text(text),style))

pdf=SimpleDocTemplate(str(OUTPUT),pagesize=A4,leftMargin=48,rightMargin=48,topMargin=55,bottomMargin=50,
                     title='DRNAS - Objedinjena teorija polja fluida',author='DRNAS istraživanje')
pdf.build(story,onFirstPage=footer,onLaterPages=footer)
print(OUTPUT)
