"""One horizontal time axis per field. No interpolation between grids."""
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from matplotlib.lines import Line2D

ink='#152f47'; teal='#007868'; red='#bf4431'; gold='#9c6505'; blue='#345eb0'
plt.rcParams.update({'font.size':11,'font.family':'DejaVu Sans','text.color':ink,
                     'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'axes.spines.top':False,
                     'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#c6d5dc'})
fig=plt.figure(figsize=(11.5,8),facecolor='white')
ax,bx,cx=fig.subplots(3,1,gridspec_kw={'height_ratios':[1.4,1,1]})
fig.subplots_adjust(left=.095,right=.965,top=.835,bottom=.1,hspace=.71)
fig.text(.055,.94,'Kada usporava rast enstrofije?',fontsize=22,weight='bold')
fig.text(.056,.895,'Smicanje 3D i kontraprimjer iz obitelji NEMESIS  ·  periodički izračuni  ·  Z = ½ ⟨|ω|²⟩',fontsize=12)
a=pd.read_csv('mobile_96.csv')
h=pd.read_csv('data/n48d1/near_series.csv.gz')
def style(ax,xmax,xmin=0):
    ax.set_xlim(xmin,xmax)
    ax.grid(axis='y',color='#e3eaf0',lw=.8)
    ax.tick_params(length=0,pad=6)
    if ax is not bx: ax.axhline(0,color='#899dab',lw=1)
    fmt=FuncFormatter(lambda v,p:('%g'%v).replace('.',',').replace('-','−'))
    ax.yaxis.set_major_formatter(fmt);ax.xaxis.set_major_formatter(fmt)
    ax.set_xlabel('vrijeme t',loc='right',labelpad=1)
def title(ax,text):
    ax.set_title(text,loc='left',fontweight='bold',pad=10,fontsize=12)
style(ax,4)
title(ax,'A    Smicanje 96³     /     Drugo udvostručenje prethodi usporavanju')
ax.plot(a.t,a.Y,lw=2.7,color=teal,label='Z′')
ax.plot(a.t,a.Yp,lw=2.3,color=blue,label='Z″')
ax.plot(a.t,a.Y1,lw=2.1,color=red,label='Z′ u [2,4)')
ax.set_ylim(-.22,.93)
for t,label in zip([2.074685,3.754146],['2Z₀','4Z₀']):
    ax.axvline(t,ls='--',color=ink,lw=1)
    ax.text(t-.03,.81,label,ha='right',weight='bold')
ax.legend(loc='upper left',ncol=3,frameon=False,borderpad=0,handlelength=1.6,columnspacing=1.2)
style(bx,4,3.4)
title(bx,'B    Isti pokus     /     Četiri događaja u zadnjih 0,6 vremenskih jedinica')
bx.set_ylim(-.5,3.5)
for y,t,label,col in [(3,3.529744,'[2,4) predaje energiju',red),(2,3.738322,'Z pojasa počinje padati',gold),
                        (1,3.754146,'Doseg 4Z₀',ink),(0,3.926524,'Z″ prelazi u minus',blue)]:
    bx.scatter([t],[y],s=56,color=col,zorder=4)
    bx.text(t+(.014 if y>=2 else -.014),y,label+'   '+('%.4f'%t).replace('.',','),ha='left' if y>=2 else 'right',va='center',color=col,weight='bold',bbox=dict(facecolor='white',edgecolor='none',pad=1.5))
bx.set_yticks(range(4),['']*4)
style(cx,.0075)
title(cx,'C    NEMESIS, s = −0,706     /     Pad, oporavak i novi pad uz stalno pozitivan dotok u [2,4)')
cx.plot(h.t,1e6*h.Y,lw=2.6,color=ink)
cx.fill_between(h.t,0,1e6*h.Y,where=h.Y>0,interpolate=True,color=teal,alpha=.19)
cx.fill_between(h.t,0,1e6*h.Y,where=h.Y<0,interpolate=True,color=red,alpha=.14)
cx.set_ylim(-18,10)
cx.set_ylabel('10⁶ Z′')
for t in [.000864,.005384]:
    cx.axvline(t,ls=':',lw=1.2,color=ink)
    cx.text(t+.0001,-10,('%.6f'%t).replace('.',','),ha='left',weight='bold')
cx.text(.00307,8.0,'rast',ha='center',weight='bold',color=teal)
fig.text(.055,.025,'C prikazuje dio izračuna na 48³ do t = 0,01. Cijeli zapis i kontrole čuvaju se u matrici pokusa.',fontsize=10,color='#536579')
fig.savefig('redoslijed.png',dpi=155)
