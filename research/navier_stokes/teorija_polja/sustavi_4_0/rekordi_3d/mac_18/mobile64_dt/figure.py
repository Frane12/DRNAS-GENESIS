"""Visual summary of the aligned 64³ experiment."""
import json
from pathlib import Path
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np


def number(x,n):
    return f"{x:.{n}f}".replace(".",",")


def draw(root):
    data=json.loads((root/"align.json").read_text())
    transfer=json.loads((root/"transfer.json").read_text())
    coarse=data["coarse"]["rk4"]
    curve=np.genfromtxt(root/"curve.csv",delimiter=",",names=True)
    t=curve["t"]
    m,b=coarse["times"]
    ink,muted,teal,blue,grey="#152F45","#4D6174","#00776C","#3569AC","#E2E9ED"
    plt.rcParams.update({"font.family":"DejaVu Sans","text.color":ink,"axes.labelcolor":muted,
                         "xtick.color":muted,"ytick.color":muted,"font.size":11})
    fig=plt.figure(figsize=(12,6.45),facecolor="white")
    fig.text(.055,.923,"DRNAS FLUID  1.8.0     /     SMICANJE 3D     /     64³",weight="bold",color=teal,fontsize=11)
    fig.text(.055,.832,"Što odnosi energiju dvaju vodećih parova?",fontsize=23,weight="bold")
    fig.text(.055,.775,"Parovi ±(1,1,0) i ±(1,−1,0) između prvog i drugog udvostručenja enstrofije",fontsize=13,color=muted)
    left=fig.add_axes([.09,.29,.392,.349])
    right=fig.add_axes([.575,.29,.37,.349])
    for ax in (left,right):
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0,pad=6)
    left.set_title("Energija parova",loc="left",weight="bold",pad=16)
    left.set(ylim=(0,.19),xlim=(0,4))
    left.set_yticks([0,.05,.10,.15])
    left.set_xticks(np.arange(5))
    left.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:number(x,2)))
    left.set_xlabel("vrijeme",loc="right")
    left.grid(axis="y",color=grey)
    left.axvspan(m,b,color="#E2F3F0")
    E=curve["Ep1"]+curve["Em1"]
    left.plot(t,E,lw=2.2,color=ink)
    left.plot([m,b],coarse["energies_110"],"o",color=teal,ms=8,mec="white",clip_on=False)
    for x,label in [(m,"2 Z₀"),(b,"4 Z₀")]:
        left.axvline(x,color=teal,linestyle=":",lw=1.2)
        left.text(x,.19,label,color=teal,ha="center",va="bottom",fontsize=10)
    right.axis("off")
    right.set(xlim=(0,100),ylim=(-.25,4))
    right.set_title("Udio u neto padu energije",loc="left",weight="bold",pad=16)
    rows=[("interaction_120","(0,∓1,0)  i  (1,±2,0)",teal),
          ("interaction_100","(0,±1,0)  i  (1,0,0)",blue),
          ("other_nonlinear","Ostali nelinearni prijenosi",muted),
          ("viscous","Izravna viskozna disipacija","#AD5C27")]
    for j,(k,label,color) in enumerate(rows):
        value=100*transfer["fraction_of_net_drop"][k]
        y=3-j
        right.barh(y,100,.18,color=grey)
        right.barh(y,value,.18,color=color)
        right.text(0,y+.23,label,va="bottom")
        right.text(100,y+.23,number(value,2)+" %",ha="right",va="bottom",weight="bold",color=color)
    fig.text(.055,.14,"Na drugom pragu ostaje "+number(100*coarse["retained"],3)+" % energije tih parova s prvog praga.",
             weight="bold",color=teal,fontsize=14)
    fig.text(.055,.079,"Puni 3DNS bez vanjske sile  ·  FP64 prema koracima mobitela  ·  Δt i Δt/2 daju iste udjele na dvije decimale.",
             color=muted,fontsize=10.6)
    fig.savefig(root/"prijenosi.png",dpi=150)
    plt.close(fig)


if __name__=="__main__":
    draw(Path(sys.argv[1]))
