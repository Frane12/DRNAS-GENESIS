"""Plot measured record points with a replay on the accepted mobile time grid."""
import json
from pathlib import Path
import sys
import zipfile
import io
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np


def main(zpath,folder):
    with zipfile.ZipFile(zpath) as z:
        d=np.genfromtxt(io.BytesIO(z.read("lab/donors.csv")),delimiter=",",names=True)
        d=d[d["ky"]==2]
    data=json.loads((folder/"measure.json").read_text())
    hits=data['records_and_end']
    ids=["193","354"]
    t1,t2=[hits[k]["t"] for k in ids]
    note=data["F120_reversal"]["estimate"]
    c=np.genfromtxt(folder/"curve.csv",delimiter=",",names=True)
    stats=json.loads((folder/"memory.json").read_text())[0]
    pairs=stats["top"]
    assert {tuple(row["k"]) for row in pairs[:4]}=={(1,j,0) for j in (1,2,-1,-2)}
    ratios=[sum(q["fraction"] for q in pairs[:2]),sum(q["fraction"] for q in pairs[2:4])]
    ratios.append(1-sum(ratios))
    def fmt(x,n=2):
        return f"{x:.{n}f}".replace(".",",").replace("-","−")
    ink="#112945"
    muted="#47647a"
    c1,c2,c3="#007a78","#ce5422","#6684a0"
    bg="#f6f9fc"
    fig=plt.figure(figsize=(10.4,11.3),facecolor=bg)
    def text(x,y,s,size=13,color=ink,weight="normal",**kw):
        fig.text(x,y,s,fontsize=size,color=color,fontweight=weight,**kw)
    text(.075,.949,"DRNAS FLUID    /    64³     ·     Δt / 2     ·     377 KORAKA",12,c1,"bold")
    text(.075,.896,"Koji modovi nose cijenu prijelaza?",24,ink,"bold")
    text(.075,.855,"Smicanje 3D  ·  Vremena označuju prve snimke iznad 2Z₀ i 4Z₀.",14,muted)
    text(.075,.787,"Prijenos energije u paru k i −k",16,ink,"bold")
    text(.075,.754,"Puna crta   ±(1, 2, 0)  ·  mobitel",12,c2,"bold")
    text(.505,.754,"Isprekidana   ±(1, 1, 0)  ·  ponovljeni račun",12,c1,"bold")
    ax=fig.add_axes([.12,.467,.81,.24],facecolor=bg)
    ax.axvspan(t1,t2,color="#e1edf4")
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v,pos:fmt(v)))
    ax.tick_params(color="#d5dde5",labelcolor=muted,labelsize=11,length=0,pad=7)
    ax.grid(axis="y",color="#d4dfe8")
    ax.axhline(0,color=ink,lw=1)
    ax.set_xlim(0,4)
    for i,tx in enumerate((t1,t2),1):
        ax.axvline(tx,color=muted,linestyle=":",lw=1.5)
        ax.text(tx,1.04,"t"+("₁" if i==1 else "₂")+" = "+fmt(tx,3),
                transform=ax.get_xaxis_transform(),ha="center",size=11,color=ink)
    ax.plot(c["t"],c["Fp1"],color=c1,lw=2.8,ls="--")
    ax.plot(d["t"],d["F"],color=c2,lw=2.8)
    for j,col in ((1,c1),(2,c2)):
        ax.scatter([t1,t2],[hits[k]["modes_1_ky_0"][str(j)]["F"] for k in ids],
                   color=col,edgecolor="white",linewidth=1.5,s=86,zorder=4)
    ax.set_xticks(np.arange(5))
    ax.set_xlabel("Vrijeme t",color=muted,size=12)
    ax.spines[:].set_visible(False)
    ax.annotate("obrat pri t ≈ "+fmt(note,3),xy=(note,0),xytext=(2.65,.063),
                arrowprops=dict(arrowstyle="->",color=ink),color=ink,fontsize=12)
    text(.075,.370,"Točke su izračunane iz snimki mobitela. Pozitivan F znači primitak energije.",12,muted)
    text(.075,.306,"Udio pojedinih parova u J za 1 < |k| ≤ 8",16,ink,"bold")
    names=["±(1, 1, 0) i ±(1, −1, 0)","±(1, 2, 0) i ±(1, −2, 0)","Svi drugi parovi"]
    ax=fig.add_axes([.396,.140,.52,.139],facecolor=bg)
    ax.set_xlim(0,1.08)
    ax.set_ylim(-.5,2.5)
    ax.axis("off")
    for j,(label,share,col) in enumerate(zip(names,ratios,[c1,c2,c3])):
        ax.barh(2-j,share,color=col,height=.51)
        ax.text(-.62,2-j,label,va="center",size=13,color=ink)
        ax.text(share+.018,2-j,fmt(100*share)+" %",va="center",size=13,color=ink,weight="bold")
    text(.075,.081,"J mjeri višak akcije zbog prolaska kroz stvarnu srednju snimku.",12,ink)
    text(.075,.051,"Opažanje na periodičkoj mreži  ·  Udio se odnosi na J unutar pojasa.",12,muted)
    fig.savefig(folder/"prijelaz.png",dpi=154)
    plt.close(fig)


if __name__=="__main__":
    main(sys.argv[1],Path(sys.argv[2]))

