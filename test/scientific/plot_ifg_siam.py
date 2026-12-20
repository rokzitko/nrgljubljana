"""Reproduce the figures in the finite-temperature SIAM comparison."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from ifg_axes import label
from ifg_siam import IW, NZ, T


BLUE, RED, GREEN, VIOLET = "#2a7ab0", "#d1495b", "#238147", "#7a5195"


def load(results, name):
    return json.loads((results/(name+".json")).read_text())


def save(fig, out, name):
    fig.savefig(out/(name+".png"),dpi=165,bbox_inches="tight")
    plt.close(fig)


def residuals(results,out):
    ct = load(results,"reference")["segment-0"]
    docs = {m:load(results,m) for m in ("standard","sqrt")}
    direct = load(results,"standard-matched")
    x = np.arange(len(IW))
    fig,axes = plt.subplots(2,2,figsize=(9,5.6),layout="constrained",sharex=True)
    for row,(quantity,unit,scale) in enumerate((("sigma",r"\Sigma",1.e4),("g","G",1.))):
        mean = np.array(ct["mean"][quantity])
        err = np.array(ct["error"][quantity])
        for col,part in enumerate((r"\mathrm{Re}",r"\mathrm{Im}")):
            ax = axes[row,col]
            def draw(points,style,name,color):
                y = scale*(np.asarray(points)[:,col]-mean[:,col])
                ax.plot(x,y,style,color=color,label=name,ms=4,lw=1.5)
            band = err[:,col]*scale
            ax.fill_between(x,-band,band,color=".85",label="CT-HYB ±1 SE")
            ax.axhline(0,color=".25",lw=.7)
            if quantity == "g":
                draw(np.mean([d["dyson"]["g"] for d in direct.values()],axis=0),"x:","Direct G",".2")
            for mode,style in (("standard","o-"),("sqrt","s--")):
                for m,c in (("fg",BLUE),("ifg",RED)):
                    points = docs[mode]["raw-per-z-"+m][quantity]
                    draw(points,style,m.upper()+(" (sqrt)" if mode == "sqrt" else ""),c)
            factor = r"10^4\, " if scale > 1 else ""
            ax.set_ylabel("$"+factor+part+r"("+unit+"-"+unit+r"_{\rm CT})$")
            ax.set_xticks(x)
            if row:
                ax.set_xlabel(r"Matsubara index $n$")
    fig.legend(*axes[1,0].get_legend_handles_labels(),loc="outside upper center",ncol=3,frameon=False)
    save(fig,out,"matsubara")


def damping(work,out):
    d = np.load(work/"axes"/label("sqrt",2048,.2,1.,8.))
    x = d["x"]/T
    fig,axes = plt.subplots(1,2,figsize=(9,3.8),layout="constrained",sharey=True)
    for ax,method in zip(axes,("fg","ifg")):
        for order,color,name in (("discrete",BLUE,"Extract first"),("continuous",RED,"Broaden first")):
            y = np.pi*d[f"{order}-per-z-{method}.density"]/T
            ax.plot(x,y,color=color,lw=2,label=name)
        if method == "ifg":
            for m,style,color in (("ifg-im",":",VIOLET),("ifg-crossover","--",GREEN)):
                y = np.pi*d[f"continuous-per-z-{m}.density"]/T
                ax.plot(x,y,style,color=color,lw=1.7,label=m)
        ax.set_title(method.upper())
        ax.set_xlim(-12,12)
        ax.set_ylim(0,52)
        ax.set_xlabel(r"$\omega/T$")
    fig.legend(*axes[1].get_legend_handles_labels(),loc="outside upper center",ncol=4,frameon=False)
    axes[0].set_ylabel(r"$-\mathrm{Im}\,\Sigma^R(\omega)/T$")
    save(fig,out,"damping")


def twists(results,out):
    ct = load(results,"reference")
    nrg = load(results,"standard-matched")
    j = np.arange(1,NZ+1)
    fig,axes = plt.subplots(1,2,figsize=(9,3.8),layout="constrained")
    for ax,k,title in zip(axes,("hybrid","double"),(r"$E_{\rm hyb}$",r"$P_2$")):
        value = ct["segment-0"]["mean"][k]
        se = ct["segment-0"]["error"][k]
        ax.axhspan(1.e3*(value-se),1.e3*(value+se),color=".85",label="Continuum CT-HYB")
        ax.axhline(1.e3*value,color=".35",lw=.8)
        y,err = np.array([[ct[f"segment-{i}"][s][k] for s in ("mean","error")] for i in j]).T
        ax.errorbar(j,1.e3*y,yerr=1.e3*err,fmt="o",ms=4,color=BLUE,capsize=3,label="Chain CT-HYB")
        if "segment_check-7" in ct:
            check = ct["segment_check-7"]
            ax.errorbar(7,1.e3*check["mean"][k],yerr=1.e3*check["error"][k],fmt="D",ms=4,
                        color=GREEN,capsize=3,label=r"Repeat at $z=7/8$")
        ax.plot(j,[1.e3*nrg[str(i)][k] for i in j],"s-",color=RED,ms=4,lw=1.4,label="NRG trace")
        ax.set_xticks(j)
        ax.set_xlabel(r"Twist index $8z$")
        ax.set_ylabel(r"$10^3$ "+title)
    fig.legend(*axes[0].get_legend_handles_labels(),loc="outside upper center",ncol=4,frameon=False)
    save(fig,out,"baths")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    p.add_argument("results",type=Path)
    p.add_argument("out",type=Path)
    args = p.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    damping(args.work,args.out)
    residuals(args.results,args.out)
    twists(args.results,args.out)
