"""Reproduce the contraction comparisons from the published tables, without NRG."""
import argparse
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr


def pairs(data):
    a,b = data[::2],data[1::2]
    assert np.all(a["mode"] == "standard") and np.all(b["mode"] == "sqrt")
    for k in ("T","bath","eps","U","z","lam","keep","nmax","bins","cut","j","moved"):
        if k in data.dtype.names:
            np.testing.assert_array_equal(a[k],b[k])
    assert np.all(b["negative"] == 0.) and np.all(a["negative"] <= a["moved"]+1.e-11)
    return a,b


def figure(a,b,out):
    from plot_ifg_siam import BLUE, RED, plt, save
    fig,axes = plt.subplots(1,2,figsize=(9,3.8),layout="constrained")
    for ax,k,title in zip(axes,("G","IFG"),(r"Electron $G$",r"Full IFG $\Sigma$"),strict=True):
        x = b[k+"_shell"]/a[k+"_shell"]
        y = b[k+"_total"]/a[k+"_total"]
        ax.axhline(1.,ls=":",color=".35")
        ax.axvline(1.,ls=":",color=".35")
        for temp,color,mark in ((.001,BLUE,"o"),(.05,RED,"^")):
            use = (a["T"]==temp)&(a["moved"]>1.e-10)
            ax.scatter(x[use],y[use],marker=mark,s=23,color=color,alpha=.8,label=fr"$T/D={temp}$")
        ties = sum(a["moved"]<=1.e-10)
        ax.scatter(1.,1.,marker="x",s=40,color=".15",label=f"{ties} ties")
        ax.set_title(title)
        ax.set_xlabel("RMS ratio vs projected chain")
        xticks = [.1,.2,.5,1,1.5] if k=="G" else [.1,.2,.5,1,2,4]
        yticks = [.7,.8,1,1.25,1.5,1.75] if k=="G" else [.1,.2,.5,1,1.5]
        ax.set(xscale="log",yscale="log")
        ax.set_xticks(xticks,[f"{v:g}" for v in xticks])
        ax.set_yticks(yticks,[f"{v:g}" for v in yticks])
        ax.minorticks_off()
    axes[0].set_ylabel("RMS ratio vs untruncated chain")
    axes[1].legend(frameon=False,fontsize=8,loc="lower right")
    out.mkdir(exist_ok=True,parents=True)
    save(fig,out,"fdm-projection")


def summarize(root, out):
    def load(name):
        return np.genfromtxt(root/(name+".dat"),names=True,dtype=None,encoding="utf-8")

    short = load("short")
    for bath,keep in (("free",4),("siam",8)):
        case = short[(short["bath"]==bath)&(short["keep"]==keep)&(short["T"]==.001)&(short["z"]==.5)]
        x,y = pairs(case)
        assert len(y) == 1 and max(y["full_low"][0],y["proj_low"][0]) < 1.e-12
        print(bath,"unbinned low weights",x["shell_low"][0],y["shell_low"][0])
    a,b = pairs(short[(short["bath"]=="siam") & (short["keep"]<10000)])
    assert len(a) == 64
    empty = (b["T"]==.001)&(b["proj_low"]<1.e-10)&(b["full_low"]<1.e-10)
    print("Empty intervals, false positive and negative counts:",sum(empty))
    for data in (a,b):
        w = data["shell_low"][empty]
        print(data["mode"][0],sum(w>1.e-6),sum(w < -1.e-6))
    for k in ("G","IFG"):
        print(k,"smaller shell but larger total error",
              sum((b[k+"_shell"]<a[k+"_shell"]-1.e-10)&(b[k+"_total"]>a[k+"_total"]+1.e-10)))
        for part in ("shell","total"):
            key = k+"_"+part
            d = b[key]-a[key]
            print(key,"smaller / tied / larger",sum(d < -1.e-10),sum(abs(d) <= 1.e-10),sum(d > 1.e-10))
        for mode,data in zip(("standard","sqrt"),(a,b),strict=True):
            s,t,z = (data[k+"_"+p] for p in ("shell","trunc","total"))
            cosine = (z*z-t*t-s*s)/(2*t*s)
            assert max(abs(cosine)) <= 1.+1.e-9
            print(k,mode,"partial cancellation",sum(cosine<0),"median cosine",np.median(cosine))
    if out:
        figure(a,b,out)
    poles = load("ifg-poles")
    ok = poles["status"]=="ok"
    assert len(poles)==36 and np.all(poles["subnormal_bins"][~ok]>0)
    np.testing.assert_allclose(poles["cli_sum"][ok],poles["binned"][ok],rtol=0.,atol=2.e-13)
    np.testing.assert_allclose(poles["control_sum"],poles["binned"],rtol=0.,atol=2.e-13)
    assert max(abs(poles["projected"][poles["keep"]==10000])) < 1.e-13
    empty = (poles["keep"]<10000)&(abs(poles["projected"])<1.e-10)
    print("IFG empty intervals and spurious weights",sum(empty),sum(empty&(poles["shell"]>1.e-6)))
    print("IFG extractions",np.unique(poles["status"],return_counts=True),"max removed",max(poles["removed"]))
    example = poles[(poles["z"]==.5)&(poles["keep"]==7)][0]
    print("IFG weight fraction at keep=7",example["shell"]/example["S1"])
    controls,_ = pairs(load("control"))
    print("untruncated controls, max G_rel",max(controls["G_rel"][controls["keep"]==10000]))
    for name in ("flat","power","hard","bcs"):
        a,b = pairs(load(name))
        assert len(a) == (144 if name=="flat" else 24)
        print(name,"smaller error with square root",[(k,int(sum(b[k]<a[k]))) for k in ("G_rel","cdf","dm2_grid")])
        assert min(a["dm2_grid"]) > 0. and min(b["dm2_grid"]) > 0.
        for k in (40,160,640):
            x,y = (s[s["keep"]==k] for s in (a,b))
            print(k,"median G_rel, max leakage",np.median(x["G_rel"]),np.median(y["G_rel"]),
                  x["offpole_abs"].max(),y["offpole_abs"].max())
        if name == "power":
            def slope(data,eps,prefix=""):
                subset = data[(data["eps"]==eps)&(data["keep"]==640)]
                return np.log(subset[prefix+"W008"].mean()/subset[prefix+"W002"].mean())/np.log(4)-1
            for eps in (0.,-.04):
                print("exponent",eps,slope(a,eps,"ref_"),slope(a,eps),slope(b,eps))
            resonance = np.concatenate((a[(a["eps"]==0.)&(a["z"]==.5)&(a["keep"]==640)],pairs(load("resonance"))[0]))
            print("resonance",resonance[["nmax","T","gap","floor"]])
            sep = load("separation")
            assert np.all(sep["separation"]>sep["bin_upper"])
        if name in ("hard","bcs"):
            print("smaller leakage at radii 0.004, 0.005, 0.006",
                  *(sum(b[k]<a[k]) for k in ("offpole_abs004","offpole_abs","offpole_abs006")))
            p = load(name+"-poles")
            p = p[p["keep"]==640]
            print("max errors at keep=640",max(abs(p["pole"]-p["center"])),max(abs(p["area"]-p["mass"])))
    density = np.loadtxt(root/"density.dat")
    qmc = load("ctseg")
    np.testing.assert_allclose(qmc["sqrt"]-qmc["standard"],qmc["change"],rtol=1.e-9,atol=0.)
    print("matched IFG",qmc[(qmc["obs"]=="IFG")&(qmc["bath"]=="matched")])
    for name,temp in (("warm",.001),("cold",1.e-6)):
        rows = load(name)
        all_a,all_b = pairs(rows)
        print(name,"positive M2 excess, larger with square root",
              sum((all_a["dm2"]>0)&(all_b["dm2"]>all_a["dm2"])),"of",len(all_a))
        print(name,"square-root subnormal bins",sum(all_b["subnormal_bins"]))
        if name == "warm":
            for key in ("G_error","FG_error","IFG_error","rd","rq"):
                print(key,"smaller with conventional FDM",sum(all_a[key]<all_b[key]))
        a,b = pairs(rows[rows["T"]==temp])
        assert len(a) == 24
        peaks = []
        for row in a:
            mask = (density[:,0]==temp)&(density[:,1]==row["cut"])&(density[:,2]==row["j"])
            peaks.append(density[mask,5:].max(axis=0))
        peaks = np.array(peaks)
        for cut in (8,10,12):
            s = a[a["cut"]==cut]
            print(name,cut,"mean negative, moved, moved600, moved below 10T",
                  *(s[k].mean() for k in ("negative","moved","moved600","moved_10T")))
            print("within-cutoff Spearman vs max commutator",spearmanr(peaks[a["cut"]==cut,0],s["moved"]).statistic)
        for variable in (("moved","G_error","IFG_error") if name=="warm" else ("moved","dG","dIFG")):
            print(name,variable,"Spearman vs max commutator and edge",*(spearmanr(x,b[variable]).statistic for x in peaks.T))
    slopes = load("slopes")
    for cut in (8,10,12):
        s = slopes[slopes["cut"]==cut]
        print(cut,"fixed point, slope and narrow rate",*(s[k].mean() for k in ("C_fp","C_omega","R_T")))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data",type=Path)
    parser.add_argument("--figure",type=Path)
    args = parser.parse_args()
    summarize(args.data,args.figure)
