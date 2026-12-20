"""Reproduce the low-temperature SIAM figures from the public numerical tables."""
import argparse
from pathlib import Path

import numpy as np

from plot_ifg_siam import BLUE, RED, GREEN, VIOLET, plt, save


def reference(root):
    a = np.loadtxt(root/"levels.dat")
    return a[(44 <= a[:,1]) & (a[:,1] <= 48),-3:].mean()


def frequency(root, out):
    fig,(left,right) = plt.subplots(1,2,figsize=(9,3.8),layout="constrained")
    coeff = reference(root)
    a = np.loadtxt(root/"widths.dat")
    a = a[a[:,0]>0].reshape(8,-1,6).mean(0)
    x = a[:,1]**2/2  # variance in T^2
    left.plot(x/100,coeff*(x+np.pi**2)*1.e-6,":",lw=2,color=".2",label="Fixed point")
    for k,color,label,style in ((4,BLUE,"FG, extract first","o-"),(5,RED,"IFG, extract first","o-"),
                                (2,VIOLET,"FG, broaden first","s--"),(3,GREEN,"IFG, broaden first","s--")):
        left.plot(x/100,a[:,k]*1.e6,style,ms=3.5,lw=1.5,color=color,label=label,
                  markerfacecolor="none" if k<4 else color)
    left.set_xlabel(r"Gaussian variance $\eta^2/2$  ($10^{-10}D^2$)")
    left.set_ylabel(r"Mean damping $R_\eta$  ($10^{-6}D$)")
    left.set_title(r"$T=10^{-6}D$, cutoff 10")
    left.legend(loc="upper left",fontsize=8,frameon=False)
    left.set_ylim(bottom=0)

    right.axhline(coeff/1.e4,color=".2",ls=":",lw=1.6,label="Fixed point")
    for source,cut,style in ((root,10,"o-"),(root/"e12",12,"s--")):
        a = np.loadtxt(source/"fits.dat")
        a = a[a[:,0]>0].reshape(8,-1,11).mean(0)
        for k,color,name in ((5,BLUE,"FG"),(6,RED,"IFG")):
            right.plot(np.arange(len(a)),a[:,k]/1.e4,style,color=color,label=f"{name}, cutoff {cut}",
                       ms=5,lw=1.4,markerfacecolor=color if cut==10 else "white")
    right.set_xticks(np.arange(len(a)),[f"{int(lo)}–{int(hi)}" for lo,hi in a[:,1:3]],fontsize=8)
    right.set_xlabel(r"Fit interval in $\eta/T$")
    right.set_ylabel(r"Fitted $C_\omega$  ($10^4/D$)")
    right.set_title("Extract first")
    right.margins(y=.16)
    right.legend(fontsize=8,frameon=False,ncol=2,loc="upper right",columnspacing=1.)
    save(fig,out,"fl-frequency")


def temperature(root,out):
    a = np.genfromtxt(root/"damping.dat",names=True,dtype=None,encoding="utf-8")
    a = a[a["j"]>0]
    temps = np.unique(a["T"])
    fig,axes = plt.subplots(1,2,figsize=(9,3.8),layout="constrained")
    for ax,k in zip(axes,("C01","C012"),strict=True):
        ax.axhline(reference(root)/1.e4,color=".2",ls=":",lw=1.6,label="Fixed point")
        for mode,style in (("standard","o-"),("sqrt","s--")):
            for method,color in (("fg",BLUE),("ifg",RED)):
                y = a[(a["mode"]==mode)&(a["method"]==method)]
                v = np.array([y[k][y["T"]==t].mean() for t in temps])/1.e4
                ax.plot(temps,v,style,color=color,label=method.upper()+(" (sqrt)" if mode=="sqrt" else ""),
                        ms=5,lw=1.5,markerfacecolor=color if mode=="standard" else "white")
        ax.set_xscale("log")
        ax.set_xticks(temps,[f"{t*1.e6:g}" for t in temps])
        ax.set_xlabel(r"$T$  ($10^{-6}D$)")
    axes[0].set_yscale("log")
    axes[0].set_ylabel(r"$C_{01}$  ($10^4/D$)")
    axes[0].set_title("Two frequencies")
    axes[1].set_ylabel(r"$C_{012}$  ($10^4/D$)")
    axes[1].set_title("Three frequencies, free offset")
    fig.legend(*axes[0].get_legend_handles_labels(),loc="outside upper center",ncol=5,frameon=False)
    save(fig,out,"fl-matsubara")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data",type=Path)
    p.add_argument("out",type=Path)
    args = p.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    frequency(args.data,args.out)
    temperature(args.data,args.out)
