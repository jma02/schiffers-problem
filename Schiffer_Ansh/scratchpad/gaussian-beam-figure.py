"""Draw the exact receiver field and measured/predicted wall-amplitude curves."""
import importlib.util
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

here = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("beam_ovals", here/"gaussian-beam-nested-ovals.py")
m = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = m
spec.loader.exec_module(m)


def main():
    k, kap = 16, 36
    outer, inner = m.geometry(k)
    focus = outer.f(np.exp(2.12j))
    omega, weight = m.beam_data(focus, 0., kap, 96)
    x = np.linspace(-2.8, 2.8, 430)
    y = np.linspace(-2.05, 2.15, 322)
    z = x[None,:]+1j*y[:,None]
    values = np.empty(z.size)
    for start in range(0,z.size,512):
        part = z.ravel()[start:start+512]
        values[start:start+len(part)] = abs(m.beam(part,focus,k,omega,weight))
    intensity = 20*np.log10(np.maximum(.001,values.reshape(z.shape)))

    fig, (ax,graph) = plt.subplots(1,2,figsize=(11.4,4.9),
                                   gridspec_kw={"width_ratios":[1.12,1]})
    fig.subplots_adjust(left=.055,right=.98,top=.875,bottom=.17,wspace=.31)
    im = ax.imshow(intensity,extent=(x[0],x[-1],y[0],y[-1]),origin="lower",
                   cmap="magma",vmin=-55,vmax=0,aspect="equal")
    t = np.linspace(0,2*np.pi,701)
    for c,style in ((outer,"-"),(inner,"--")):
        v=c.f(np.exp(1j*t))
        ax.plot(v.real,v.imag,style,color="white",lw=1.6)
    ax.axhline(focus.imag,color="white",lw=.65,alpha=.6)
    ax.plot(focus.real,focus.imag,"+",ms=13,mew=1.9,color="#24f4e1")
    ax.text(.22,-.48,"Inner",color="white",size=10,ha="center")
    ax.text(-1.77,-1.35,"Outer",color="white",size=10)
    ax.set(title="Exact beam at the two walls",xlabel="x",ylabel="y")
    cb=fig.colorbar(im,ax=ax,fraction=.04,pad=.025)
    cb.set_label("Normalized intensity (dB)")
    ax.set_xticks([-2,0,2]); ax.set_yticks([-2,-1,0,1,2])

    ow,iw=m.Wall(outer,256),m.Wall(inner,256)
    widths=np.geomspace(2,600,56)
    out=[]; inc=[]; bound=[]
    for b in widths:
        om,ww=m.beam_data(focus,0.,b,256)
        a,_,pressure,_,_=ow.statistics(focus,om,ww,inner.center)
        c,_,_,trace,_=iw.statistics(focus,om,ww,inner.center)
        out.append(abs(a));inc.append(abs(c));bound.append(np.sqrt(pressure)*trace)
    graph.loglog(widths,out,color="#0c5c83",lw=2.5,label="Measured outer pairing")
    graph.loglog(widths,bound,color="#c35019",lw=2.1,label="Inner ceiling under equal data")
    graph.loglog(widths,inc,color="#654b83",lw=1.8,ls="--",label="Actual inner pairing")
    graph.axvline(kap,color="#5b6064",lw=.9,ls=":")
    graph.text(kap*1.06,80,r"$\kappa=36$",fontsize=9,color="#444444")
    graph.legend(frameon=False,loc="lower right",fontsize=8.6)
    graph.set(title="Separation versus angular concentration",xlabel=r"Angular concentration $\kappa$",
              ylabel="Normalized pairing magnitude",ylim=(.004,140))
    graph.grid(which="major",color="#d7dade",linewidth=.65)
    graph.spines[["top","right"]].set_visible(False)
    fig.savefig(here/"gaussian-beam-nested-ovals.png",dpi=160,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    main()
