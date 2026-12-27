#!/usr/bin/env python3
"""Plot actual C-generated forward model outputs, plus discovery paper comparisons."""
import argparse
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("prefix")
parser.add_argument("--output")
a=parser.parse_args()
prefix=a.prefix
with open(prefix+"_images.csv",newline="") as f:
    rows=list(csv.DictReader(f))
with open(prefix+"_parameters.csv",newline="") as f:
    params=list(csv.DictReader(f))
curves=np.genfromtxt(prefix+"_table4_curves.csv",delimiter=",",names=True)
def values(name):return np.array([float(r[name]) for r in rows])
def curve(name):return curves[name]*1000
m=params[0]
source=np.array([float(m["source_east_arcsec"]),float(m["source_north_arcsec"])])*1000
lens=np.array([float(m["lens_east_arcsec"]),float(m["lens_north_arcsec"])])*1000
obs=np.c_[values("observed_east_arcsec"),values("observed_north_arcsec")]*1000
paper=np.c_[values("paper_east_arcsec"),values("paper_north_arcsec")]*1000
calc=np.c_[values("table4_east_arcsec"),values("table4_north_arcsec")]*1000
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"axes.titlesize":13,
    "figure.facecolor":"#f6f8fb","axes.facecolor":"white","axes.spines.top":False,"axes.spines.right":False})
fig,ax=plt.subplots(2,2,figsize=(11.5,10),constrained_layout=True,gridspec_kw={"height_ratios":[1.25,.85]})
fig.suptitle("CLASS B1555+375 | Discovery model reproduction",fontsize=20,fontweight="bold")
crit="#17668b";caust="#ac3974";pseud="#737b8c";blue="#207ca3";orange="#e38b41"
def plane(ax):
    ax.set(xlabel="East offset (mas) · east to left",ylabel="North offset (mas)",aspect="equal")
    ax.grid(alpha=.17);ax.set_axisbelow(True);ax.invert_xaxis()
p=ax[0,0]
p.plot(curve("critical_east_arcsec"),curve("critical_north_arcsec"),color=crit,lw=2,label="Critical curve")
p.plot(curve("caustic_east_arcsec"),curve("caustic_north_arcsec"),color=caust,lw=2,label="Caustic")
p.plot(curve("pseudo_east_arcsec"),curve("pseudo_north_arcsec"),color=pseud,lw=1.1,ls="--",label="Pseudocaustic")
p.scatter(*lens,c="#333e4e",marker="+",s=80,label="Lens centre",zorder=4)
p.scatter(*source,c=caust,marker="*",s=100,label="Source",zorder=5)
p.scatter(obs[:,0],obs[:,1],c="#0c1727",marker="+",s=90,lw=1.7,label="MERLIN observed",zorder=5)
p.scatter(calc[:,0],calc[:,1],facecolors="none",edgecolors=orange,marker="o",s=125,lw=1.8,label="C prediction",zorder=5)
for i,r in enumerate(rows):p.annotate(r["image"],obs[i],xytext=(8,7),textcoords="offset points",fontsize=12,fontweight="bold")
p.set_title("Image and source planes | Table 4 forward model",loc="left")
p.legend(loc="upper center",bbox_to_anchor=(.5,-.15),fontsize=8,ncol=2,framealpha=.94)
plane(p)
p=ax[0,1]
p.plot(curve("caustic_east_arcsec"),curve("caustic_north_arcsec"),color=caust,lw=2)
p.scatter(*source,marker="*",c=caust,s=160,zorder=5,label="Source")
p.annotate("Source near fold",source,xytext=(20,-35),textcoords="offset points",
           arrowprops=dict(arrowstyle="-",color=caust),color=caust)
p.scatter(*lens,c="#333e4e",marker="+",s=80,label="Lens centre")
p.set_title("Source plane | tangential caustic detail",loc="left")
plane(p)
p.legend(loc="lower left",fontsize=9)
p=ax[1,0]
x=np.arange(3);w=.25
ob=values("observed_ratio")[1:];pa=values("paper_ratio")[1:];ca=values("table4_ratio")[1:]
p.bar(x-w,ob,w,yerr=.2*np.sqrt(2)*ob,capsize=3,color="#b2bfcd",label="MERLIN observed")
p.bar(x,pa,w,color=crit,label="Paper prediction")
p.bar(x+w,ca,w,color=orange,label="C prediction")
p.set_xticks(x,["B/A","C/A","D/A"])
p.set(ylabel="Unsigned flux ratio",ylim=(0,1.15))
p.set_title("Flux ratios | observation vs model",loc="left")
p.legend(fontsize=8,loc="upper right");p.grid(axis="y",alpha=.2);p.set_axisbelow(True)
p=ax[1,1]
x=np.arange(4);w=.34
p.bar(x-w/2,values("paper_delay_h_inv_days"),w,color=crit,label="Paper")
p.bar(x+w/2,values("table4_delay_h_inv_days"),w,color=orange,label="C prediction")
p.set_xticks(x,[r["image"] for r in rows]);p.set_ylabel("Delay relative to C (h⁻¹ days)")
p.set_title("Arrival times | historical redshift assumptions",loc="left")
p.legend(fontsize=9);p.grid(axis="y",alpha=.2);p.set_axisbelow(True)
p.set_ylim(0,3.1)
fig.get_layout_engine().set(rect=(0,.035,1,.965))
fig.text(.5,.009,"Marlow et al. (1999), AJ 118, 654–658, Tables 2, 4 & 5 • DOI 10.1086/300987 • independent C11 reconstruction",ha="center",fontsize=9,color="#445266")
out=a.output or prefix+"_comparison.png"
fig.savefig(out,dpi=160,bbox_inches="tight")
print(out)
