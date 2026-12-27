#!/usr/bin/env python3
"""Optional visualisation of actual C output; no lens calculations."""
import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from PIL import Image

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("prefix", help="Same output prefix passed to lens")
parser.add_argument("--output", help="PNG path; defaults to PREFIX_analysis.png")
args = parser.parse_args()
pref = args.prefix
cfg = json.loads(Path(pref + "_config.json").read_text())
w = cfg["field_width"]
extent = [-w/2,w/2,-w/2,w/2]
critical = np.genfromtxt(pref + "_critical.csv", delimiter=",", names=True)
pseudo = np.genfromtxt(pref + "_pseudocaustic.csv", delimiter=",", names=True)
I = np.asarray(Image.open(pref + ".pgm"), dtype=float) / 65535
P = np.asarray(Image.open(pref + "_parity.ppm"))
sx, sy, sig = cfg["source_x"], cfg["source_y"], cfg["sigma"]

plt.rcParams.update({"font.size":10,"axes.titlesize":13,"axes.labelsize":10,
    "font.family":"DejaVu Sans","figure.facecolor":"#f5f7fa","axes.facecolor":"white",
    "axes.spines.top":False,"axes.spines.right":False})
fig, axes = plt.subplots(2, 2, figsize=(10.8, 10), constrained_layout=True)
fig.suptitle("Strong gravitational lens • SIE + external shear", fontsize=19, fontweight="bold")
cyan="#29c4d4"; orange="#d06b28"; blue="#17648d"; pink="#a53172"

a=axes[0,0]
img=a.imshow(I, origin="upper", extent=extent, cmap="magma", vmin=0,vmax=1)
if critical.size: a.plot(critical["theta_x"],critical["theta_y"],color=cyan,lw=1.1,ls="--",label="Critical curve")
a.set_title("Image plane | lensed surface brightness", loc="left")
if critical.size: a.legend(loc="upper right",facecolor="#121622",labelcolor="white",framealpha=.9)
fig.colorbar(img,ax=a,label="Surface brightness / source peak",fraction=.046,pad=.04)

a=axes[0,1]
a.imshow(P,origin="upper",extent=extent,interpolation="nearest")
if critical.size: a.plot(critical["theta_x"],critical["theta_y"],color="#17212c",lw=1.2)
a.set_title("Image plane | parity sign",loc="left")
a.text(.02,.98,"Positive  (+)  •  blue\nNegative (−)  •  orange",transform=a.transAxes,va="top",ha="left",
    bbox=dict(facecolor="white",alpha=.92,edgecolor="none",pad=6))
for a in axes[0,:]:
    a.set(xlim=extent[:2],ylim=extent[2:],xlabel="θx (arcsec)",ylabel="θy (arcsec)",aspect="equal")

def source_plot(a, zoom):
    if critical.size:
        a.plot(critical["beta_x"],critical["beta_y"], color=pink,lw=2,label="Tangential caustic")
        if np.ptp(critical["beta_x"])<1e-10 and np.ptp(critical["beta_y"])<1e-10:
            a.scatter([0],[0],color=pink,s=22,zorder=4)
    if pseudo.size:
        a.plot(pseudo["beta_x"],pseudo["beta_y"],color=blue,ls="--",lw=1.4,label="Pseudocaustic")
    for k,alpha in ((2,.08),(1,.22)):
        a.add_patch(Circle((sx,sy), k*sig,facecolor=orange,edgecolor=orange,alpha=alpha))
        a.add_patch(Circle((sx,sy),k*sig,facecolor="none",edgecolor=orange,lw=.9,ls=":" if k==2 else "-"))
    a.scatter([sx],[sy],marker="+",color=orange,zorder=5,label="Source centre; 1σ, 2σ")
    radius=max(abs(sx)+2.5*sig,abs(sy)+2.5*sig,0.01)
    if critical.size:
        radius=max(radius,np.abs(critical["beta_x"]).max(),np.abs(critical["beta_y"]).max())
    if not zoom and pseudo.size:
        radius=max(radius,np.abs(pseudo["beta_x"]).max(),np.abs(pseudo["beta_y"]).max())
    radius*=1.15
    a.set(xlim=(-radius,radius),ylim=(-radius,radius),xlabel="βx (arcsec)",ylabel="βy (arcsec)",aspect="equal")
    a.grid(True,color="#d8e1eb",lw=.6)
    a.set_axisbelow(True)
source_plot(axes[1,0],False)
source_plot(axes[1,1],True)
axes[1,0].set_title("Source plane | full topology",loc="left")
axes[1,1].set_title("Source plane | caustic detail",loc="left")
axes[1,0].legend(loc="upper right",fontsize=8,framealpha=.9)
axes[1,1].text(.02,.02,
    f'b = {cfg["b"]:.2f}″   q = {cfg["q"]:.2f}\nγ₁ = {cfg["gamma1"]:.2f}   γ₂ = {cfg["gamma2"]:.2f}',
    transform=axes[1,1].transAxes,va="bottom",bbox=dict(facecolor="white",edgecolor="none",alpha=.9))
output=args.output or pref+"_analysis.png"
fig.savefig(output,dpi=150)
print(output)
