#!/usr/bin/env python3
"""Visualise the C-generated point images, Fermat surface and relative delays."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("prefix",help="Output prefix of a run with --fermat-grid N (and without --point-only)")
parser.add_argument("--output",help="PNG filename; defaults to PREFIX_arrival.png")
args=parser.parse_args()
prefix=args.prefix
cfg=json.loads(Path(prefix+"_config.json").read_text())
with open(prefix+"_images.csv",newline="") as f:
    images=list(csv.DictReader(f))
grid=np.genfromtxt(prefix+"_fermat.csv",delimiter=",",names=True)
curve=np.genfromtxt(prefix+"_critical.csv",delimiter=",",names=True)
N=cfg["fermat_grid"]
if not N or grid.size!=N*N: parser.error("Run lens with --fermat-grid N first.")
if cfg["point_only"]: parser.error("Run lens without --point-only to generate the lensed brightness image.")
w=cfg["field_width"]
extent=[-w/2,w/2,-w/2,w/2]
I=np.asarray(Image.open(prefix+".pgm"),dtype=float)/65535
X=grid["theta_x"].reshape(N,N)
Y=grid["theta_y"].reshape(N,N)
Z=grid["fermat_arcsec2"].reshape(N,N)
have_days=cfg["time_delay_distance_mpc"] is not None
status=cfg["solver_status"]

plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,
    "axes.titlesize":13,"figure.facecolor":"#f7f9fc","axes.facecolor":"white",
    "axes.spines.top":False,"axes.spines.right":False})
fig,axes=plt.subplots(2,2,figsize=(11,10),constrained_layout=True)
fig.suptitle("Point images and gravitational time delays",fontsize=20,fontweight="bold")
styles={"minimum":("#f9da70","o"),"saddle":("#fa82b6","D"),
        "maximum":("#75d4df","s"),"critical":("white","X")}

def mark_images(ax,dark):
    for p in images:
        x,y=float(p["theta_x"]),float(p["theta_y"])
        if p["in_field"]!="1":continue
        color,marker=styles[p["type"]]
        ax.scatter(x,y,s=65,marker=marker,facecolor=color,
                   edgecolor="#263142",linewidth=.9,zorder=9)
        ax.annotate(p["image"],(x,y),xytext=(6,6),textcoords="offset points",
                    fontweight="bold",color="white" if dark else "#172437",
                    bbox=dict(facecolor="#182635" if dark else "white",edgecolor="none",alpha=.8,pad=1),zorder=10)
def plane(ax):
    ax.set(xlim=extent[:2],ylim=extent[2:],aspect="equal",xlabel="θx (arcsec)",ylabel="θy (arcsec)")

ax=axes[0,0]
ax.imshow(I,extent=extent,origin="upper",cmap="magma",vmin=0,vmax=1)
if curve.size: ax.plot(curve["theta_x"],curve["theta_y"],color="#79d7ed",ls="--",lw=1,label="Critical curve")
mark_images(ax,True)
plane(ax)
ax.set_title("Lensed brightness + point images",loc="left")
if curve.size: ax.legend(loc="upper right",facecolor="#182635",labelcolor="white")

ax=axes[0,1]
# Report relative Fermat surface, not arbitrary absolute potential.
reference=float(images[0]["fermat_arcsec2"]) if images else float(np.min(Z))
rel=Z-reference
lo=float(np.min(rel)); hi=float(np.max(rel))
if hi==lo: hi=lo+1e-12
cs=ax.contourf(X,Y,rel,levels=np.linspace(lo,hi,28),cmap="viridis")
ax.contour(X,Y,rel,levels=np.linspace(lo,hi,14),colors="white",linewidths=.45,alpha=.65)
mark_images(ax,True)
plane(ax);ax.set_title("Fermat arrival-time surface",loc="left")
fig.colorbar(cs,ax=ax,fraction=.047,pad=.03,label="Relative Fermat potential (arcsec²)")

ax=axes[1,0]
if images:
    ids=[str(p["image"]) for p in images]
    delays=[float(p["delay_days"] if have_days else p["relative_fermat_arcsec2"]) for p in images]
    colors=[styles[p["type"]][0] for p in images]
    bars=ax.barh(ids,delays,color=colors,edgecolor="#5c6a80")
    ax.invert_yaxis();ax.set_xlim(0,max(max(delays)*1.25,1e-8))
    for bar,value in zip(bars,delays):
        ax.text(value+max(max(delays)*.025,1e-10),bar.get_y()+bar.get_height()/2,f"{value:.3g}",va="center")
    ax.set_xlabel("Delay from first image (days)" if have_days else "Relative Fermat potential (arcsec²)")
    ax.set_ylabel("Image in arrival order")
    ax.grid(axis="x",alpha=.2);ax.set_axisbelow(True)
else:
    ax.text(.5,.5,"No discrete image catalogue",transform=ax.transAxes,ha="center")
    ax.set_axis_off()
ax.set_title("Relative arrival times",loc="left")

ax=axes[1,1]
ax.axis("off");ax.set_title("Point-image catalogue",loc="left")
if images:
    data=[[p["image"],f'{float(p["theta_x"]):+.3f}',f'{float(p["theta_y"]):+.3f}',
        f'{float(p["mu_signed"]):+.2f}',p["type"]] for p in images]
    table=ax.table(cellText=data,colLabels=["Image","θx (″)","θy (″)","μ signed","Type"],
                   cellLoc="center",colLoc="center",bbox=[0,.48,1,.46])
    table.auto_set_font_size(False);table.set_fontsize(10)
    for (r,c),cell in table.get_celld().items():
        cell.set_edgecolor("#d7dee6")
        cell.set_facecolor("#eaf0f7" if r==0 else ("#ffffff" if r%2 else "#f5f7fa"))
        if r==0:cell.set_text_props(fontweight="bold")
    ax.text(0,.37,"●  Minimum     ◆  Saddle",fontsize=11,fontweight="medium",transform=ax.transAxes)
    ax.text(0,.29,"μ is signed; flux depends on |μ|.",transform=ax.transAxes,fontsize=10)
else:
    ax.text(0,.75,"Continuous ring" if status=="einstein_ring" else "No discrete solutions reported.",transform=ax.transAxes)
dist=(f'Illustrative DΔt = {cfg["time_delay_distance_mpc"]:g} Mpc' if have_days else "No time-delay distance supplied")
ax.text(0,.17,dist,transform=ax.transAxes,fontsize=10)
ax.text(0,.09,f'b = {cfg["b"]:g}″    q = {cfg["q"]:g}    γ₁ = {cfg["gamma1"]:g}    γ₂ = {cfg["gamma2"]:g}',transform=ax.transAxes,fontsize=10)
ax.text(0,.02,f'Solver status: {status}'+(" (near-boundary warning)" if cfg["solver_warnings"] else ""),transform=ax.transAxes,fontsize=10)
out=args.output or prefix+"_arrival.png"
fig.savefig(out,dpi=150)
print(out)
