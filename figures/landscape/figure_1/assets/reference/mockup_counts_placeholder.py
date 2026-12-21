import numpy as np, matplotlib.pyplot as plt, matplotlib as mpl
from matplotlib.colors import LinearSegmentedColormap
mpl.rcParams['font.family']='DejaVu Sans'
tps=["Pre","D20","D40","P10","P15–45m","P3.5–4h","P24h"]
grps=["RE","EE","CON"]
rows=[("Blood","TX"),("Blood","MX"),("Blood","PX"),("Blood","ATAC"),("Blood","Meth"),
      ("Adipose","TX"),("Adipose","MX"),("Adipose","PX"),("Adipose","ATAC"),("Adipose","Meth"),
      ("Muscle","TX"),("Muscle","MX"),("Muscle","PX"),("Muscle","PPX"),("Muscle","ATAC"),("Muscle","Meth")]
# eyeballed from current panel C: dict[group][tp] = list aligned with rows (None = not collected)
N=None
d={"RE":{
 "Pre":[58,65,17,8,10, 70,70,8,10,10, 70,67,65,65,10,10],
 "D20":[N]*16,"D40":[N]*16,
 "P10":[63,68,16,N,N]+[N]*11,
 "P15–45m":[58,64,17,10,12, 15,15,N,N,N, 35,32,30,30,8,N],
 "P3.5–4h":[33,37,8,7,8, 32,32,6,N,10, 35,33,32,32,8,N],
 "P24h":[35,38,10,7,8, 18,18,N,N,N, 35,35,34,34,7,N]},
"EE":{
 "Pre":[58,63,12,10,10, 62,62,6,9,10, 62,62,60,60,10,10],
 "D20":[55,62,13,N,N]+[N]*11,"D40":[55,57,10,N,N]+[N]*11,
 "P10":[55,60,13,N,N]+[N]*11,
 "P15–45m":[55,62,13,10,10, 12,12,N,N,N, 26,26,25,25,8,N],
 "P3.5–4h":[26,28,6,6,6, 25,25,5,N,6, 24,24,23,23,6,N],
 "P24h":[28,30,8,6,6, 18,20,N,N,N, 30,30,29,29,6,N]},
"CON":{
 "Pre":[33,36,12,8,10, 36,36,6,8,12, 36,36,35,35,8,10],
 "D20":[33,35,12,N,N]+[N]*11,"D40":[34,36,12,N,N]+[N]*11,
 "P10":[32,33,12,N,N]+[N]*11,
 "P15–45m":[34,36,12,8,10, 10,10,N,N,N, 18,18,17,17,8,N],
 "P3.5–4h":[15,15,5,5,6, 12,12,4,N,6, 14,14,13,13,5,N],
 "P24h":[18,18,6,5,6, 10,10,N,N,N, 18,18,17,17,5,N]}}
nR=len(rows); nC=len(tps)*3
M=np.full((nR,nC),np.nan)
for ti,t in enumerate(tps):
  for gi,g in enumerate(grps):
    for ri,v in enumerate(d[g][t]):
      if v is not None: M[ri,ti*3+gi]=v
cmap=LinearSegmentedColormap.from_list("b",["#eef3fa","#9ecae1","#3182bd","#08306b"])
cmap.set_bad("#f4f4f4")
fig,ax=plt.subplots(figsize=(7.0,3.1),dpi=300)
# insert small gaps between timepoints by drawing cells manually
gap=0.35; tissgap=0.35
def xpos(c): return c + (c//3)*gap
def ypos(r): return r + (0 if r<5 else tissgap if r<10 else 2*tissgap)
norm=mpl.colors.Normalize(0,72)
for r in range(nR):
  for c in range(nC):
    v=M[r,c]; x=xpos(c); y=ypos(r)
    fc="#f4f4f4" if np.isnan(v) else cmap(norm(v))
    ax.add_patch(plt.Rectangle((x,y),0.94,0.9,fc=fc,ec="none"))
    if not np.isnan(v):
      ax.text(x+0.47,y+0.47,f"{int(v)}",ha="center",va="center",fontsize=4.6,
              color="white" if v>40 else "#222")
W=xpos(nC-1)+1; H=ypos(nR-1)+1
ax.set_xlim(-4.2,W); ax.set_ylim(H,-1.9); ax.axis("off")
gc={"RE":"#5bb89a","EE":"#e8935a","CON":"#9a8cc4"}
for ti,t in enumerate(tps):
  x0=xpos(ti*3)
  ax.text(x0+1.47,-1.35,t,ha="center",va="center",fontsize=6.2,fontweight="bold")
  for gi,g in enumerate(grps):
    ax.add_patch(plt.Rectangle((x0+gi,-0.75),0.94,0.55,fc=gc[g],ec="none"))
    ax.text(x0+gi+0.47,-0.47,g,ha="center",va="center",fontsize=3.9,color="white",fontweight="bold")
for r,(tis,ome) in enumerate(rows):
  ax.text(-0.25,ypos(r)+0.45,ome,ha="right",va="center",fontsize=5.2)
for tis,(a,b) in {"Blood":(0,4),"Adipose":(5,9),"Muscle":(10,15)}.items():
  y0=ypos(a); y1=ypos(b)+0.9
  ax.plot([-3.0,-3.0],[y0,y1],color="#555",lw=0.7,clip_on=False)
  ax.text(-3.3,(y0+y1)/2,tis,rotation=90,ha="right",va="center",fontsize=6,fontweight="bold",clip_on=False)
cax=fig.add_axes([0.905,0.12,0.012,0.45])
cb=mpl.colorbar.ColorbarBase(cax,cmap=cmap,norm=norm); cb.ax.tick_params(labelsize=5,length=2)
cb.set_label("N samples",fontsize=5.5); cb.outline.set_linewidth(0.3)
fig.text(0.04,0.95,"C",fontsize=11,fontweight="bold")
fig.text(0.5,0.015,"TX transcriptomics · MX metabolomics · PX proteomics · PPX phosphoproteomics · ATAC chromatin accessibility · Meth methylation   |   grey = not collected",
         ha="center",fontsize=4.6,color="#444")
plt.subplots_adjust(left=0.02,right=0.89,top=0.93,bottom=0.06)
fig.savefig("/sessions/busy-youthful-bell7f937c/mnt/outputs/panelC_heatmap_mockup.png",dpi=300)
