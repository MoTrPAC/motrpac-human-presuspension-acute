exec(open('/tmp/mock.py').read().split("nR=len(rows)")[0])
import numpy as np, matplotlib.pyplot as plt, matplotlib as mpl
from PIL import Image
from matplotlib.offsetbox import OffsetImage, AnnotationBbox
SRC='/sessions/busy-youthful-bell7f937c/mnt/uploads/8e9eb81d-a693-4ead-8654-3417c5e35ab0-1797805794453_image.png'
src=Image.open(SRC).convert('RGB'); A=np.array(src).astype(float)
teal=np.array([145,208,189.])
def icon(box,kill_red=False,only_red=False):
    x0,y0,x1,y1=box; c=A[y0:y1,x0:x1].copy()
    dist=np.sqrt(((c-teal)**2).sum(-1))
    alpha=np.clip((dist-18)/35,0,1)
    if kill_red:
        red=(c[...,0]>150)&(c[...,1]<120); alpha[red]=0
    if only_red:
        red=(c[...,0]>140)&(c[...,0]-c[...,1]>40); alpha[~red]=0
    rgba=np.dstack([c/255,alpha])
    im=Image.fromarray((rgba*255).astype(np.uint8),'RGBA')
    return np.array(im.resize((im.width*6,im.height*6),Image.LANCZOS))/255
ic={"Blood":icon((105,283,118,319)),"Adipose":icon((116,295,147,319),kill_red=True),"Muscle":icon((118,281,153,300),only_red=True)}
gbg={"RE":np.array([145,208,189.]),"EE":np.array([237,178,134.]),"CON":np.array([188,186,218.])}
def gicon(box,bgc):
    x0,y0,x1,y1=box; c=A[y0:y1,x0:x1].copy()
    alpha=np.clip((np.sqrt(((c-bgc)**2).sum(-1))-18)/35,0,1)
    im=Image.fromarray((np.dstack([c/255,alpha])*255).astype(np.uint8),'RGBA')
    return np.array(im.resize((im.width*6,im.height*6),Image.LANCZOS))/255
grp_img={g:gicon(b,gbg[g]) for g,b in {"RE":(45,283,90,318),"EE":(45,330,90,364),"CON":(45,377,90,411)}.items()}
omes=["TX","MX","PX","PPX","ATAC","Meth"]
ocol={"TX":"#3a7dbf","MX":"#7a5a1e","PX":"#2e9a48","PPX":"#f0a43a","ATAC":"#8c1d4a","Meth":"#e48fbf"}
tiss=["Blood","Adipose","Muscle"]
idx={r:i for i,r in enumerate(rows)}
def val(g,t,s,o):
    i=idx.get((s,o)); return 0 if i is None or d[g][t][i] is None else d[g][t][i]
rowbg={"RE":"#91d0bd","EE":"#edb286","CON":"#bcbada"}
W,H=7.0,3.7
fig=plt.figure(figsize=(W,H),dpi=300)
L,R=0.105,0.995; gw=(R-L)/7; pad=0.005
yT=0.80; gh=0.195; bottom_icons=0.075
# ---- timeline bar (from panel B) ----
bar_y=0.935; bh=0.04
segs=[("30 Min Rest",0.0,0.17,"white"),("40 Min Exercise",0.17,0.40,"#8cc56f"),("4 Hours Rest",0.40,0.86,"white"),("",0.86,0.89,"#333"),("30 Min",0.89,1.0,"white")]
bx0=L; bw=R-L
for lab,a,b,c in segs:
    fig.patches.append(mpl.patches.Rectangle((bx0+a*bw,bar_y),(b-a)*bw,bh,transform=fig.transFigure,fc=c,ec="#333",lw=0.5))
    if lab: fig.text(bx0+(a+b)/2*bw,bar_y+bh/2,lab,ha="center",va="center",fontsize=5.5)
fig.text(bx0+0.43*bw,0.99,"Day 1",ha="center",va="center",fontsize=5.5,color="#777")
fig.text(bx0+0.945*bw,0.99,"Day 2",ha="center",va="center",fontsize=5.5,color="#777")
fig.lines.append(mpl.lines.Line2D([bx0,bx0+0.40*bw],[0.99,0.99],transform=fig.transFigure,color="#aaa",lw=0.4,ls=(0,(1,1.5))))
fig.lines.append(mpl.lines.Line2D([bx0+0.46*bw,bx0+0.88*bw],[0.99,0.99],transform=fig.transFigure,color="#aaa",lw=0.4,ls=(0,(1,1.5))))
# where each sample sits on the bar (fraction of bar) -> connector to header box
anchor=[0.17,0.285,0.40,0.43,0.48,0.84,0.945]
hdr=["Pre-Ex","During\n20 Min","During\n40 Min","Post\n10 Min","Post\n15–45 Min","Post\n3.5/4 Hrs","Post\n24 Hrs"]
hh=0.06; hy=yT+0.005
for ti,lab in enumerate(hdr):
    x0=L+ti*gw+pad; cx=x0+(gw-2*pad)/2
    fig.patches.append(mpl.patches.Rectangle((x0,hy),gw-2*pad,hh,transform=fig.transFigure,fc="white",ec="#555",lw=0.5))
    fig.text(cx,hy+hh/2,lab,ha="center",va="center",fontsize=5.2,fontweight="bold",linespacing=0.95)
    ax_=bx0+anchor[ti]*bw; mid=(bar_y+hy+hh)/2
    fig.lines.append(mpl.lines.Line2D([ax_,ax_,cx,cx],[bar_y,mid,mid,hy+hh],transform=fig.transFigure,color="#555",lw=0.4))
# ---- grid ----
for gi,g in enumerate(grps):
    y0=yT-(gi+1)*gh
    fig.patches.append(mpl.patches.Rectangle((0.005,y0+pad),R-0.005,gh-2*pad,transform=fig.transFigure,fc=rowbg[g],ec="#666",lw=0.4,zorder=0))
    gax=fig.add_axes([0.012,y0+pad*2,0.075,gh-4*pad]); gax.imshow(grp_img[g]); gax.axis("off"); gax.set_zorder(3)
    for ti,t in enumerate(tps):
        ax=fig.add_axes([L+ti*gw+pad, y0+pad*1.6, gw-2*pad, gh-3.2*pad])
        ax.set_facecolor((1,1,1,0.82)); ax.set_zorder(3)
        bh_=0.135; XMAX=75; ICON=-XMAX*0.25   # icon zone = left 20% of cell
        for si,s_ in enumerate(tiss):
            present=False
            for oi,o in enumerate(omes):
                v=val(g,t,s_,o)
                if v:
                    present=True
                    ax.barh(si+(oi-2.5)*bh_,v,height=bh_*0.9,color=ocol[o],lw=0)
            if present:
                ab=AnnotationBbox(OffsetImage(ic[s_],zoom={"Blood":0.055,"Adipose":0.06,"Muscle":0.055}[s_]),
                    (ICON/2,si),frameon=False,annotation_clip=False)
                ax.add_artist(ab)
        ax.axvline(0,color="#999",lw=0.4)
        ax.set_xlim(ICON,XMAX); ax.set_ylim(2.5,-0.5)
        ax.set_yticks([]); ax.set_xticks([])
        ax.grid(axis="x",color="#ddd",lw=0.3); ax.set_axisbelow(True)
        for sp in ax.spines.values(): sp.set_color("#666"); sp.set_linewidth(0.4)
        if gi==2:
            ax.set_xticks([0,35,70]); ax.tick_params(axis="x",labelsize=4.2,length=1.5,pad=1,width=0.4)
        else:
            ax.set_xticks([0,35,70]); ax.tick_params(axis="x",length=0,labelbottom=False)
fig.text(0.003,yT-1.5*gh,"",fontsize=5)
fig.text((L+R)/2,yT-3*gh-0.045,"Number of samples",ha="center",va="center",fontsize=5)
# ome legend
hx=0.20
for oi,(o,full) in enumerate(zip(omes,["Transcriptomics","Metabolomics","Proteomics","Phosphoproteomics","Chromatin accessibility (ATAC)","Methylation"])):
    xs=[0.13,0.25,0.37,0.48,0.62,0.80][oi]
    fig.patches.append(mpl.patches.Rectangle((xs,0.10),0.012,0.022,transform=fig.transFigure,fc=ocol[o],ec="none"))
    fig.text(xs+0.016,0.111,full,va="center",fontsize=5)
fig.text(0.005,0.955,"B",fontsize=11,fontweight="bold")
fig.savefig("/sessions/busy-youthful-bell7f937c/mnt/outputs/panelBC_merged_mockup_v2.png",dpi=300,bbox_inches="tight",pad_inches=0.03)
