import pandas as pd, numpy as np, os
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import rcParams
from scipy.stats import pearsonr, mannwhitneyu
rcParams.update({"font.family":"Liberation Sans","font.size":8,"axes.linewidth":0.8,
                 "xtick.major.width":0.8,"ytick.major.width":0.8,"axes.labelsize":8.5,"legend.fontsize":7.5})
ef=pd.read_pickle("out/ef.pkl"); meta=pd.read_pickle("out/meta.pkl")
sup=pd.read_pickle(os.path.expanduser("~/work/sup.pkl"))
samples=[str(i) for i in range(1,101)]
P=ef[samples].to_numpy(float)>1
m=meta.set_index('ID').loc[[int(s) for s in samples]]
dis=(m['Disease']=='COPD').to_numpy()
n=P.sum(0)

fig,axes=plt.subplots(1,3,figsize=(7.5,2.7),dpi=300,gridspec_kw={'width_ratios':[1,1,0.85]})
for ax,pl,title in [(axes[0],'LY1','Plate 1'),(axes[1],'LY2','Plate 2')]:
    a=sup[f'{pl}_PC_1'].to_numpy(float); b=sup[f'{pl}_PC_2'].to_numpy(float)
    r=pearsonr(a,b)[0]
    ax.scatter(np.log10(a+1),np.log10(b+1),s=1.6,c="#4D4D4D",alpha=0.35,linewidths=0,rasterized=True)
    lim=max(np.log10(a+1).max(),np.log10(b+1).max())*1.05
    ax.plot([0,lim],[0,lim],ls="--",lw=0.7,c="#C8102E")
    ax.set_xlim(-0.05,lim); ax.set_ylim(-0.05,lim)
    ax.set_xlabel("Replicate 1, log$_{10}$(reads + 1)")
    ax.set_ylabel("Replicate 2, log$_{10}$(reads + 1)")
    ax.set_title(("a  " if pl=='LY1' else "b  ")+title,loc="left",fontweight="bold",fontsize=9)
    ax.text(0.04,0.95,f"$r$ = {r:.3f}\n{len(a):,} peptides",transform=ax.transAxes,va="top",fontsize=7.5)
    for s in ("top","right"): ax.spines[s].set_visible(False)
ax=axes[2]
data=[n[~dis],n[dis]]
bp=ax.boxplot(data,widths=0.55,showfliers=False,patch_artist=True,
              medianprops=dict(color="black",lw=1.0),whiskerprops=dict(lw=0.8),capprops=dict(lw=0.8))
for patch,c in zip(bp['boxes'],["#BFD3E6","#F4C2C2"]):
    patch.set_facecolor(c); patch.set_edgecolor("black"); patch.set_linewidth(0.8)
rng=np.random.default_rng(42)
for i,d in enumerate(data,start=1):
    ax.scatter(rng.normal(i,0.07,len(d)),d,s=7,c="#404040",alpha=0.65,linewidths=0,zorder=3)
ax.set_xticks([1,2]); ax.set_xticklabels(["HC\n(n = 50)","COPD\n(n = 50)"])
ax.set_ylabel("Positive peptides per sample")
ax.set_title("c",loc="left",fontweight="bold",fontsize=9)
p=mannwhitneyu(n[dis],n[~dis]).pvalue
ax.text(0.5,0.96,f"Wilcoxon $p$ = {p:.2f}",transform=ax.transAxes,ha="center",va="top",fontsize=7.5)
for s in ("top","right"): ax.spines[s].set_visible(False)
plt.tight_layout(pad=0.6)
dst=os.path.expanduser("~/mnt/PhIP-seq数据-26.3.17/paper/revision_20261221/Supplementary Figure 1. Quality control of PhIP-Seq assay performance and peptide detection summary.tif")
plt.savefig(dst,dpi=300,format="tiff",pil_kwargs={"compression":"tiff_lzw"})
print("written",dst,os.path.getsize(dst))
