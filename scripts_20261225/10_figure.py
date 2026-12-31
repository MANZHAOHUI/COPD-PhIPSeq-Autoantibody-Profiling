import pandas as pd, numpy as np, os
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import rcParams
rcParams.update({"font.family":"Liberation Sans","font.size":8,"axes.linewidth":0.8,
                 "xtick.major.width":0.8,"ytick.major.width":0.8,"axes.labelsize":8.5,
                 "axes.titlesize":9,"legend.fontsize":7.5})
ef=pd.read_pickle("out/ef.pkl"); meta=pd.read_pickle("out/meta.pkl")
samples=[str(i) for i in range(1,101)]
E=ef[samples].to_numpy(float); P=E>1
m=meta.set_index('ID').loc[[int(s) for s in samples]]
dis=(m['Disease']=='COPD').to_numpy()
sub=np.load("out/sub.npy"); pdis=np.load("out/pdis.npy"); page=np.load("out/page.npy"); qage=np.load("out/qage.npy")
hits=pd.read_csv("out/A1b_disease_hits_age.csv"); agem=pd.read_csv("out/A2_age_marker_peptides.csv")
regs=pd.read_csv("out/C2_region_seropositivity.csv")
pid=ef['Peptide_ID'].to_numpy(); gene=ef['GeneName'].to_numpy()
ok=~np.isnan(page)
x=-np.log10(np.where(ok,page,np.nan)); y=-np.log10(pdis)
hitset=set(hits['Peptide_ID']); ageset=set(agem['Peptide_ID'])
ish=np.array([pid[i] in hitset for i in sub]); isa=np.array([pid[i] in ageset for i in sub])

fig,axes=plt.subplots(1,2,figsize=(7.2,3.2),dpi=300)
ax=axes[0]
base=ok&~ish&~isa
ax.scatter(x[base],y[base],s=3,c="#BFBFBF",linewidths=0,rasterized=True,label="other peptides")
ax.scatter(x[ok&isa],y[ok&isa],s=26,facecolors="none",edgecolors="#1F6FB4",linewidths=1.1,label="age-associated (FDR < 0.05 within HC)")
ax.scatter(x[ok&ish],y[ok&ish],s=26,c="#C8102E",linewidths=0,label="COPD-associated (FDR < 0.05)")
ax.axhline(-np.log10(0.05),ls=":",lw=0.7,c="k"); ax.axvline(-np.log10(0.05),ls=":",lw=0.7,c="k")
ax.set_xlabel("Association with age within healthy controls\n$-$log$_{10}$ $p$")
ax.set_ylabel("Association with disease status\n$-$log$_{10}$ $p$")
ax.set_title("a",loc="left",fontweight="bold")
ax.legend(frameon=False,loc="upper right",handletextpad=0.4,borderpad=0.2)
for s in ("top","right"): ax.spines[s].set_visible(False)

ax=axes[1]
ax.plot([0,100],[0,100],ls="--",lw=0.7,c="#999999")
ac=[200*P[ef.index[ef['Peptide_ID']==p][0],dis].mean() for p in agem['Peptide_ID']]
ah=[200*P[ef.index[ef['Peptide_ID']==p][0],~dis].mean() for p in agem['Peptide_ID']]
ax.scatter(ah,ac,s=34,facecolors="none",edgecolors="#1F6FB4",linewidths=1.2,label="age-associated peptides (n = 6)")
rh=[int(s.split('/')[0])*2 for s in regs['seropositivity_HC']]
rc=[int(s.split('/')[0])*2 for s in regs['seropositivity_COPD']]
ax.scatter(rh,rc,s=34,c="#C8102E",linewidths=0,label="COPD-associated regions (n = 7)")
label={'QTRT1':(6,-2),'STMN4':(6,-2),'NP_001357208.1/NP_001357215.1/RGS6':(6,-2),
       'NUPR1':(6,-9),'YTHDC1':(6,-2),'PSMB11':(6,4),'CDC73':(-6,-9)}
for h,c,g in zip(rh,rc,regs['genes']):
    dx,dy=label.get(g,(6,-2))
    nm='RGS6' if 'RGS6' in g else g.split('/')[0]
    ha='right' if dx<0 else 'left'
    ax.annotate(nm,(h,c),textcoords="offset points",xytext=(dx,dy),fontsize=6.5,color="#C8102E",ha=ha)
ax.set_xlim(-4,100); ax.set_ylim(-4,100)
ax.set_xlabel("Seropositivity in healthy controls (%)")
ax.set_ylabel("Seropositivity in COPD (%)")
ax.set_title("b",loc="left",fontweight="bold")
ax.legend(frameon=False,loc="upper left",handletextpad=0.4,borderpad=0.2)
for s in ("top","right"): ax.spines[s].set_visible(False)
plt.tight_layout(pad=0.6)
dst=os.path.expanduser("~/mnt/PhIP-seq数据-26.3.17/paper/revision_20261221/Supplementary Figure 4. Age-associated and COPD-associated reactivities are distinct sets of peptides.tif")
plt.savefig(dst,dpi=300,format="tiff",pil_kwargs={"compression":"tiff_lzw"})
print("written",dst,os.path.getsize(dst))
png=os.path.expanduser("~/work/analysis/out/suppfig4.png"); plt.savefig(png,dpi=150); print(png)
