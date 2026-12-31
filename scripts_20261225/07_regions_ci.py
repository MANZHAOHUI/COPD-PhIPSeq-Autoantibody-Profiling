import pandas as pd, numpy as np
from collections import defaultdict
from scipy.stats import fisher_exact, norm
ef=pd.read_pickle("out/ef.pkl"); meta=pd.read_pickle("out/meta.pkl"); keep=np.load("out/keep.npy")
samples=[str(i) for i in range(1,101)]
E=ef[samples].to_numpy(float); P=E>1
m=meta.set_index('ID').loc[[int(s) for s in samples]]
dis=(m['Disease']=='COPD').to_numpy()
reg=pd.read_csv("out/C1_epitope_regions.csv")
sub=np.where(keep)[0]; seqs=ef['Peptide'].to_numpy(); K=20
parent=list(range(len(sub)))
def find(x):
    while parent[x]!=x: parent[x]=parent[parent[x]]; x=parent[x]
    return x
kmap=defaultdict(list)
for j,i in enumerate(sub):
    s=seqs[i]
    for t in range(len(s)-K+1): kmap[s[t:t+K]].append(j)
for k,v in kmap.items():
    for x in v[1:]:
        ra,rb=find(v[0]),find(x)
        if ra!=rb: parent[rb]=ra
groups=defaultdict(list)
for j in range(len(sub)): groups[find(j)].append(j)

def wilson(k,n):
    if n==0: return (np.nan,np.nan)
    z=1.959963985; p=k/n; d=1+z*z/n
    c=(p+z*z/(2*n))/d; h=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return c-h,c+h
def newcombe(k1,n1,k2,n2):
    l1,u1=wilson(k1,n1); l2,u2=wilson(k2,n2); p1,p2=k1/n1,k2/n2
    lo=(p1-p2)-np.sqrt((p1-l1)**2+(u2-p2)**2)
    hi=(p1-p2)+np.sqrt((u1-p1)**2+(p2-l2)**2)
    return lo,hi

rows=[]
for _,r in reg[reg['sig']].iterrows():
    root=int(r['region_id'][1:]); members=[sub[j] for j in groups[root]]
    pids=list(ef['Peptide_ID'].to_numpy()[members]); genes=sorted(set(ef['GeneName'].to_numpy()[members]))
    a=int(r['COPD_pos']); c=int(r['HC_pos'])
    lo,hi=newcombe(a,50,c,50); orr,pf=fisher_exact([[a,50-a],[c,50-c]])
    rows.append(dict(region=r['region_id'],genes="/".join(genes),n_peptides=len(members),
        peptides="; ".join(pids),
        seropositivity_COPD=f"{a}/50 ({a*2}%)",seropositivity_HC=f"{c}/50 ({c*2}%)",
        difference_pp=round((a-c)*2,1),CI95_pp=f"{lo*100:.1f} to {hi*100:.1f}",
        odds_ratio=round(orr,2) if np.isfinite(orr) else "inf",
        wilcox_FDR=round(r['wilcox_FDR'],5),fisher_FDR=round(r['fisher_FDR'],5)))
out=pd.DataFrame(rows); out.to_csv("out/C2_region_seropositivity.csv",index=False)
print(out[['region','genes','n_peptides','seropositivity_COPD','seropositivity_HC','difference_pp','CI95_pp','odds_ratio','wilcox_FDR','fisher_FDR']].to_string(index=False))

print("\n=== minimum detectable seropositivity difference, 50 vs 50, two-sided alpha=0.05, power 80% ===")
from math import sqrt
za,zb=norm.ppf(0.975),norm.ppf(0.80)
for p0 in [0.05,0.10,0.20,0.30,0.50]:
    lo_,hi_=p0,1.0
    for _ in range(200):
        p1=(lo_+hi_)/2; pb=(p0+p1)/2
        need=(za*sqrt(2*pb*(1-pb))+zb*sqrt(p0*(1-p0)+p1*(1-p1)))**2/ (p1-p0)**2 if p1>p0 else 1e9
        if need<=50: hi_=p1
        else: lo_=p1
    print(f"  baseline seropositivity in HC {p0:.0%}: detectable if COPD >= {hi_:.0%} (difference {100*(hi_-p0):.0f} percentage points)")
