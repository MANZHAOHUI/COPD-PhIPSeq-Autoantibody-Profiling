import pandas as pd, numpy as np
from collections import defaultdict
from scipy.stats import mannwhitneyu, fisher_exact
ef=pd.read_pickle("out/ef.pkl"); meta=pd.read_pickle("out/meta.pkl"); keep=np.load("out/keep.npy")
samples=[str(i) for i in range(1,101)]
E=ef[samples].to_numpy(float); L=np.log2(E); P=E>1
m=meta.set_index('ID').loc[[int(s) for s in samples]]
dis=(m['Disease']=='COPD').to_numpy()
sub=np.where(keep)[0]
seqs=ef['Peptide'].to_numpy()
K=20
parent=list(range(len(sub)))
def find(x):
    while parent[x]!=x: parent[x]=parent[parent[x]]; x=parent[x]
    return x
def union(a,b):
    ra,rb=find(a),find(b)
    if ra!=rb: parent[rb]=ra
kmap=defaultdict(list)
for j,i in enumerate(sub):
    s=seqs[i]
    for t in range(len(s)-K+1): kmap[s[t:t+K]].append(j)
for k,v in kmap.items():
    for x in v[1:]: union(v[0],x)
groups=defaultdict(list)
for j in range(len(sub)): groups[find(j)].append(j)
print(f"{len(sub)} analysis-set peptides collapse into {len(groups)} epitope regions "
      f"(shared contiguous stretch of >= {K} aa)")
sizes=pd.Series([len(v) for v in groups.values()]).value_counts().sort_index()
print("region sizes:", sizes.head(8).to_dict(), "max", max(len(v) for v in groups.values()))

def bh(p):
    p=np.asarray(p,float); n=len(p); o=np.argsort(p); r=np.empty(n); r[o]=np.arange(1,n+1)
    q=p*n/r; q=np.minimum.accumulate(q[o][::-1])[::-1]; out=np.empty(n); out[o]=np.minimum(q,1); return out

rows=[]
for root,members in groups.items():
    idx=[sub[j] for j in members]
    reg_pos=P[idx].any(axis=0)
    reg_val=L[idx].max(axis=0)
    a=int(reg_pos[dis].sum()); c=int(reg_pos[~dis].sum())
    pf=fisher_exact([[a,50-a],[c,50-c]])[1]
    pw=mannwhitneyu(reg_val[dis],reg_val[~dis],alternative='two-sided').pvalue
    genes=sorted(set(ef['GeneName'].to_numpy()[idx]))
    rows.append(dict(region_id=f"R{root}",n_peptides=len(idx),genes="/".join(genes[:4]),
        COPD_pos=a,HC_pos=c,wilcox_p=pw,fisher_p=pf,
        mean_log2EF_COPD=reg_val[dis].mean(),mean_log2EF_HC=reg_val[~dis].mean()))
df=pd.DataFrame(rows)
df['wilcox_FDR']=bh(df['wilcox_p']); df['fisher_FDR']=bh(df['fisher_p'])
df['sig']=(df['wilcox_FDR']<0.05)|(df['fisher_FDR']<0.05)
df=df.sort_values('wilcox_p')
df.to_csv("out/C1_epitope_regions.csv",index=False)
print(f"\nRegions significant at FDR<0.05 in at least one test: {int(df['sig'].sum())}")
print(df[df['sig']][['region_id','n_peptides','genes','COPD_pos','HC_pos','wilcox_FDR','fisher_FDR']].round(5).to_string(index=False))
