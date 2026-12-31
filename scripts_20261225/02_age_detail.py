import pandas as pd, numpy as np
from scipy.stats import mannwhitneyu, spearmanr, fisher_exact
ef=pd.read_pickle("out/ef.pkl"); meta=pd.read_pickle("out/meta.pkl"); keep=np.load("out/keep.npy")
samples=[str(i) for i in range(1,101)]
E=ef[samples].to_numpy(float); L=np.log2(E); P=E>1
age=meta.set_index('ID').loc[[int(s) for s in samples],'Age'].to_numpy(float)
dis=(meta.set_index('ID').loc[[int(s) for s in samples],'Disease']=='COPD').to_numpy()
sub=np.where(keep)[0]
def bh(p):
    p=np.asarray(p,float); n=len(p); o=np.argsort(p); r=np.empty(n); r[o]=np.arange(1,n+1)
    q=p*n/r; q=np.minimum.accumulate(q[o][::-1])[::-1]; out=np.empty(n); out[o]=np.minimum(q,1); return out

# disease scan (Wilcoxon + Fisher), FDR across 5592, as in the manuscript
pw=np.array([mannwhitneyu(L[i,dis],L[i,~dis],alternative='two-sided').pvalue for i in sub])
pf=[]
for i in sub:
    a=int(P[i,dis].sum()); b=50-a; c=int(P[i,~dis].sum()); d=50-c
    pf.append(fisher_exact([[a,b],[c,d]])[1])
pf=np.array(pf); qw=bh(pw); qf=bh(pf)
sig=(qw<0.05)|(qf<0.05)
print("FDR-significant in at least one test:",int(sig.sum()))
hit=sub[sig]
# within-HC age association for every analysis-set peptide
res={}
for name,mask in [("HC",~dis),("COPD",dis)]:
    a=age[mask]; pv=np.full(len(sub),np.nan)
    for j,i in enumerate(sub):
        pp=P[i,mask]; k=pp.sum()
        if k<5 or k>mask.sum()-5: continue
        pv[j]=mannwhitneyu(a[pp],a[~pp],alternative='two-sided').pvalue
    ok=~np.isnan(pv); q=np.full(len(sub),np.nan); q[ok]=bh(pv[ok]); res[name]=(pv,q)
agehits=sub[(~np.isnan(res['HC'][1]))&(np.nan_to_num(res['HC'][1],nan=1)<0.05)]
print("\nPeptides FDR-significant for AGE within HC:",len(agehits))
print(ef.loc[agehits,['Peptide_ID','GeneName']].assign(
    HC_pos=[int(P[i,~dis].sum()) for i in agehits],
    COPD_pos=[int(P[i,dis].sum()) for i in agehits],
    age_FDR_HC=[res['HC'][1][list(sub).index(i)] for i in agehits]).round(4).to_string(index=False))
print("\nOverlap with the disease FDR set:", sorted(set(agehits)&set(hit)))
idx={v:k for k,v in enumerate(sub)}
out=ef.loc[hit,['Peptide_ID','GeneName']].copy()
out['dir']=['higher in COPD' if L[i,dis].mean()>L[i,~dis].mean() else 'lower in COPD' for i in hit]
out['wilcox_FDR']=[qw[idx[i]] for i in hit]
out['fisher_FDR']=[qf[idx[i]] for i in hit]
out['age_FDR_within_HC']=[res['HC'][1][idx[i]] for i in hit]
out['age_FDR_within_COPD']=[res['COPD'][1][idx[i]] for i in hit]
out.to_csv("out/A1b_disease_hits_age.csv",index=False)
print("\nDisease hits and their within-group age FDRs:")
print(out.round(4).to_string(index=False))
