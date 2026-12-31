import pandas as pd, numpy as np
from scipy.stats import mannwhitneyu, fisher_exact, norm
import statsmodels.api as sm
ef=pd.read_pickle("out/ef.pkl"); meta=pd.read_pickle("out/meta.pkl"); keep=np.load("out/keep.npy")
samples=[str(i) for i in range(1,101)]
E=ef[samples].to_numpy(float); L=np.log2(E); P=E>1
age=meta.set_index('ID').loc[[int(s) for s in samples],'Age'].to_numpy(float)
dis=(meta.set_index('ID').loc[[int(s) for s in samples],'Disease']=='COPD').to_numpy()
sub=np.where(keep)[0]
def bh(p):
    p=np.asarray(p,float); n=len(p); o=np.argsort(p); r=np.empty(n); r[o]=np.arange(1,n+1)
    q=p*n/r; q=np.minimum.accumulate(q[o][::-1])[::-1]; out=np.empty(n); out[o]=np.minimum(q,1); return out

pdis=np.array([mannwhitneyu(L[i,dis],L[i,~dis],alternative='two-sided').pvalue for i in sub])
page=np.full(len(sub),np.nan)
a_hc=age[~dis]
for j,i in enumerate(sub):
    pp=P[i,~dis]; k=pp.sum()
    if 5<=k<=45: page[j]=mannwhitneyu(a_hc[pp],a_hc[~pp],alternative='two-sided').pvalue
ok=~np.isnan(page)
qage=np.full(len(sub),np.nan); qage[ok]=bh(page[ok])

print("=== Do age-associated peptides (within HC) show disease differences? ===")
base=(pdis[ok]<0.05).mean()
print(f"Baseline: {(pdis[ok]<0.05).sum()}/{ok.sum()} ({base:.1%}) of testable peptides have disease nominal p<0.05")
for thr,lab in [(0.05,"age nominal p<0.05"),(0.01,"age nominal p<0.01")]:
    m=ok&(np.nan_to_num(page,nan=1)<thr)
    f=(pdis[m]<0.05).mean()
    tab=[[int((pdis[m]<0.05).sum()),int(m.sum()-(pdis[m]<0.05).sum())],
         [int((pdis[ok&~m]<0.05).sum()),int((ok&~m).sum()-(pdis[ok&~m]<0.05).sum())]]
    orr,pp=fisher_exact(tab)
    print(f"{lab}: n={m.sum()}, with disease p<0.05 = {(pdis[m]<0.05).sum()} ({f:.1%}); OR vs rest = {orr:.2f}, Fisher p = {pp:.3g}")
for k in [50,100,300]:
    top=np.argsort(np.where(ok,page,np.inf))[:k]
    print(f"top {k} age-associated: disease p<0.05 in {(pdis[top]<0.05).sum()} ({(pdis[top]<0.05).mean():.1%})")

print("\n=== Disease difference for the 6 age-FDR peptides ===")
ah=np.where(np.nan_to_num(qage,nan=1)<0.05)[0]
rows=[]
for j in ah:
    i=sub[j]
    a=int(P[i,dis].sum()); c=int(P[i,~dis].sum())
    orr,pf=fisher_exact([[a,50-a],[c,50-c]])
    rows.append(dict(Peptide_ID=ef['Peptide_ID'].iloc[i],Gene=ef['GeneName'].iloc[i],
        COPD_pos=a,HC_pos=c,disease_wilcox_p=round(pdis[j],3),disease_fisher_p=round(pf,3),
        age_FDR_HC=round(qage[j],4),
        mean_log2EF_COPD=round(L[i,dis].mean(),3),mean_log2EF_HC=round(L[i,~dis].mean(),3)))
df=pd.DataFrame(rows); df.to_csv("out/A2_age_marker_peptides.csv",index=False)
print(df.to_string(index=False))
np.save("out/pdis.npy",pdis); np.save("out/page.npy",page); np.save("out/qage.npy",qage); np.save("out/sub.npy",sub)
