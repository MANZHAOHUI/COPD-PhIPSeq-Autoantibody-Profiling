import pandas as pd, numpy as np
from scipy.stats import mannwhitneyu, spearmanr, norm
import statsmodels.api as sm

ef=pd.read_pickle("out/ef.pkl"); meta=pd.read_pickle("out/meta.pkl"); keep=np.load("out/keep.npy")
samples=[str(i) for i in range(1,101)]
E=ef[samples].to_numpy(float); L=np.log2(E); P=E>1
age=meta.set_index('ID').loc[[int(s) for s in samples],'Age'].to_numpy(float)
dis=(meta.set_index('ID').loc[[int(s) for s in samples],'Disease']=='COPD').to_numpy()
sub=np.where(keep)[0]
print("analysis set:",len(sub))

def bh(p):
    p=np.asarray(p,float); n=len(p); o=np.argsort(p); r=np.empty(n); r[o]=np.arange(1,n+1)
    q=p*n/r; q=np.minimum.accumulate(q[o][::-1])[::-1]; out=np.empty(n); out[o]=np.minimum(q,1); return out

# ---------- A1: scans ----------
rows=[]
for name,mask in [("HC",~dis),("COPD",dis)]:
    a=age[mask]
    pv=[];idx=[]
    for i in sub:
        pp=P[i,mask]; k=pp.sum()
        if k<5 or k>mask.sum()-5: continue
        pv.append(mannwhitneyu(a[pp],a[~pp],alternative='two-sided').pvalue); idx.append(i)
    pv=np.array(pv); q=bh(pv)
    rows.append((name,len(idx),int((pv<0.05).sum()),int((q<0.05).sum()),float(pv.min()),float(q.min())))
    # spearman on log2EF
    sp=[];spi=[]
    for i in sub:
        r_,p_=spearmanr(L[i,mask],a)
        if np.isfinite(p_): sp.append(p_); spi.append(i)
    sp=np.array(sp); qs=bh(sp)
    print(f"[{name}] positivity~age tested {len(idx)}: nominal p<0.05 = {(pv<0.05).sum()}, FDR<0.05 = {(q<0.05).sum()}, min FDR = {q.min():.3f}")
    print(f"[{name}] spearman log2EF~age tested {len(spi)}: nominal p<0.05 = {(sp<0.05).sum()}, FDR<0.05 = {(qs<0.05).sum()}, min FDR = {qs.min():.3f}")
# disease scan for comparison
pv=np.array([mannwhitneyu(L[i,dis],L[i,~dis],alternative='two-sided').pvalue for i in sub]); q=bh(pv)
print(f"[DISEASE] tested {len(sub)}: nominal p<0.05 = {(pv<0.05).sum()}, FDR<0.05 = {(q<0.05).sum()}")
pd.DataFrame(rows,columns=["group","n_tested","n_nominal_p05","n_FDR05","min_p","min_FDR"]).to_csv("out/A1_age_scans.csv",index=False)
