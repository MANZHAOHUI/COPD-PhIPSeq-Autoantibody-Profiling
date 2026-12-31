import pandas as pd, numpy as np
from scipy.stats import mannwhitneyu, fisher_exact
from sklearn.linear_model import LogisticRegressionCV
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler
rng=np.random.default_rng(42)

ef=pd.read_pickle("out/ef.pkl"); meta=pd.read_pickle("out/meta.pkl")
samples=[str(i) for i in range(1,101)]
E=ef[samples].to_numpy(float); L=np.log2(E); P=E>1
m=meta.set_index('ID').loc[[int(s) for s in samples]]
y=(m['Disease']=='COPD').to_numpy().astype(int)
plate=m['PhIP-Seq plate'].to_numpy().astype(int)
CLIN=['TBil','Urea','TG','ALT','Glu','Cr','AST','TC','WBC','RBC','MCV','MCH','MCHC','HCT','Hb','PLT',
      'Mon%','Mon#','RDW','RDW-CV','Lym%','Lym#','MPV','BASO%','BASO#','EOS%','EOS#','PDW','PCT','Neu%','Neu#','P-LCR']
CLIN=[c for c in CLIN if c in m.columns]
print("clinical indices used:",len(CLIN))
C=m[CLIN].apply(pd.to_numeric,errors='coerce').to_numpy(float)
print("missing clinical values:",int(np.isnan(C).sum()))

def bh(p):
    p=np.asarray(p,float); n=len(p); o=np.argsort(p); r=np.empty(n); r[o]=np.arange(1,n+1)
    q=p*n/r; q=np.minimum.accumulate(q[o][::-1])[::-1]; out=np.empty(n); out[o]=np.minimum(q,1); return out

def boot_ci(yt,sc,B=2000):
    a=[]
    for _ in range(B):
        idx=rng.choice(len(yt),len(yt),replace=True)
        if len(np.unique(yt[idx]))<2: continue
        a.append(roc_auc_score(yt[idx],sc[idx]))
    return np.percentile(a,[2.5,97.5])

def fit_eval(Xtr,ytr,Xte,yte):
    sc=StandardScaler().fit(Xtr); Xtr=sc.transform(Xtr); Xte=sc.transform(Xte)
    clf=LogisticRegressionCV(Cs=20,cv=5,penalty='l1',solver='liblinear',scoring='roc_auc',
                             max_iter=5000,random_state=42).fit(Xtr,ytr)
    s=clf.predict_proba(Xte)[:,1]
    return roc_auc_score(yte,s), s, clf

def select_peptides(tr,ytr,mode,topk=11):
    pos=P[:,tr]
    keep=(pos[:,ytr==1].mean(1)>=0.10)|(pos[:,ytr==0].mean(1)>=0.10)
    idx=np.where(keep)[0]
    pw=np.array([mannwhitneyu(L[i,tr][ytr==1],L[i,tr][ytr==0],alternative='two-sided').pvalue for i in idx])
    pf=np.array([fisher_exact([[int(P[i,tr][ytr==1].sum()),int((ytr==1).sum()-P[i,tr][ytr==1].sum())],
                               [int(P[i,tr][ytr==0].sum()),int((ytr==0).sum()-P[i,tr][ytr==0].sum())]])[1] for i in idx])
    if mode=="topk":
        return idx[np.argsort(pw)][:topk], len(idx)
    q=np.minimum(bh(pw),bh(pf))
    sel=idx[q<0.05]
    if len(sel)<2: sel=idx[np.argsort(pw)][:2]
    return sel, len(idx)

res=[]
for a,b in [(1,2),(2,1)]:
    tr=np.where(plate==a)[0]; te=np.where(plate==b)[0]
    ytr,yte=y[tr],y[te]
    med=np.nanmedian(C[tr],axis=0)
    Ctr=np.where(np.isnan(C[tr]),med,C[tr]); Cte=np.where(np.isnan(C[te]),med,C[te])
    for mode,lab in [("topk","11 peptides, smallest Wilcoxon p in training plate"),
                     ("fdr","peptides with FDR<0.05 in training plate")]:
        sel,npep=select_peptides(tr,ytr,mode)
        Ptr=L[np.ix_(sel,tr)].T; Pte=L[np.ix_(sel,te)].T
        auc_p,s_p,_=fit_eval(Ptr,ytr,Pte,yte); lo,hi=boot_ci(yte,s_p)
        res.append(dict(train=f"plate {a}",test=f"plate {b}",model=f"peptides ({lab})",n_feat=len(sel),
                        AUC=round(auc_p,3),CI=f"{lo:.3f}-{hi:.3f}",
                        genes="; ".join(sorted(set(ef['GeneName'].to_numpy()[sel]))[:12]) if mode=="topk" else ""))
        if mode=="topk":
            Xtr=np.hstack([Ctr,Ptr]); Xte=np.hstack([Cte,Pte])
            auc_c,s_c,_=fit_eval(Ctr,ytr,Cte,yte); lo2,hi2=boot_ci(yte,s_c)
            auc_m,s_m,_=fit_eval(Xtr,ytr,Xte,yte); lo3,hi3=boot_ci(yte,s_m)
            res.append(dict(train=f"plate {a}",test=f"plate {b}",model="32 clinical indices",n_feat=Ctr.shape[1],
                            AUC=round(auc_c,3),CI=f"{lo2:.3f}-{hi2:.3f}",genes=""))
            res.append(dict(train=f"plate {a}",test=f"plate {b}",model="clinical + 11 peptides",n_feat=Xtr.shape[1],
                            AUC=round(auc_m,3),CI=f"{lo3:.3f}-{hi3:.3f}",genes=""))
            # covariates-only reference
            Z=np.column_stack([m['Age'].to_numpy(float),(m['Sex']=='Male').to_numpy(float),
                               (m['Smoking status']=='Ever-smoker').to_numpy(float)])
            auc_z,s_z,_=fit_eval(Z[tr],ytr,Z[te],yte); lo4,hi4=boot_ci(yte,s_z)
            res.append(dict(train=f"plate {a}",test=f"plate {b}",model="age, sex, smoking only",n_feat=3,
                            AUC=round(auc_z,3),CI=f"{lo4:.3f}-{hi4:.3f}",genes=""))
df=pd.DataFrame(res); df.to_csv("out/B1_crossplate.csv",index=False)
print(df.to_string(index=False))
