import pandas as pd, numpy as np, statsmodels.api as sm
from scipy.stats import fisher_exact
ef=pd.read_pickle("out/ef.pkl"); meta=pd.read_pickle("out/meta.pkl")
samples=[str(i) for i in range(1,101)]
E=ef[samples].to_numpy(float); L=np.log2(E); P=E>1
age=meta.set_index('ID').loc[[int(s) for s in samples],'Age'].to_numpy(float)
dis=(meta.set_index('ID').loc[[int(s) for s in samples],'Disease']=='COPD').to_numpy()
hits=pd.read_csv("out/A1b_disease_hits_age.csv")
ids=dict(zip(ef['Peptide_ID'],ef.index))
gap=age[dis].mean()-age[~dis].mean()
print(f"mean age gap = {gap:.2f} years\n")
rows=[]
for _,r in hits.iterrows():
    i=ids[r['Peptide_ID']]; y=L[i]
    d=y[dis].mean()-y[~dis].mean()
    b_req=d/gap
    out=dict(Peptide_ID=r['Peptide_ID'],Gene=r['GeneName'],direction=r['dir'],
             delta_log2EF=round(d,3), slope_required=round(b_req,4))
    for nm,m in [("HC",~dis),("COPD",dis)]:
        X=sm.add_constant(age[m]); fit=sm.OLS(y[m],X).fit()
        b=fit.params[1]; lo,hi=fit.conf_int()[1]
        out[f"slope_{nm}"]=round(b,4); out[f"slope_{nm}_lo"]=round(lo,4); out[f"slope_{nm}_hi"]=round(hi,4)
    # most favourable observed within-group slope in the direction needed
    cands=[out['slope_HC_hi'],out['slope_COPD_hi']] if b_req>0 else [out['slope_HC_lo'],out['slope_COPD_lo']]
    best=max(cands) if b_req>0 else min(cands)
    out['best_observed_bound']=round(best,4)
    out['fold_beyond_observed']=round(abs(b_req/best),1) if best!=0 and np.sign(best)==np.sign(b_req) else np.inf
    # pooled within-group (ANCOVA, common slope)
    X=sm.add_constant(np.column_stack([age,dis.astype(float)])); fit=sm.OLS(y,X).fit()
    out['slope_pooled_ancova']=round(fit.params[1],4); out['ancova_disease_p']=float(f"{fit.pvalues[2]:.3g}")
    rows.append(out)
df=pd.DataFrame(rows); df.to_csv("out/A3_age_bound.csv",index=False)
cols=['Gene','Peptide_ID','direction','delta_log2EF','slope_required','slope_HC','slope_HC_lo','slope_HC_hi','slope_COPD','best_observed_bound','fold_beyond_observed','ancova_disease_p']
print(df[cols].to_string(index=False))
print("\nmedian fold beyond the most favourable observed within-group slope bound:",round(float(np.median(df['fold_beyond_observed'].replace(np.inf,np.nan).dropna())),1))
print("peptides where the required slope exceeds BOTH within-group 95% CIs:",int((df['fold_beyond_observed']>1).sum()),"of",len(df))

print("\n=== oldest HC vs youngest COPD (adjacent age strata) ===")
hc_old=(~dis)&(age>=40); copd_young=dis&(age<=62)
print(f"HC >=40: n={hc_old.sum()} (age {age[hc_old].min():.0f}-{age[hc_old].max():.0f}); COPD <=62: n={copd_young.sum()} (age {age[copd_young].min():.0f}-{age[copd_young].max():.0f})")
rows=[]
for _,r in hits.iterrows():
    i=ids[r['Peptide_ID']]
    a=int(P[i,copd_young].sum()); na=int(copd_young.sum())
    c=int(P[i,hc_old].sum()); nc=int(hc_old.sum())
    orr,pf=fisher_exact([[a,na-a],[c,nc-c]])
    rows.append(dict(Gene=r['GeneName'],Peptide_ID=r['Peptide_ID'],
        COPD_le62=f"{a}/{na}",HC_ge40=f"{c}/{nc}",fisher_p=round(pf,3),
        same_direction_as_whole_cohort=(a/na>c/nc)==(r['dir']=='higher in COPD')))
d2=pd.DataFrame(rows); d2.to_csv("out/A4_adjacent_strata.csv",index=False)
print(d2.to_string(index=False))
print("same direction:",int(d2['same_direction_as_whole_cohort'].sum()),"of",len(d2))
