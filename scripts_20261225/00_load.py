import pandas as pd, numpy as np, os, json
BASE=os.path.expanduser("~/mnt/PhIP-seq数据-26.3.17/")
K=BASE+"KYSY-16054-PhIP-seq结果/KYSY-16054/"
REV=BASE+"paper/revision_20261221/"

meta=pd.read_excel(REV+"Supplementary Table 1 (revised).xlsx")
meta.columns=[str(c).strip() for c in meta.columns]
ren={}
for c in meta.columns:
    base=c.split('(')[0].strip()
    ren[c]=base
meta=meta.rename(columns=ren)
meta=meta[pd.to_numeric(meta['ID'],errors='coerce').notna()].copy()
meta['ID']=meta['ID'].astype(float).astype(int)
meta=meta[meta['ID'].between(1,100)]
meta['Age']=pd.to_numeric(meta['Age'],errors='coerce')
meta=meta.sort_values('ID').reset_index(drop=True)
print(meta[['ID','Sex','Age','Disease','GOLD Grade','Smoking status','PhIP-Seq plate']].head(3).to_string())
print("n =",len(meta))
print(meta.groupby('Disease')['Age'].describe()[['count','mean','std','min','max']].round(2).to_string())
print("plate x disease:\n", pd.crosstab(meta['PhIP-Seq plate'],meta['Disease']))
print("smoking:\n", pd.crosstab(meta['Smoking status'],meta['Disease']))

ef=pd.read_csv(K+"EF_positive/P20250219001_1_positive.csv")
samples=[str(i) for i in range(1,101)]
ef=ef[['Peptide','Peptide_ID','GeneName']+samples]
E=ef[samples].to_numpy(float)
# analysis set: positive in >=10% of samples of at least one group
grp=meta.set_index('ID')['Disease'].to_dict()
is_copd=np.array([1 if grp[int(s)]=='COPD' else 0 for s in samples],bool)
pos=E>1
keep=(pos[:,is_copd].mean(1)>=0.10)|(pos[:,~is_copd].mean(1)>=0.10)
print("analysis set (>=10% in at least one group):",int(keep.sum()))
np.save("out/keep.npy",keep)
ef.to_pickle("out/ef.pkl"); meta.to_pickle("out/meta.pkl")
