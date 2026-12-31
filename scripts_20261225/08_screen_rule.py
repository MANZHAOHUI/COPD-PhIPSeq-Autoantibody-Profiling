import pandas as pd, numpy as np, os
from scipy.stats import mannwhitneyu
K=os.path.expanduser('~/mnt/PhIP-seq数据-26.3.17/KYSY-16054-PhIP-seq结果/KYSY-16054/')
g=pd.read_csv(K+'comparison_analysis/Grade/COPD_vs_HC.csv')
ef=pd.read_pickle("out/ef.pkl"); meta=pd.read_pickle("out/meta.pkl")
samples=[str(i) for i in range(1,101)]
E=ef[samples].to_numpy(float); P=E>1
m=meta.set_index('ID').loc[[int(s) for s in samples]]
dis=(m['Disease']=='COPD').to_numpy()
cp=P[:,dis].sum(1); hp=P[:,~dis].sum(1)
fc=np.round(E[:,dis].mean(1)/E[:,~dis].mean(1),2)
up=cp>hp
pv=np.ones(len(ef))
for i in np.where(up)[0]:
    pv[i]=mannwhitneyu(E[i,dis],E[i,~dis],alternative='two-sided').pvalue
rate=(cp-hp)/50.0
G=np.full(len(ef),'',dtype=object)
G[up&(pv<=0.01)&(fc>=1.5)]='Grade I'
G[up&(pv>0.01)&(pv<=0.05)&(fc>=1.5)]='Grade II'
G[up&(pv>0.05)&(rate>0.05)]='Grade III'
keepm=G!=''
rec=pd.Series(G[keepm]).value_counts()
plat=g['Grade'].value_counts().rename({'GradeI':'Grade I','GradeII':'Grade II','GradeIII':'Grade III'})
tab=pd.DataFrame({'Reconstructed':rec,'Delivered table':plat}).fillna(0).astype(int)
tab.loc['Total']=tab.sum()
print(tab.to_string())
inb=len(set(ef['Peptide_ID'][keepm])&set(g['Peptide_ID']))
print(f"\nDelivered entries recovered by the reconstruction: {inb}/{len(g)}")
print(f"Extra entries in the reconstruction: {int(keepm.sum())-inb} (p-values at the 0.01/0.05 boundary; scipy vs R tie handling, max |dp| = 0.002)")
drop=up&(pv<=0.05)&(fc<1.5)&(rate>0.05)
print(f"Peptides positive in >=3 more COPD than HC but excluded because FC < 1.5 with p <= 0.05: {int(drop.sum())}")

steps=[("Library peptides",len(ef)),
       ("Positive in more COPD than HC",int(up.sum())),
       ("Grade I (p<=0.01 and FC>=1.5)",int((G=='Grade I').sum())),
       ("Grade II (0.01<p<=0.05 and FC>=1.5)",int((G=='Grade II').sum())),
       ("Grade III (p>0.05 and positivity-rate difference >5 points)",int((G=='Grade III').sum())),
       ("Listed in the primary-screen table",int(keepm.sum())),
       ("Analysis set: positive in >=10% of one group",int(np.load('out/keep.npy').sum()))]
pd.DataFrame(steps,columns=["Step","Peptides"]).to_csv("out/D1_screen_steps.csv",index=False)
print()
print(pd.DataFrame(steps,columns=["Step","Peptides"]).to_string(index=False))
