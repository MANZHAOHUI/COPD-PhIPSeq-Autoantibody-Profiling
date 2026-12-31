import pandas as pd, numpy as np, os
OUT=os.path.expanduser("~/work/analysis/out/")
dst=os.path.expanduser("~/mnt/PhIP-seq数据-26.3.17/paper/revision_20261221/Supplementary Table 13.xlsx")

contents=pd.DataFrame([
 ("13a","Reconstruction of the selection rule of the primary screen (Supplementary Table 3), with the number of peptides retained at each step"),
 ("13b","Epitope-region-level differential analysis: regions significant at FDR < 0.05, with seropositivity and 95% confidence intervals"),
 ("13c","Peptides associated with age within healthy controls, and their reactivity in COPD"),
 ("13d","Age association of the ten FDR-significant peptides within each group, and the age slope that would be required to explain the group difference"),
 ("13e","Independent-batch (cross-plate) validation of the classifiers"),
 ("13f","Smallest difference in seropositivity detectable with 50 participants per group"),
],columns=["Sheet","Content"])

a=pd.read_csv(OUT+"D1_screen_steps.csv")
a_note=pd.DataFrame([
 ("Reconstructed Grade I",87),("Delivered Grade I",87),
 ("Reconstructed Grade II",751),("Delivered Grade II",756),
 ("Reconstructed Grade III",3621),("Delivered Grade III",3609),
 ("Delivered entries recovered by the reconstruction",4452),
 ("Delivered entries not recovered",0),
 ("Additional entries in the reconstruction (p at the 0.01/0.05 boundary)",7),
 ("Peptides positive in at least 3 more patients than controls but excluded because the fold change was below 1.5 with p <= 0.05",57),
],columns=["Item","Peptides"])

b=pd.read_csv(OUT+"C2_region_seropositivity.csv")
reg=pd.read_csv(OUT+"C1_epitope_regions.csv")
b_note=pd.DataFrame([
 ("Peptides in the analysis set",5592),
 ("Epitope regions after collapsing peptides that share a contiguous stretch of at least 20 amino acids",int(len(reg))),
 ("Regions containing a single peptide",int((reg['n_peptides']==1).sum())),
 ("Largest region (peptides)",int(reg['n_peptides'].max())),
 ("Regions significant at FDR < 0.05 in at least one of the two tests",int(reg['sig'].sum())),
],columns=["Item","Value"])

c=pd.read_csv(OUT+"A2_age_marker_peptides.csv")
d=pd.read_csv(OUT+"A3_age_bound.csv")
dd=pd.read_csv(OUT+"A1b_disease_hits_age.csv")
d=d.merge(dd[['Peptide_ID','age_FDR_within_HC','age_FDR_within_COPD']],on='Peptide_ID',how='left')
e=pd.read_csv(OUT+"B1_crossplate.csv")
f=pd.DataFrame([("5%","25%","20"),("10%","33%","23"),("20%","46%","26"),("30%","57%","27"),("50%","77%","27")],
  columns=["Seropositivity in controls","Seropositivity in COPD needed for 80% power","Difference (percentage points)"])

with pd.ExcelWriter(dst,engine="openpyxl") as w:
    contents.to_excel(w,sheet_name="Contents",index=False)
    a.to_excel(w,sheet_name="13a",index=False,startrow=0)
    a_note.to_excel(w,sheet_name="13a",index=False,startrow=len(a)+3)
    b.to_excel(w,sheet_name="13b",index=False)
    b_note.to_excel(w,sheet_name="13b",index=False,startrow=len(b)+3)
    c.to_excel(w,sheet_name="13c",index=False)
    d.to_excel(w,sheet_name="13d",index=False)
    e.to_excel(w,sheet_name="13e",index=False)
    f.to_excel(w,sheet_name="13f",index=False)
print("written:",dst, os.path.getsize(dst),"bytes")
