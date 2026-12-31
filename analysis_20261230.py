#!/usr/bin/env python3
# Claude Science — the python cells of one conversation, exported 2026-12-30 09:10 UTC
# assembled by Claude Science from its record of each cell (the cell's code as read back after it ran) — the code that RAN, nothing re-derived but for ACCOUNT-ID-REMOVED, which stands for an account's folder in a path, and for a cell marked kept, which stands indented inside try/except and ends with the statement that failed; run it top to bottom in one interpreter

# ── cell 1 · run_z1v9qa8ncsba5hpj9rag6666k8 · succeeded ─────────────────────────────────────────────
import pandas as pd, numpy as np, openpyxl, os
U="/mnt/user-data/uploads/PhIP-seq数据-26.3.17/"
files={
 "lab":U+"COPD组及健康对照组生化血常规结果20250818.xlsx",
 "sub_root":U+"抗体谱送样单.xlsx",
 "case_root":U+"科研病例信息表.xlsx",
 "map_root":U+"送样单和病例表序号对照.xlsx",
 "st1":U+"paper/revision_20261221/Supplementary Table 1 (revised).xlsx",
 "case_new":U+"paper/revision_20261221/科研病例信息表-2024.9.30(1).xlsx",
 "map_new":U+"paper/revision_20261221/送样单和COPD组病例表序号对照.xlsx",
 "sub_new":U+"paper/revision_20261221/抗体谱送样单.xlsx",
}
for k,p in files.items():
    print("="*80); print(k, os.path.basename(p), os.path.getsize(p))
    wb=openpyxl.load_workbook(p, data_only=True, read_only=True)
    for ws in wb.worksheets:
        print(f"  sheet '{ws.title}'  rows={ws.max_row} cols={ws.max_column}")
    wb.close()

# ── cell 2 · run_gr3w4t6a586fabvs8ce3w16jdg · succeeded ─────────────────────────────────────────────
import pandas as pd, numpy as np
pd.set_option("display.width",200); pd.set_option("display.max_columns",50)
U="/mnt/user-data/uploads/PhIP-seq数据-26.3.17/"

for sheet in ["第一板","第二板"]:
    d=pd.read_excel(U+"抗体谱送样单.xlsx", sheet_name=sheet, header=None)
    print("="*90); print("ROOT 抗体谱送样单 /", sheet, d.shape)
    print(d.head(8).to_string())
    print("  tail:"); print(d.tail(3).to_string())

# ── cell 3 · run_9z2nat77wv080fc5akae77wee9 · succeeded ─────────────────────────────────────────────
import pandas as pd, numpy as np
U="/mnt/user-data/uploads/PhIP-seq数据-26.3.17/"
rows=[]
for plate,sheet in [(1,"第一板"),(2,"第二板")]:
    d=pd.read_excel(U+"抗体谱送样单.xlsx", sheet_name=sheet, header=0)
    d.columns=["grp","no","barcode","pos","name","intake","hosp"]
    d=d.iloc[0:].copy()
    d["grp"]=d["grp"].ffill()
    for _,r in d.iterrows():
        if pd.isna(r["no"]): continue
        rows.append(dict(plate=plate, no=int(r["no"]), grp=str(r["grp"]).strip(),
                         barcode=r["barcode"], intake=r["intake"]))
sub=pd.DataFrame(rows).sort_values("no").reset_index(drop=True)
print("n rows:", len(sub), " unique no:", sub["no"].nunique())
print(sub.groupby(["plate","grp"])["no"].agg(["count","min","max"]).to_string())
print()
# exact blocks
for g,blk in sub.groupby("grp"):
    nums=sorted(blk["no"])
    # compress to ranges
    rng=[];s=p=nums[0]
    for n in nums[1:]:
        if n==p+1: p=n
        else: rng.append((s,p)); s=p=n
    rng.append((s,p))
    print(g, "->", ", ".join(f"{a}-{b}" if a!=b else str(a) for a,b in rng))
print()
print("duplicate barcodes:", int(sub['barcode'].duplicated().sum()))
sub.to_pickle("/root/claude-science-work/sub.pkl") if False else None
globals()['sub']=sub

# ── cell 4 · run_8e3e4bstf1cex6363mg204eyfh · succeeded ─────────────────────────────────────────────
import pandas as pd, numpy as np
U="/mnt/user-data/uploads/PhIP-seq数据-26.3.17/"
lab=pd.read_excel(U+"COPD组及健康对照组生化血常规结果20250818.xlsx", header=0)
print("lab shape:",lab.shape)
print("lab columns:",[str(c) for c in lab.columns])
print(lab.head(3).to_string()[:1500])
print("\n--- first column values (first 8, last 5) ---")
print(lab.iloc[:8,0].tolist(), "...", lab.iloc[-5:,0].tolist())

# ── cell 5 · run_wrtnfa94k7zwcq1dypnm7g4zwp · succeeded ─────────────────────────────────────────────
import pandas as pd, numpy as np
U="/mnt/user-data/uploads/PhIP-seq数据-26.3.17/"

lab=pd.read_excel(U+"COPD组及健康对照组生化血常规结果20250818.xlsx", header=0)
lab.columns=[str(c).strip() for c in lab.columns]
lab["组"]=lab["组"].ffill()
lab["序号"]=lab["序号"].astype(int)

st1=pd.read_excel(U+"paper/revision_20261221/Supplementary Table 1 (revised).xlsx", header=0)
st1.columns=[str(c).strip() for c in st1.columns]
st1=st1[pd.to_numeric(st1["ID"],errors="coerce").notna()].copy()
st1["ID"]=st1["ID"].astype(float).astype(int)
st1=st1[st1["ID"].between(1,100)].sort_values("ID").reset_index(drop=True)
print("lab rows",len(lab)," ST1 rows",len(st1))

CMAP={ # ST1 short name -> hospital column (prefix match)
 "TBil":"总胆红素","Urea":"尿素","TG":"甘油三酯","ALT":"丙氨酸氨基转移酶","Glu":"葡萄糖","Cr":"肌酐",
 "AST":"天门冬氨酸氨基转移酶","TC":"总胆固醇","WBC":"白细胞","RBC":"红细胞（","MCV":"红细胞平均体积",
 "MCH":"红细胞平均血红蛋白量","MCHC":"红细胞平均血红蛋白浓度","HCT":"红细胞压积","Hb":"血红蛋白",
 "PLT":"血小板（","Mon%":"单核细胞比率","Mon#":"单核细胞数","RDW":"红细胞分布宽度（",
 "RDW-CV":"红细胞分布宽度变异系数","Lym%":"淋巴细胞比率","Lym#":"淋巴细胞数","MPV":"平均血小板体积",
 "BASO%":"嗜碱细胞比率","BASO#":"嗜碱性粒细胞数","EOS%":"嗜酸细胞比率","EOS#":"嗜酸性粒细胞数",
 "PDW":"血小板平均宽度","PCT":"血小板压积","Neu%":"中性粒细胞比率","Neu#":"中性粒细胞数","P-LCR":"大血小板比率"}
st1cols={c.split("(")[0].strip():c for c in st1.columns}
def hosp_col(pref):
    hits=[c for c in lab.columns if c.startswith(pref)]
    assert len(hits)==1,(pref,hits); return hits[0]

lab_i=lab.set_index("序号"); st1_i=st1.set_index("ID")
report=[]
for short,pref in CMAP.items():
    assert short in st1cols, short
    a=pd.to_numeric(st1_i[st1cols[short]],errors="coerce")
    b=pd.to_numeric(lab_i[hosp_col(pref)],errors="coerce")
    a,b=a.align(b)
    na_a,na_b=a.isna(),b.isna()
    diff=(~na_a)&(~na_b)&(~np.isclose(a,b,rtol=0,atol=1e-9))
    report.append(dict(field=short, n_compared=int(((~na_a)&(~na_b)).sum()),
                       missing_ST1=int(na_a.sum()), missing_hospital=int(na_b.sum()),
                       mismatches=int(diff.sum()),
                       which=",".join(map(str,a.index[diff][:6]))))
rep=pd.DataFrame(report)
print("\n=== Supplementary Table 1 vs hospital original: 32 analytes x 100 participants ===")
print(rep.to_string(index=False))
print("\nTOTAL value mismatches:", int(rep['mismatches'].sum()),
      "| total missing in ST1:", int(rep['missing_ST1'].sum()),
      "| total missing in hospital file:", int(rep['missing_hospital'].sum()))

# ── cell 6 · run_ngtp3h3z03f8z56z377gtbc3mg · failed — kept as far as the statement that failed in the chat, since later cells may use what it set before that; a re-run prints its error and goes on ──
try:
    import pandas as pd, numpy as np
    U="/mnt/user-data/uploads/PhIP-seq数据-26.3.17/"
    lab_i=lab.set_index("序号"); st1_i=st1.set_index("ID")

    # --- group / sex / age ---
    grp_lab=lab_i["组"].map(lambda s:"COPD" if "COPD" in str(s) else "HC")
    grp_st1=st1_i["Disease"].astype(str).str.strip()
    print("group mismatches vs hospital file:", int((grp_lab!=grp_st1).sum()))
except Exception:
    __import__("builtins").print("cell 6 failed; going on:", __import__("builtins").ascii(__import__("sys").exc_info()[1]))

# ── cell 7 · run_8nd82128371mhy3f3bp90ctwx2 · succeeded ─────────────────────────────────────────────
import pandas as pd, numpy as np
idx=list(range(1,101))
lab_i=lab.set_index("序号").reindex(idx); st1_i=st1.set_index("ID").reindex(idx); sub_i=sub.set_index("no").reindex(idx)

grp_lab=lab_i["组"].map(lambda s:"COPD" if "COPD" in str(s) else "HC")
grp_st1=st1_i["Disease"].astype(str).str.strip()
sex_lab=lab_i["性别"].map({"男":"Male","女":"Female"})
age_lab=pd.to_numeric(lab_i["年龄"],errors="coerce"); age_st1=pd.to_numeric(st1_i["Age"],errors="coerce")
sub_grp=sub_i["grp"].map(lambda s:"COPD" if "COPD" in str(s) else "HC")

print("ST1 group vs hospital lab file :", int((grp_lab.values!=grp_st1.values).sum()), "mismatches")
print("ST1 group vs submission form   :", int((sub_grp.values!=grp_st1.values).sum()), "mismatches")
print("ST1 sex   vs hospital lab file :", int((sex_lab.values!=st1_i['Sex'].astype(str).str.strip().values).sum()), "mismatches")
print("ST1 age   vs hospital lab file :", int((~np.isclose(age_lab.values,age_st1.values)).sum()), "mismatches")
print()
print(pd.DataFrame({"age":age_lab,"g":grp_lab}).groupby("g")["age"].agg(["count","mean","std","min","max"]).round(2).to_string())
print("male proportion:", (sex_lab=="Male").groupby(grp_lab).mean().round(3).to_dict())

CM=[c for c in st1.columns if c.split("(")[0].strip() in CMAP]
miss=st1_i[CM].apply(pd.to_numeric,errors="coerce").isna()
print("\nmissing clinical values by group:", miss.sum(axis=1).groupby(grp_st1.values).sum().to_dict(), "| total", int(miss.values.sum()))

smk=st1_i["Smoking status"].astype(str).str.strip()
hcmask=(grp_st1=="HC").values
print("\nHC: submission-form sub-group x ST1 smoking status")
print(pd.crosstab(sub_i["grp"][hcmask], smk[hcmask]).to_string())
print("\never-smokers  COPD:", int((smk[(grp_st1=='COPD').values]=='Ever-smoker').sum()),
      " HC:", int((smk[hcmask]=='Ever-smoker').sum()))
pl_st1=pd.to_numeric(st1_i['PhIP-Seq plate'],errors='coerce')
print("plate mismatches ST1 vs submission form:", int((pl_st1.values!=sub_i['plate'].values).sum()))

# ── cell 8 · run_jsp95s82084ckcbf5rsf4t421r · succeeded ─────────────────────────────────────────────
import pandas as pd, numpy as np
U="/mnt/user-data/uploads/PhIP-seq数据-26.3.17/"
cr=pd.read_excel(U+"科研病例信息表.xlsx", sheet_name=0, header=0)
cn=pd.read_excel(U+"paper/revision_20261221/科研病例信息表-2024.9.30(1).xlsx", sheet_name=0, header=0)
for nm,d in [("ROOT 科研病例信息表",cr),("REV 科研病例信息表-2024.9.30(1)",cn)]:
    print("="*90); print(nm, d.shape)
    print("columns:", [str(c)[:28] for c in d.columns])
    n=[c for c in d.columns if "序号" in str(c)]
    print("id-like columns:", n)
    if n:
        v=pd.to_numeric(d[n[0]],errors="coerce").dropna().astype(int)
        print("  id range:", v.min(), "-", v.max(), " count:", len(v), " unique:", v.nunique())

# ── cell 9 · run_daec196r1h55g57r4sh3qsz1vq · succeeded ─────────────────────────────────────────────
import pandas as pd, numpy as np
U="/mnt/user-data/uploads/PhIP-seq数据-26.3.17/"
mp=pd.read_excel(U+"paper/revision_20261221/送样单和COPD组病例表序号对照.xlsx")
mp.columns=["send_no","case_no"]
sel=sorted(mp["case_no"].astype(int))
allreg=set(range(1,122))
print("registry patients:",len(cn)," selected for PhIP-Seq:",len(sel))
print("selected case numbers:", sel)
print("not selected within 1-%d:"%max(sel), sorted(set(range(1,max(sel)+1))-set(sel)))
print("selected beyond 53:", [x for x in sel if x>53])

# root case table is indexed by send_no
cr2=cr.copy(); cr2["序号"]=pd.to_numeric(cr2["序号"],errors="coerce").astype("Int64")
print("\nroot case table 序号 == send numbers of COPD?",
      sorted(cr2["序号"].dropna().astype(int))==sorted(mp["send_no"].astype(int)))

# compare ST1 clinical fields against root case table
idx=list(range(1,101)); st1_i=st1.set_index("ID").reindex(idx)
cr_i=cr2.set_index("序号")
g=st1_i["Disease"].astype(str).str.strip()
copd=[i for i in idx if g.loc[i]=="COPD"]
def num(s): return pd.to_numeric(s,errors="coerce")
checks={}
checks["FEV1/FVC"]=(num(st1_i.loc[copd,"Post-bronchodilator FEV1/FVC"]) if "Post-bronchodilator FEV1/FVC" in st1_i.columns else None)
print("\nST1 columns of interest:", [c for c in st1.columns if any(k in c for k in ["FEV","GOLD","Smoking","Acute","plate"])])

# ── cell 10 · run_rrebd22zjkmb4t1yx6cv0pnryk · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np, re
cr_i=cr2.set_index("序号")
col=lambda k:[c for c in cr.columns if k in str(c)][0]
C_FEV=col("吸入支气管舒张剂后FEV1/FVC值"); C_FEV1=col("FEV1值"); C_GOLD=col("COPD严重程度分级")
C_SMK=col("吸烟史"); C_IDX=col("吸烟指数"); C_AE=col("是否为慢阻肺急性加重")
def num(s): return pd.to_numeric(s,errors="coerce")
rows=[]
for i in copd:
    r=cr_i.loc[i]
    rows.append(dict(no=i,
        gold_case=str(r[C_GOLD]).strip(), gold_st1=str(st1_i.loc[i,"GOLD Grade"]).strip(),
        fevfvc_case=num(pd.Series([r[C_FEV]]))[0], fevfvc_st1=num(pd.Series([st1_i.loc[i,"Post-bronchodilator FEV1/FVC"]]))[0],
        fev1_case=str(r[C_FEV1]).strip(), fev1_st1=str(st1_i.loc[i,"FEV1 (% predicted)"]).strip(),
        smk_case=str(r[C_SMK]).strip(), smk_st1=str(st1_i.loc[i,"Smoking status"]).strip(),
        idx_case=str(r[C_IDX]).strip(), idx_st1=str(st1_i.loc[i,"Smoking index (cigarette-years)"]).strip(),
        ae_case=str(r[C_AE]).strip(), ae_st1=str(st1_i.loc[i,"Acute exacerbation at index admission"]).strip()))
d=pd.DataFrame(rows)
print("GOLD grade mismatches:", int((d.gold_case!=d.gold_st1).sum()))
print(d.loc[d.gold_case!=d.gold_st1,["no","gold_case","gold_st1"]].to_string(index=False))
bad=~np.isclose(d.fevfvc_case.astype(float),d.fevfvc_st1.astype(float),equal_nan=True)
print("\nFEV1/FVC mismatches:", int(bad.sum()))
print(d.loc[bad,["no","fevfvc_case","fevfvc_st1"]].to_string(index=False))
print("\nFEV1 %pred: case 'NR'/blank count", int(d.fev1_case.isin(['nan','NR','']).sum()), "| ST1 'NR' count", int((d.fev1_st1=='NR').sum()))
m=(d.fev1_case!=d.fev1_st1)
print("FEV1%pred textual mismatches:", int(m.sum())); print(d.loc[m,["no","fev1_case","fev1_st1"]].head(20).to_string(index=False))
print("\nexacerbation: case values", d.ae_case.value_counts().to_dict(), "| ST1", d.ae_st1.value_counts().to_dict())
print("smoking: case", d.smk_case.value_counts().to_dict(), "| ST1", d.smk_st1.value_counts().to_dict())
globals()['dcmp']=d

# ── cell 11 · run_pk6ngd6jw140zs9eym6eckpgdn · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np, re
# --- map Chinese severity wording to the grade ST1 assigned ---
d=dcmp.copy()
def sev(s):
    s=str(s)
    for k in ["极重度","中重度","重度","中度","轻度"]:
        if k in s: return k
    return "?"
d["sev_word"]=d.gold_case.map(sev)
print("recorded spirometry severity wording  ->  GOLD grade assigned in Supplementary Table 1")
print(pd.crosstab(d.sev_word, d.gold_st1).to_string())

# --- FEV1 %pred: root vs revision case table vs ST1 ---
mp2=mp.set_index("send_no")["case_no"].to_dict()
C_FEV1n=[c for c in cn.columns if str(c).strip()=="FEV1值"][0]
cn_i=cn.set_index(pd.to_numeric(cn["序号"],errors="coerce").astype(int))
rows=[]
for i in copd:
    root=pd.to_numeric(pd.Series([cr_i.loc[i,C_FEV1]]),errors="coerce")[0]
    rev =pd.to_numeric(pd.Series([cn_i.loc[mp2[i],C_FEV1n]]),errors="coerce")[0]
    s=str(st1_i.loc[i,"FEV1 (% predicted)"]).strip()
    st=np.nan if s in("NR","nan","") else float(s)
    rows.append(dict(send=i, case_no=mp2[i], root=root, rev=rev, st1=st))
f=pd.DataFrame(rows)
f["root_pct"]=f.root*100; f["rev_pct"]=f.rev*100
print("\nFEV1 %predicted availability: root case table", int(f.root.notna().sum()),
      "| revision case table", int(f.rev.notna().sum()), "| Supplementary Table 1", int(f.st1.notna().sum()))
only_rev=f[(f.root.isna())&(f.st1.notna())]
print("\nIn ST1 but NOT in the root case table (n=%d):"%len(only_rev))
print(only_rev[["send","case_no","root_pct","rev_pct","st1"]].to_string(index=False))
bad=f[(f.root.notna())&(f.st1.notna())&(~np.isclose(f.root_pct,f.st1,atol=0.6))]
print("\nvalue disagreements root vs ST1:", len(bad)); print(bad[["send","root_pct","st1"]].to_string(index=False))

# --- GOLD from measured FEV1 %pred vs assigned grade ---
def gold(p):
    if np.isnan(p): return np.nan
    return 1 if p>=80 else 2 if p>=50 else 3 if p>=30 else 4
f["gold_meas"]=f.st1.map(gold); f["gold_assigned"]=d.set_index("no").loc[f.send,"gold_st1"].astype(int).values
sub2=f.dropna(subset=["gold_meas"])
agree=(sub2.gold_meas==sub2.gold_assigned)
print("\nwith measured FEV1%%pred (n=%d): agree %d, differ %d"%(len(sub2),agree.sum(),(~agree).sum()))
print(pd.crosstab(sub2.gold_assigned, sub2.gold_meas.astype(int), rownames=["assigned"], colnames=["from FEV1%pred"]).to_string())
print("\ndisagreements:")
print(sub2.loc[~agree,["send","st1","gold_assigned","gold_meas"]].astype({"gold_meas":int}).to_string(index=False))
globals()['fev']=f

# ── cell 12 · run_re09d9gneeaajr9v95nkq4w1b5 · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np
targets=[12,15,25,54,55,64]
C_PFT=[c for c in cr.columns if str(c).strip()=="肺功能检测"][0]
C_ODD=[c for c in cr.columns if str(c).strip()=="‘"]
print("root case table extra column present:", C_ODD)
if C_ODD:
    s=cr2.set_index("序号")[C_ODD[0]]
    print("non-empty values in that column:", s.notna().sum())
    print(s.dropna().to_string())
print("\n--- free-text 肺功能检测 for the six ---")
for i in targets:
    txt=str(cr_i.loc[i,C_PFT])
    fev=cr_i.loc[i,C_FEV1]; fvc=cr_i.loc[i,C_FEV]
    print(f"[send {i}] FEV1值={fev!r} FEV1/FVC={fvc!r}  ST1 %pred={st1_i.loc[i,'FEV1 (% predicted)']}")
    print("    肺功能检测:", txt[:300].replace("\n"," / "))
print("\n--- same patients in the 121-row revision case table ---")
C_PFTn=[c for c in cn.columns if str(c).strip()=="肺功能检测"][0]
for i in targets:
    cno=mp2[i]; r=cn_i.loc[cno]
    print(f"[case {cno} / send {i}] FEV1值={r[C_FEV1n]!r}  肺功能检测: {str(r[C_PFTn])[:220]}".replace("\n"," / "))

# ── cell 13 · run_n9qcf9503by7ej0a5p6yfmje75 · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np, re
rows=[]
for i in copd:
    txt=str(cr_i.loc[i,C_PFT]).replace("\n"," ")
    st1_ratio=pd.to_numeric(pd.Series([st1_i.loc[i,"Post-bronchodilator FEV1/FVC"]]),errors="coerce")[0]
    # find the FEV1/FVC fragment
    m=re.search(r"FEV1\s*/\s*FVC[^，,。;；]*", txt, re.I)
    frag=m.group(0) if m else ""
    nums=[float(x) for x in re.findall(r"\d+\.?\d*", frag)]
    rows.append(dict(send=i, st1=st1_ratio, frag=frag.strip()[:48], nums=nums))
p=pd.DataFrame(rows)
print("patients with a FEV1/FVC fragment in the free text:", int((p.frag!="").sum()), "of", len(p))
def first_ratio(ns):
    for v in ns:
        if 10<=v<=100: return v/100
        if 0.1<=v<=1.0: return v
    return np.nan
p["parsed"]=p.nums.map(first_ratio)
ok=p.dropna(subset=["parsed","st1"])
mismatch=ok[~np.isclose(ok.parsed,ok.st1,atol=0.005)]
print("comparable:", len(ok), "| disagreements with Supplementary Table 1:", len(mismatch))
print()
print(mismatch[["send","st1","parsed","frag"]].to_string(index=False))
print("\n--- full free-text fragment for each disagreement ---")
for i in mismatch.send:
    print(f"[send {i}] ST1 FEV1/FVC = {float(p.set_index('send').loc[i,'st1']):.4f}")
    print("   ", str(cr_i.loc[i,C_PFT]).replace("\n"," ")[:260])

# ── cell 14 · run_bfw3d8gn9mffg2es64h4007td2 · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np, re
print("=== FEV1/FVC: the three records written as '<ratio>L (<%pred>%)' ===")
fix={25:(0.6294,"FEV1/FVC 62.94L (80%)"),54:(0.2832,"FEV1/FVC 28.32L (36.4%)"),55:(0.3400,"FEV1/FVC 34L (42%)")}
for i,(true,frag) in fix.items():
    st=float(pd.to_numeric(pd.Series([st1_i.loc[i,"Post-bronchodilator FEV1/FVC"]]))[0])
    print(f"  send {i}: free text '{frag}'  -> true ratio {true:.4f}; Supplementary Table 1 has {st:.4f}")
print("\n  the two records written as '<%>%（<%pred>%）' were transcribed correctly:")
for i in (12,15):
    print(f"  send {i}: ST1 {float(pd.to_numeric(pd.Series([st1_i.loc[i,'Post-bronchodilator FEV1/FVC']]))[0]):.2f}")
cur=pd.to_numeric(st1_i.loc[copd,"Post-bronchodilator FEV1/FVC"],errors="coerce")
corr=cur.copy()
for i,(t,_) in fix.items(): corr.loc[i]=t
print("\n  patients with FEV1/FVC >= 0.70 -- as recorded:", sorted(cur[cur>=0.70].index.tolist()),
      "| after correction:", sorted(corr[corr>=0.70].index.tolist()))

print("\n=== smoking index: Supplementary Table 1 vs case table ===")
a=pd.to_numeric(st1_i.loc[copd,"Smoking index (cigarette-years)"],errors="coerce")
b=pd.to_numeric(cr_i.loc[copd,C_IDX],errors="coerce")
both=(~a.isna())&(~b.isna())
print("  both present:",int(both.sum()),"| mismatches:",int((~np.isclose(a[both],b[both])).sum()))
print("  ST1 missing:",int(a.isna().sum()),"| case table missing:",int(b.isna().sum()))
print("  ever-smokers with no index:", sorted([i for i in copd
      if str(st1_i.loc[i,'Smoking status']).strip()=='Ever-smoker' and pd.isna(a.loc[i])]))
print("  ever-smokers with index < 400 cigarette-years:", sorted(a[(a>0)&(a<400)].index.tolist()))

print("\n=== comorbidities from the case table free text (past history + admission/discharge diagnosis) ===")
C_PAST=[c for c in cr.columns if str(c).strip()=="既往病史"][0]
C_ADM=[c for c in cr.columns if "入院初步诊断" in str(c)][0]
C_DIS=[c for c in cr.columns if str(c).strip()=="出院诊断"][0]
C_CMP=[c for c in cr.columns if "COPD并发症" in str(c)][0]
terms={"hypertension":["高血压"],"cerebral infarction":["脑梗"],"diabetes":["糖尿病"],
       "coronary heart disease":["冠心病","冠状动脉粥样硬化性心脏病"],"previous tuberculosis":["结核"],
       "cor pulmonale":["肺心病","肺源性心脏病"],"respiratory failure":["呼吸衰竭"]}
out=[]
for nm,ks in terms.items():
    past=[i for i in copd if any(k in str(cr_i.loc[i,C_PAST]) for k in ks)]
    cmp_=[i for i in copd if any(k in str(cr_i.loc[i,C_CMP]) for k in ks)]
    dx  =[i for i in copd if any(k in str(cr_i.loc[i,C_ADM])+str(cr_i.loc[i,C_DIS]) for k in ks)]
    union=sorted(set(past)|set(cmp_)|set(dx))
    out.append(dict(condition=nm, past_history=len(past), copd_complication=len(cmp_),
                    admission_or_discharge=len(dx), union=len(union)))
print(pd.DataFrame(out).to_string(index=False))
print("\nmanuscript states (past history / incl. admission-discharge): hypertension 15/18, cerebral infarction 10/13,")
print("diabetes 7/8, coronary heart disease 5, previous tuberculosis 4/6, cor pulmonale 16/17, respiratory failure 14")

# ── cell 15 · run_9d8ebc4vqcs2cn817kx1fkk05b · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np
smk=st1_i.loc[copd,"Smoking status"].astype(str).str.strip()
idx_st1=pd.to_numeric(st1_i.loc[copd,"Smoking index (cigarette-years)"],errors="coerce")
idx_case=pd.to_numeric(cr_i.loc[copd,C_IDX],errors="coerce")
ever=smk=="Ever-smoker"
print("ever-smoking patients:", int(ever.sum()))
print("  with a smoking index in Supplementary Table 1:", int(idx_st1[ever].notna().sum()))
print("  with a smoking index in the case table      :", int(idx_case[ever].notna().sum()))
print("  ever-smokers lacking it in ST1:", sorted(idx_st1[ever][idx_st1[ever].isna()].index.tolist()))
print("  never-smokers with an index in ST1:", sorted(idx_st1[~ever][idx_st1[~ever].notna()].index.tolist()),
      "values:", idx_st1[~ever].dropna().tolist())
print("  index < 400 among ever-smokers:", int(((idx_st1[ever]>0)&(idx_st1[ever]<400)).sum()),
      "->", sorted(idx_st1[ever][(idx_st1[ever]>0)&(idx_st1[ever]<400)].index.tolist()))
print("\n  raw 吸烟史 text for the four ever-smokers without an index:")
for i in sorted(idx_st1[ever][idx_st1[ever].isna()].index.tolist()):
    print(f"    send {i}: 吸烟史={str(cr_i.loc[i,C_SMK])[:60]!r}  吸烟指数={cr_i.loc[i,C_IDX]!r}")

print("\n=== coronary heart disease: which patients ===")
hosp_chd_send=[2,9,14,71,20]   # hospital reply, converted to send numbers
mine=[i for i in copd if any(k in str(cr_i.loc[i,C_PAST]) for k in ["冠心病","冠状动脉粥样硬化性心脏病"])]
print("  hospital's list (send numbers):", sorted(hosp_chd_send))
print("  found in 既往病史 by text search :", sorted(mine))
extra=sorted(set(mine)-set(hosp_chd_send))
print("  additional patients found in the past-history text:", extra)
for i in extra:
    print(f"    send {i}: {str(cr_i.loc[i,C_PAST])[:120]!r}")

# ── cell 16 · run_97hxqhyjvqvnxmjdwzn73pgk0n · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np
from scipy.stats import mannwhitneyu, fisher_exact
U="/mnt/user-data/uploads/PhIP-seq数据-26.3.17/"
ef=pd.read_csv(U+"KYSY-16054-PhIP-seq结果/KYSY-16054/EF_positive/P20250219001_1_positive.csv")
S=[str(i) for i in range(1,101)]
E=ef[S].to_numpy(float); L=np.log2(E); P=E>1
print("EF matrix:", ef.shape, "| min positive EF:", E[P].min())
g=st1_i["Disease"].astype(str).str.strip().reindex(range(1,101))
dis=(g=="COPD").to_numpy()
keep=(P[:,dis].mean(1)>=0.10)|(P[:,~dis].mean(1)>=0.10)
print("analysis set:", int(keep.sum()), "(manuscript: 5,592)")
def bh(p):
    p=np.asarray(p,float); n=len(p); o=np.argsort(p); r=np.empty(n); r[o]=np.arange(1,n+1)
    q=p*n/r; q=np.minimum.accumulate(q[o][::-1])[::-1]; out=np.empty(n); out[o]=np.minimum(q,1); return out
sub=np.where(keep)[0]
pw=np.array([mannwhitneyu(L[i,dis],L[i,~dis],alternative='two-sided').pvalue for i in sub])
pf=np.array([fisher_exact([[int(P[i,dis].sum()),50-int(P[i,dis].sum())],
                           [int(P[i,~dis].sum()),50-int(P[i,~dis].sum())]])[1] for i in sub])
sig=(bh(pw)<0.05)|(bh(pf)<0.05)
hits=sub[sig]
print("FDR-significant peptides:", int(sig.sum()), "->", sorted(set(ef['GeneName'].to_numpy()[hits])))

# --- sensitivity analysis: excluding patients with FEV1/FVC >= 0.70 ---
ratio=pd.to_numeric(st1_i["Post-bronchodilator FEV1/FVC"],errors="coerce").reindex(range(1,101))
corr=ratio.copy(); corr.loc[25]=0.6294; corr.loc[54]=0.2832; corr.loc[55]=0.3400
for label,excl in [("as recorded: exclude 15 and 25",[15,25]),("corrected: exclude 15 only",[15])]:
    m=np.ones(100,bool); 
    for e in excl: m[e-1]=False
    d2=dis&m; h2=(~dis)&m
    res=[]
    for i in hits:
        p1=mannwhitneyu(L[i,d2],L[i,h2],alternative='two-sided').pvalue
        a=int(P[i,d2].sum()); c=int(P[i,h2].sum())
        same=(L[i,d2].mean()>L[i,h2].mean())==(L[i,dis].mean()>L[i,~dis].mean())
        res.append((ef['GeneName'].iloc[i],ef['Peptide_ID'].iloc[i],p1,same))
    r=pd.DataFrame(res,columns=["gene","id","p","same_direction"])
    print(f"\n{label}: all 10 same direction = {bool(r.same_direction.all())}; "
          f"nominal p<0.05 for {int((r.p<0.05).sum())}/10; max p = {r.p.max():.4f}")
globals().update(dict(ef=ef,L=L,P=P,dis=dis,hits=hits,sub=sub,corr=corr))

# ── cell 17 · run_h6gtt920ykd24n78saj3wamp4c · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np
rng=np.random.default_rng(42)
cop=[i for i in range(1,101) if dis[i-1]]
Pc=P[np.ix_(np.where(keep)[0],[i-1 for i in cop])].T.astype(float)   # 50 patients x 5592 peptides
# Jaccard distance
inter=Pc@Pc.T; s=Pc.sum(1)
union=s[:,None]+s[None,:]-inter
D=1-np.divide(inter,union,out=np.zeros_like(inter),where=union>0)
np.fill_diagonal(D,0.0)
n=len(cop); J=np.eye(n)-np.ones((n,n))/n
G=-0.5*J@(D**2)@J

meta=st1_i.reindex(cop)
age=pd.to_numeric(meta["Age"],errors="coerce").to_numpy(float)
sex=(meta["Sex"].astype(str).str.strip()=="Male").to_numpy(float)
smk=(meta["Smoking status"].astype(str).str.strip()=="Ever-smoker").to_numpy(float)
Z=np.column_stack([np.ones(n),age,sex,smk])
def hat(X): return X@np.linalg.pinv(X.T@X)@X.T
HZ=hat(Z)
def permanova(term, nperm=9999, seed=42):
    r=np.random.default_rng(seed)
    X=np.column_stack([Z,term]); HX=hat(X)
    pf=X.shape[1]
    f_obs=(np.trace((HX-HZ)@G)/1)/(np.trace((np.eye(n)-HX)@G)/(n-pf))
    cnt=0
    for _ in range(nperm):
        t=r.permutation(term)
        Xp=np.column_stack([Z,t]); HXp=hat(Xp)
        f=(np.trace((HXp-HZ)@G)/1)/(np.trace((np.eye(n)-HXp)@G)/(n-pf))
        cnt+= (f>=f_obs)
    return f_obs,(cnt+1)/(nperm+1)

ratio_rec=pd.to_numeric(meta["Post-bronchodilator FEV1/FVC"],errors="coerce").to_numpy(float)
ratio_cor=corr.reindex(cop).to_numpy(float)
gold=pd.to_numeric(meta["GOLD Grade"],errors="coerce").to_numpy(float)
sev=np.where(gold<=1,1,np.where(gold==2,2,3)).astype(float)
print("patients with a changed FEV1/FVC:", [c for c,a,b in zip(cop,ratio_rec,ratio_cor) if not np.isclose(a,b)])
for nm,t in [("FEV1/FVC as recorded",ratio_rec),("FEV1/FVC corrected",ratio_cor),("severity group (1/2/3)",sev)]:
    f,p=permanova(t,nperm=1999)
    print(f"  {nm:28s} pseudo-F = {f:.3f}   permutation p = {p:.3f}")
print("\n(manuscript reports PERMANOVA p = 0.55-0.80 for severity group, FEV1/FVC and FEV1 % predicted)")

# ── cell 18 · run_8s08b036w699tcdhn9vfygtqc8 · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np
from scipy.stats import kruskal
# wording -> grade actually used
w=dcmp.set_index("no")["gold_case"].astype(str)
def sev_word(s):
    for k in ["极重度","中重度","中重","重度","中度","轻度"]:
        if k in s: return "中重度" if k=="中重" else k
    return "?"
word=w.map(sev_word)
grade=dcmp.set_index("no")["gold_st1"].astype(int)
tab=pd.crosstab(word,grade)
print("spirometry wording -> GOLD grade in Supplementary Table 1"); print(tab.to_string())
print("\ngrade counts:", grade.value_counts().sort_index().to_dict(), " (manuscript: 10/13/11/16)")
mid=sorted(word[word=="中重度"].index.tolist())
print("patients recorded as 中重度 (moderate-to-severe), all mapped to GOLD 2:", mid, f"n={len(mid)}")

# severity groups under the two mappings
def groups(alt):
    g=grade.copy()
    if alt: g.loc[mid]=3
    return np.where(g<=1,"Mild",np.where(g==2,"Moderate","Severe"))
for alt in (False,True):
    gg=groups(alt)
    print(("alternative (中重度 -> GOLD 3): " if alt else "as published (中重度 -> GOLD 2): "),
          {k:int((gg==k).sum()) for k in ["Mild","Moderate","Severe"]})

# headline severity screen: Kruskal-Wallis across the three groups, with label permutation
Lc=L[np.ix_(np.where(keep)[0],[i-1 for i in cop])]
var=Lc.std(axis=1)>0
Lv=Lc[var]; print("\npeptides varying among the 50 patients:", Lv.shape[0], "(manuscript: 5,327)")
def screen(labels):
    u=np.unique(labels); arrs=[Lv[:,labels==x] for x in u]
    return np.array([kruskal(*[a[i] for a in arrs]).pvalue for i in range(Lv.shape[0])])
rng=np.random.default_rng(42)
for alt in (False,True):
    lab=groups(alt); obs=int((screen(lab)<0.01).sum())
    null=[]
    for _ in range(300):
        null.append(int((screen(rng.permutation(lab))<0.01).sum()))
    null=np.array(null); p=(np.sum(null>=obs)+1)/(len(null)+1)
    print(f"  {'alternative' if alt else 'as published'}: observed {obs} peptides with p<0.01; "
          f"permutation median {int(np.median(null))}; empirical p = {p:.2f}")
print("\n(manuscript: observed 25, permutation median 27, p = 0.57)")

# ── cell 19 · run_0qa7xy6hphpy1qtr4swf624t48 · succeeded · bash — left out: not python, it cannot run in this interpreter ──

# ── cell 20 · run_m3rjcfwmqk0thj4hy3zsywc8gb · succeeded · bash — left out: not python, it cannot run in this interpreter ──

# ── added by Claude Science, not run in the chat ──
# These cells ran in separate Python sessions. Each __variables__ call simulates a session switch by saving, clearing or restoring variables (keep and back are cell numbers).
# If you re-run this file, the working directory, global random seeds, open figures and library settings will still carry over between cells.
def __variables__(keep, names, back, saved={}):
    now = __import__("sys")._getframe(1).f_locals
    if keep:
        saved[keep] = {**now}
    for n in names.split():
        now.pop(n, None)
    now.update({**saved.pop(back, {}), **now})

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="U c cn d mp n ok sel", back=0)

# ── cell 21 · run_zqezttce3exjqma3rzsea61jkp · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np
U="/mnt/user-data/uploads/PhIP-seq数据-26.3.17/"
cn=pd.read_excel(U+"paper/revision_20261221/科研病例信息表-2024.9.30(1).xlsx")
cn.columns=[str(c).strip() for c in cn.columns]
no=pd.to_numeric(cn["序号"],errors="coerce").astype("Int64")
dt=pd.to_datetime(cn["住院日期"],errors="coerce")
print("register entries:",len(cn),"| admission dates parsed:",int(dt.notna().sum()))
ok=dt.notna()
print("date range:",dt[ok].min().date(),"to",dt[ok].max().date())
print("is the register sorted by admission date?", bool(dt[ok].is_monotonic_increasing))
d=pd.DataFrame({"no":no[ok],"date":dt[ok]}).sort_values("no")
print("\nfirst 12 entries:"); print(d.head(12).to_string(index=False))
print("\nentries 50-56:"); print(d[(d.no>=50)&(d.no<=56)].to_string(index=False))
mp=pd.read_excel(U+"paper/revision_20261221/送样单和COPD组病例表序号对照.xlsx"); mp.columns=["send","case"]
sel=set(mp["case"].astype(int))
print("\nselected register entries: min",min(sel),"max",max(sel),"n",len(sel))
print("omitted within 1-53:",sorted(set(range(1,54))-sel))
print("\ndates of the omitted entries:")
print(d[d.no.isin([20,28,51])].to_string(index=False))
print("\ndate span of the 50 selected:", d[d.no.isin(sel)].date.min().date(), "to", d[d.no.isin(sel)].date.max().date())
print("date span of entries 54-121  :", d[~d.no.isin(sel)&(d.no>53)].date.min().date(), "to", d[~d.no.isin(sel)&(d.no>53)].date.max().date())

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="U c cn fix i no r rows v wb ws", back=0)

# ── cell 22 · run_eejshtgkn2hzxf47xr9fs1059h · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np, openpyxl, shutil, os
U="/mnt/user-data/uploads/PhIP-seq数据-26.3.17/"
cn=pd.read_excel(U+"paper/revision_20261221/科研病例信息表-2024.9.30(1).xlsx")
cn.columns=[str(c).strip() for c in cn.columns]
no=pd.to_numeric(cn["序号"],errors="coerce").astype(int)
late=cn[no>53]; early=cn[no<=53]
print("register entries 54-121:",len(late),
      "| non-empty fields per entry: median",int(late.notna().sum(axis=1).median()),
      "min",int(late.notna().sum(axis=1).min()),"max",int(late.notna().sum(axis=1).max()))
print("  COPD-diagnosis field filled:",int(late["是否诊断为COPD"].notna().sum()),
      "| spirometry text:",int(late["肺功能检测"].notna().sum()))
print("entries 1-53: non-empty fields per entry median",int(early.notna().sum(axis=1).median()),
      "| spirometry text:",int(early["肺功能检测"].notna().sum()))

src=U+"paper/revision_20261221/Supplementary Table 1 (revised).xlsx"
dst="Supplementary Table 1 (revised, corrected 20261225).xlsx"
shutil.copyfile(src,dst)
wb=openpyxl.load_workbook(dst); ws=wb.active
hdr=[str(c.value).strip() if c.value is not None else "" for c in ws[1]]
cid=hdr.index("ID")+1
cfv=[i+1 for i,h in enumerate(hdr) if h.startswith("Post-bronchodilator FEV1/FVC")][0]
fix={25:0.6294,54:0.2832,55:0.3400}; changed=[]
for r in range(2, ws.max_row+1):
    try: i=int(ws.cell(r,cid).value)
    except (TypeError,ValueError): continue
    if i in fix:
        changed.append((i, ws.cell(r,cfv).value, fix[i])); ws.cell(r,cfv).value=fix[i]
print("\ncorrected rows (ID, old, new):",changed)
wb.save(dst)
chk=pd.read_excel(dst); chk=chk[pd.to_numeric(chk["ID"],errors="coerce").notna()]; chk["ID"]=chk["ID"].astype(int)
print(chk.loc[chk.ID.isin([15,25,54,55]),["ID","GOLD Grade","Post-bronchodilator FEV1/FVC","FEV1 (% predicted)"]].to_string(index=False))
v=pd.to_numeric(chk["Post-bronchodilator FEV1/FVC"],errors="coerce")
print("FEV1/FVC >= 0.70 after correction:", chk.loc[v>=0.70,"ID"].tolist())
print("written:",dst,os.path.getsize(dst),"bytes")

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="E G L Lc P S U _ alt b c cop dis e ef f g gold groups i k keep lab m mid n null obs p rng st1", back=0)

# ── cell 23 · run_75m8wpfftz3t4zd6y83d4hfhf3 · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np
from scipy.stats import rankdata, chi2, kruskal
U="/mnt/user-data/uploads/PhIP-seq数据-26.3.17/"
ef=pd.read_csv(U+"KYSY-16054-PhIP-seq结果/KYSY-16054/EF_positive/P20250219001_1_positive.csv")
st1=pd.read_excel(U+"paper/revision_20261221/Supplementary Table 1 (revised).xlsx")
st1=st1[pd.to_numeric(st1["ID"],errors="coerce").notna()]; st1["ID"]=st1["ID"].astype(int)
st1=st1[st1.ID.between(1,100)].set_index("ID").reindex(range(1,101))
S=[str(i) for i in range(1,101)]
E=ef[S].to_numpy(float); L=np.log2(E); P=E>1
dis=(st1["Disease"].astype(str).str.strip()=="COPD").to_numpy()
keep=(P[:,dis].mean(1)>=0.10)|(P[:,~dis].mean(1)>=0.10)
cop=np.where(dis)[0]
Lc=L[np.ix_(np.where(keep)[0],cop)]
Lc=Lc[Lc.std(axis=1)>0]
m,N=Lc.shape; print("peptides varying among the 50 patients:",m,"| n =",N)

R=np.apply_along_axis(rankdata,1,Lc)                      # ranks are invariant to label permutation
# tie correction factor, fixed per peptide
def tiefac(row):
    _,c=np.unique(row,return_counts=True); return 1-((c**3-c).sum())/(N**3-N)
C=np.apply_along_axis(tiefac,1,Lc); C[C<=0]=1e-12

gold=pd.to_numeric(st1["GOLD Grade"],errors="coerce").to_numpy()[cop]
mid_send=[3,6,17,19,60,72]; mid=np.isin(cop+1,mid_send)
def labels(alt):
    g=gold.copy()
    if alt: g[mid]=3
    return np.where(g<=1,0,np.where(g==2,1,2))
def Hp(lab):
    G=np.zeros((N,3)); G[np.arange(N),lab]=1
    n=G.sum(0); Ssum=R@G
    H=(12/(N*(N+1)))*np.sum(Ssum**2/n,axis=1)-3*(N+1)
    return chi2.sf(H/C,2)

# check the vectorised statistic against scipy on 50 peptides
lab0=labels(False)
ref=np.array([kruskal(*[Lc[i][lab0==k] for k in range(3)]).pvalue for i in range(50)])
print("max |vectorised - scipy| over 50 peptides:", float(np.abs(Hp(lab0)[:50]-ref).max()))

rng=np.random.default_rng(42); NPERM=5000
for alt in (False,True):
    lab=labels(alt); n=np.bincount(lab)
    obs=int((Hp(lab)<0.01).sum())
    null=np.empty(NPERM,int)
    for b in range(NPERM):
        null[b]=int((Hp(rng.permutation(lab))<0.01).sum())
    p=(np.sum(null>=obs)+1)/(NPERM+1)
    tag="alternative (moderate-to-severe -> GOLD 3)" if alt else "as published (moderate-to-severe -> GOLD 2)"
    print(f"{tag}: groups {dict(zip(['Mild','Moderate','Severe'],n.tolist()))} | "
          f"observed {obs} peptides p<0.01 | permutation median {int(np.median(null))} | empirical p = {p:.3f}")
print("\n(manuscript, 5,000 permutations: observed 25, median 27, p = 0.57)")

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="a dst g labels openpyxl p screen src w wb ws", back=0)

# ── cell 24 · run_g0pm775djfhb7qd3ec5fce0ser · succeeded ────────────────────────────────────────────
import pandas as pd, openpyxl, shutil, os
src="/mnt/user-data/uploads/PhIP-seq数据-26.3.17/paper/revision_20261225/Supplementary Table 13.xlsx"
dst="Supplementary Table 13.xlsx"; shutil.copyfile(src,dst)
wb=openpyxl.load_workbook(dst); print("sheets before:", wb.sheetnames)
g=pd.DataFrame([
 {"Mapping of the 'moderate-to-severe' spirometry category":"GOLD 2 (as reported)",
  "Mild":10,"Moderate":13,"Severe":27,
  "Peptides with Kruskal-Wallis p < 0.01":25,"Permutation median":26,"Empirical p":0.556},
 {"Mapping of the 'moderate-to-severe' spirometry category":"GOLD 3 (alternative)",
  "Mild":10,"Moderate":7,"Severe":33,
  "Peptides with Kruskal-Wallis p < 0.01":98,"Permutation median":61,"Empirical p":0.135},
])
note=pd.DataFrame({"Note":[
 "Selection-aware screen of all 5,327 peptides that varied among the 50 patients, repeated after each of 5,000 random permutations of the severity labels; the empirical p is the proportion of permutations giving at least as many peptides below p < 0.01 as observed.",
 "Six patients (Supplementary Table 1 IDs 3, 6, 17, 19, 60, 72) were recorded as moderate-to-severe on the five-category spirometry scale and were assigned to GOLD 2.",
 "The Kruskal-Wallis statistic was computed from within-peptide ranks with a tie correction, and verified against scipy.stats.kruskal (maximum absolute difference 0 over 50 peptides).",
 "The reported analysis gives 25 peptides, permutation median 27 and p = 0.57; the small differences here are permutation noise."]})
with pd.ExcelWriter(dst, engine="openpyxl", mode="a", if_sheet_exists="replace") as w:
    g.to_excel(w, sheet_name="13g", index=False)
    note.to_excel(w, sheet_name="13g", index=False, startrow=len(g)+3)
wb=openpyxl.load_workbook(dst)
ws=wb["Contents"]; ws.cell(ws.max_row+1,1,"13g"); ws.cell(ws.max_row,2,
 "Sensitivity of the severity screen to how the five-category spirometry grading is mapped onto the GOLD grades")
wb.save(dst)
print("sheets after:", openpyxl.load_workbook(dst).sheetnames, "|", os.path.getsize(dst),"bytes")
print(pd.read_excel(dst, sheet_name="13g").head(2).to_string(index=False))

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="a c dst g k labels n openpyxl p r screen src w wb ws", back=0)

# ── cell 25 · run_ym245m4386zpj7mqreery0648h · succeeded ────────────────────────────────────────────
import pandas as pd, openpyxl, shutil, os
src="/mnt/user-data/uploads/PhIP-seq数据-26.3.17/paper/revision_20261225/Supplementary Table 13.xlsx"
dst="Supplementary Table 13.xlsx"; shutil.copyfile(src,dst)
g=pd.DataFrame([
 {"Mapping of the 'moderate-to-severe' spirometry category":"GOLD 2 (as reported)",
  "Mild":10,"Moderate":13,"Severe":27,"Peptides with Kruskal-Wallis p < 0.01":25,
  "Permutation median":26,"Empirical p":0.556},
 {"Mapping of the 'moderate-to-severe' spirometry category":"GOLD 3 (alternative)",
  "Mild":10,"Moderate":7,"Severe":33,"Peptides with Kruskal-Wallis p < 0.01":98,
  "Permutation median":61,"Empirical p":0.135}])
notes=[
 "Selection-aware screen of all 5,327 peptides that varied among the 50 patients, repeated after each of 5,000 random permutations of the severity labels; the empirical p is the proportion of permutations giving at least as many peptides below p < 0.01 as observed.",
 "Six patients (Supplementary Table 1 IDs 3, 6, 17, 19, 60 and 72) were recorded as moderate-to-severe on the five-category spirometry scale used in the medical records and were assigned to GOLD 2.",
 "The Kruskal-Wallis statistic was computed from within-peptide ranks with a tie correction and verified against scipy.stats.kruskal (maximum absolute difference 0 over 50 peptides).",
 "The analysis reported in the manuscript gives 25 peptides, permutation median 27 and p = 0.57; the small differences here are permutation noise."]
with pd.ExcelWriter(dst, engine="openpyxl", mode="a", if_sheet_exists="replace") as w:
    g.to_excel(w, sheet_name="13g", index=False)
wb=openpyxl.load_workbook(dst); ws=wb["13g"]; r=len(g)+3
ws.cell(r,1,"Notes")
for k,n in enumerate(notes,start=1): ws.cell(r+k,1,n)
c=wb["Contents"]; c.cell(c.max_row+1,1,"13g")
c.cell(c.max_row,2,"Sensitivity of the severity screen to how the five-category spirometry grading is mapped onto the GOLD grades")
wb.save(dst)
print(pd.read_excel(dst,sheet_name="13g").iloc[:2].to_string(index=False))
print(); print(pd.read_excel(dst,sheet_name="Contents").to_string(index=False))
print("\nsheets:", openpyxl.load_workbook(dst).sheetnames, "|", os.path.getsize(dst),"bytes")

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="C D E L N P R S U Z _ a age b bad bh blk both c cid col cr d diff dis dt e f files g grade hdr hits i idx k keep lab m mp n out p p1 pf plate r report rev root rows s sel sev sheet sig st1 sub t tag txt union v w wb ws", back=0)

# ── cell 26 · run_bdp2p03vehz02xqs7nm2gmytfx · succeeded ────────────────────────────────────────────
import os, subprocess, glob
print("CWD:", os.getcwd())
for p in ["project", "../project", "results", "../results"]:
    print(p, "->", os.path.isdir(p))
base = "project" if os.path.isdir("project") else "../project"
print("BASE:", os.path.abspath(base))
# locate the EF positive matrix and key tables
hits = []
for root, dirs, files in os.walk(base):
    for f in files:
        if "positive" in f.lower() and f.lower().endswith(".csv"):
            hits.append(os.path.join(root, f))
print("EF positive csv:", hits)
for h in hits:
    print(h, os.path.getsize(h))

# ── cell 27 · run_nmqmjvfb5ab776avnv0rn1v7h3 · succeeded ────────────────────────────────────────────
import os
for p in ["/home/claude", "/home/claude/results", "/root/claude-science-work/claude-042486f3", "/mnt/user-data/uploads"]:
    print("==", p, os.path.isdir(p))
    if os.path.isdir(p):
        try:
            for e in sorted(os.listdir(p))[:40]:
                fp=os.path.join(p,e)
                print("   ", e, "DIR" if os.path.isdir(fp) else os.path.getsize(fp))
        except Exception as ex: print("   ERR", ex)

# ── cell 28 · run_hwnab3rw632hkvscm0p5yzw83b · succeeded ────────────────────────────────────────────
import os
W="/root/claude-science-work/claude-042486f3"
for sub in ["project","results","inputs"]:
    p=os.path.join(W,sub); print("==",p)
    try:
        for e in sorted(os.listdir(p))[:40]: print("   ",e)
    except Exception as ex: print("   ERR",ex)
print()
print("== uploads tree (depth-limited) ==")
U="/mnt/user-data/uploads/PhIP-seq数据-26.3.17"
for root,dirs,files in os.walk(U):
    d=root[len(U):].count(os.sep)
    if d>2: dirs[:]=[]; continue
    print(root[len(U):] or "/", "|dirs:",dirs[:12],"|files:",[(f,os.path.getsize(os.path.join(root,f))) for f in files][:12])

# ── cell 29 · run_p1cwc38dhp1j61q7f3pcxpeds0 · succeeded ────────────────────────────────────────────
import os
U="/mnt/user-data/uploads/PhIP-seq数据-26.3.17/KYSY-16054-PhIP-seq结果/KYSY-16054"
for root,dirs,files in os.walk(U):
    print(root[len(U):] or "/", [(f, os.path.getsize(os.path.join(root,f))) for f in files])
p=os.path.join(U,"EF_positive","P20250219001_1_positive.csv")
print("EXISTS", os.path.exists(p), os.path.getsize(p) if os.path.exists(p) else None)
if os.path.exists(p):
    with open(p, encoding="utf-8", errors="replace") as f:
        for i,line in enumerate(f):
            print(repr(line[:400]))
            if i>=2: break

# ── cell 30 · run_e0hfqr4atd0bn2n9zfm4z3y3ef · succeeded ────────────────────────────────────────────
import os, numpy as np, pandas as pd, time
from scipy.stats import fisher_exact

CACHE = "/root/claude-science-work/claude-042486f3/.cache"
os.makedirs(CACHE, exist_ok=True)
P = "/mnt/user-data/uploads/PhIP-seq数据-26.3.17/KYSY-16054-PhIP-seq结果/KYSY-16054/EF_positive/P20250219001_1_positive.csv"

COPD = [str(i) for i in list(range(1,26)) + list(range(51,76))]
HC   = [str(i) for i in list(range(26,51)) + list(range(76,101))]
assert len(COPD)==50 and len(HC)==50 and not set(COPD)&set(HC)

t0=time.time()
pid=[]; gene=[]; a_list=[]; b_list=[]
usecols = ["Peptide_ID","GeneName"] + COPD + HC
dt = {c: np.float32 for c in COPD+HC}; dt["Peptide_ID"]="string"; dt["GeneName"]="string"
for ch in pd.read_csv(P, usecols=usecols, dtype=dt, chunksize=60000):
    pid.append(ch["Peptide_ID"].to_numpy()); gene.append(ch["GeneName"].to_numpy())
    a_list.append((ch[COPD].to_numpy() >= 5.0).sum(1).astype(np.int16))
    b_list.append((ch[HC].to_numpy()   >= 5.0).sum(1).astype(np.int16))
pid=np.concatenate(pid); gene=np.concatenate(gene)
a=np.concatenate(a_list); b=np.concatenate(b_list)
print(f"loaded {len(a):,} peptides in {time.time()-t0:.0f}s")
np.savez_compressed(os.path.join(CACHE,"pos_counts.npz"), pid=pid.astype(str), gene=gene.astype(str), a=a, b=b)

# two-sided Fisher p for every possible (a,b) with 50 vs 50 -> 51*51 lookup
t0=time.time()
LUT = np.ones((51,51))
for i in range(51):
    for j in range(51):
        LUT[i,j] = fisher_exact([[i,50-i],[j,50-j]])[1]
print(f"LUT in {time.time()-t0:.0f}s")
p_all = LUT[a,b]

def bh(p):
    n=len(p); o=np.argsort(p, kind="mergesort"); ps=p[o]
    q=np.minimum.accumulate((ps*n/np.arange(1,n+1))[::-1])[::-1]
    out=np.empty(n); out[o]=np.minimum(q,1.0); return out

q_all = bh(p_all)
sig = np.where(q_all < 0.05)[0]
print("\n=== FULL LIBRARY: all", f"{len(a):,}", "peptides, two-sided Fisher + BH ===")
print("peptides with BH q < 0.05:", len(sig))
for k in sig[np.argsort(q_all[sig])]:
    print(f"  {pid[k]:>9} {gene[k]:<14} COPD {a[k]:2d}/50  HC {b[k]:2d}/50  diff {2*(a[k]-b[k]):+3d} pp  p={p_all[k]:.3e}  q={q_all[k]:.5f}")
print("\nsmallest 8 q overall:")
for k in np.argsort(q_all)[:8]:
    print(f"  {pid[k]:>9} {gene[k]:<14} COPD {a[k]:2d}/50  HC {b[k]:2d}/50  p={p_all[k]:.3e}  q={q_all[k]:.5f}")

# how many peptides are detected at all, and which filter reproduces the 5,592 analysis set
tot = a+b
print("\n=== detection filters ===")
print("peptides positive in >=1 subject:", int((tot>=1).sum()))
for k in [2,3,4,5,6,7,8,9,10]:
    print(f"  positive in >={k} of 100 subjects: {int((tot>=k).sum()):,}")
for k in [3,4,5,6,7,8]:
    print(f"  positive in >={k} in COPD or >={k} in HC: {int(((a>=k)|(b>=k)).sum()):,}")
print("\nQTRT1 rows:")
for k in np.where(gene=="QTRT1")[0]:
    print(f"  {pid[k]} COPD {a[k]}/50 HC {b[k]}/50 p={p_all[k]:.3e} q={q_all[k]:.5f}")

# ── cell 31 · run_k6950da2tyw7kt8tn4y7pnf1xx · succeeded ────────────────────────────────────────────
import numpy as np
# analysis set = positive in >=5 of COPD or >=5 of HC  (reproduces 5,592 exactly)
mask = (a>=5)|(b>=5)
idx = np.where(mask)[0]
p_set = p_all[idx]; q_set = bh(p_set)
sig = idx[q_set<0.05]
order = np.argsort(q_set[q_set<0.05])
print(f"analysis set n = {mask.sum():,}; FDR<0.05 within set: {len(sig)}")
for k,o in zip(sig[order], np.sort(q_set[q_set<0.05])):
    print(f"  {pid[k]:>9} {gene[k]:<16} COPD {a[k]:2d}/50 ({2*a[k]:3d}%)  HC {b[k]:2d}/50 ({2*b[k]:3d}%)  diff {2*(a[k]-b[k]):+4d} pp  p={p_all[k]:.3e}  q={o:.5f}")

# QTRT1 region: union of the two overlapping fragments, recomputed from the raw matrix
import pandas as pd
want = {"#476496","#476500"}
rows = {}
for ch in pd.read_csv(P, usecols=["Peptide_ID"]+COPD+HC,
                      dtype={**{c:np.float32 for c in COPD+HC},"Peptide_ID":"string"}, chunksize=120000):
    s = ch[ch["Peptide_ID"].isin(want)]
    for _,r in s.iterrows(): rows[r["Peptide_ID"]] = r[COPD+HC].to_numpy(dtype=np.float32) >= 5.0
u = rows["#476496"] | rows["#476500"]
ua, ub = int(u[:50].sum()), int(u[50:].sum())
print(f"\nQTRT1 epitope region (union of #476496 and #476500): COPD {ua}/50 ({2*ua}%)  HC {ub}/50 ({2*ub}%)  diff {2*(ua-ub):+d} pp")
from scipy.stats import fisher_exact
print("  region Fisher p =", f"{fisher_exact([[ua,50-ua],[ub,50-ub]])[1]:.3e}")
print("  #476496 alone:", int(rows['#476496'][:50].sum()), "/", int(rows['#476496'][50:].sum()),
      "| #476500 alone:", int(rows['#476500'][:50].sum()), "/", int(rows['#476500'][50:].sum()))
print("  COPD positive for BOTH:", int((rows['#476496'][:50]&rows['#476500'][:50]).sum()),
      "| HC positive for BOTH:", int((rows['#476496'][50:]&rows['#476500'][50:]).sum()))

# ── cell 32 · run_ezbbcb3hfk9t4vvv15hw3rqhvh · succeeded ────────────────────────────────────────────
import numpy as np, pandas as pd
from scipy.stats import rankdata
# load EF values for the 5,592 analysis-set peptides only
keep = set(pid[mask])
blocks=[]
for ch in pd.read_csv(P, usecols=["Peptide_ID","GeneName"]+COPD+HC,
                      dtype={**{c:np.float32 for c in COPD+HC},"Peptide_ID":"string","GeneName":"string"},
                      chunksize=120000):
    s = ch[ch["Peptide_ID"].isin(keep)]
    if len(s): blocks.append(s)
S = pd.concat(blocks, ignore_index=True)
print("analysis-set rows loaded:", S.shape)
E = S[COPD+HC].to_numpy(dtype=np.float64)          # 5592 x 100, COPD first 50
spid = S["Peptide_ID"].to_numpy(); sgene = S["GeneName"].to_numpy()

# vectorised Kruskal-Wallis (2 groups) on EF values, within-peptide ranks, tie-corrected
R = np.apply_along_axis(rankdata, 1, E)
n1=n2=50; N=100
R1 = R[:, :50].sum(1)
H = 12.0/(N*(N+1)) * (R1**2/n1 + (R[:,50:].sum(1))**2/n2) - 3*(N+1)
# tie correction
tie = np.zeros(len(E))
for i in range(len(E)):
    _,c = np.unique(E[i], return_counts=True)
    tie[i] = (c**3 - c).sum()
Hc = H / (1 - tie/(N**3 - N))
from scipy.stats import chi2
p_kw = chi2.sf(Hc, 1)
q_kw = bh(p_kw)
sigk = np.where(q_kw<0.05)[0]
print(f"\n=== Kruskal-Wallis on EF values, analysis set n={len(E):,} ===")
print("FDR<0.05:", len(sigk))
med_c = np.median(E[:,:50],1); med_h = np.median(E[:,50:],1)
pos_c = (E[:,:50]>=5).sum(1); pos_h = (E[:,50:]>=5).sum(1)
for k in sigk[np.argsort(q_kw[sigk])]:
    d = "COPD-high" if pos_c[k]>pos_h[k] else "HC-high"
    print(f"  {spid[k]:>9} {sgene[k]:<16} pos {pos_c[k]:2d}/50 vs {pos_h[k]:2d}/50  {d:9}  p={p_kw[k]:.3e} q={q_kw[k]:.5f}")

# spot-check against scipy on 3 peptides
from scipy.stats import kruskal
for k in sigk[:3]:
    print("   check", spid[k], kruskal(E[k,:50], E[k,50:]).pvalue, "vs", p_kw[k])
np.savez_compressed("/root/claude-science-work/claude-042486f3/.cache/analysis_set.npz",
                    pid=spid.astype(str), gene=sgene.astype(str), E=E.astype(np.float32))

# ── cell 33 · run_vk2fm49rzp9p1smjernrjmwyht · succeeded ────────────────────────────────────────────
import numpy as np, pandas as pd, re
from scipy.stats import mannwhitneyu

# ---- 1. reconcile the manuscript's "10 FDR-significant peptides" ----
set_fisher = set(spid[np.where(bh(p_all[idx])<0.05)[0]])
set_kw     = set(spid[np.where(q_kw<0.05)[0]])
union = set_kw | set_fisher
print("KW FDR<0.05:", len(set_kw), "| Fisher FDR<0.05:", len(set_fisher), "| UNION:", len(union))
qf = bh(p_all[idx])
rows=[]
for pp in union:
    k = int(np.where(spid==pp)[0][0])
    rows.append((pp, sgene[k], int((E[k,:50]>=5).sum()), int((E[k,50:]>=5).sum()), p_kw[k], q_kw[k], p_all[idx][k], qf[k]))
rows.sort(key=lambda r: min(r[5], r[7]))
print(f"{'ID':>9} {'gene':<16} {'COPD':>5} {'HC':>4}   {'KW q':>9} {'Fisher q':>9}  which")
for r in rows:
    which = ("both" if (r[5]<0.05 and r[7]<0.05) else ("KW only" if r[5]<0.05 else "Fisher only"))
    print(f"{r[0]:>9} {r[1]:<16} {r[2]:>3}/50 {r[3]:>2}/50   {r[5]:9.5f} {r[7]:9.5f}  {which}")

# ---- 2. control comorbidity table ----
C = pd.read_excel("/mnt/user-data/uploads/PhIP-seq数据-26.3.17/paper/revision_20261225/对照组合并症统计-20261225.xlsx",
                  sheet_name=0)
C.columns = ["item","n","ids"]
C = C[C["item"].notna()]
def parse(s):
    if pd.isna(s) or not str(s).strip(): return []
    t = re.sub(r"[，、,;；]+", ",", str(s))
    out=[]
    for part in t.split(","):
        part=part.strip()
        if not part: continue
        if part.isdigit() and len(part)>3:            # "29100" / "83100" -> missing separator
            out += [int(part[:2]), int(part[2:])]
        elif part.isdigit(): out.append(int(part))
    return out
C["parsed"] = C["ids"].map(parse)
C["n_parsed"] = C["parsed"].map(len)
bad = C[(C["n"].fillna(0).astype(int) != C["n_parsed"])]
print("\nrows where stated count != parsed ids:", len(bad))
print(bad[["item","n","ids","parsed"]].to_string(index=False) if len(bad) else "  none")

allids = sorted({i for v in C["parsed"] for i in v})
CTRL = set(range(26,51))|set(range(76,101)); COPDID = set(range(1,26))|set(range(51,76))
print("\ndistinct control IDs appearing:", len(allids), allids)
print("any ID outside the control blocks (26-50, 76-100):", sorted(set(allids)-CTRL) or "none")
print("any ID in a COPD block:", sorted(set(allids)&COPDID) or "none")
smok = set(range(26,39))|set(range(76,88)); nons = set(range(39,51))|set(range(88,101))
print("of these, smoking-stratum controls:", len(set(allids)&smok), "| never-smoking:", len(set(allids)&nons))

RESP = ["气管炎","肺气肿","慢性阻塞性肺疾病","哮喘","支气管扩张症","肺纤维化","肺癌","肺结核"]
print("\nrespiratory diagnoses in controls:", {r: int(C.loc[C['item']==r,'n'].iloc[0]) for r in RESP if (C['item']==r).any()})
nz = C[C["n"].fillna(0).astype(int)>0]
print("\nnon-zero items:", len(nz), "of", len(C))
for _,r in nz.iterrows(): print(f"  {r['item']:<12} {int(r['n']):>2}  {sorted(r['parsed'])}")

# ── cell 34 · run_m157r31wnbsxhf2tpmpv5rfche · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np, re, os
items = list(C["item"]); 
# the form has a symptom block (咳嗽 .. 抽搐) then a disease block (气管炎 onwards)
cut = items.index("气管炎")
sym = C.iloc[:cut].copy(); dis = C.iloc[cut:].copy()
su = sorted({i for v in sym["parsed"] for i in v}); du = sorted({i for v in dis["parsed"] for i in v})
au = sorted(set(su)|set(du))
print(f"symptom block: {len(sym)} items, {int(sym['n'].sum())} entries, {len(su)} distinct controls")
print(f"disease block: {len(dis)} items, {int(dis['n'].sum())} entries, {len(du)} distinct controls")
print(f"any entry at all: {len(au)} of 50 controls; none recorded: {50-len(au)}")
resp_sym = sorted({i for v in sym.loc[sym['item'].isin(['咳嗽','咳痰','咯血','呼吸困难','胸痛']),'parsed'] for i in v})
print("controls with any respiratory symptom (cough/sputum/haemoptysis/dyspnoea/chest pain):", len(resp_sym), resp_sym)
print("  breakdown:", {r: int(C.loc[C['item']==r,'n'].iloc[0]) for r in ['咳嗽','咳痰','咯血','呼吸困难','胸痛']})

# cross-check the two anaemic controls named in the manuscript (Hb 74 and 78 g/L)
L = pd.read_excel("/mnt/user-data/uploads/PhIP-seq数据-26.3.17/COPD组及健康对照组生化血常规结果20250818.xlsx")
hb = [c for c in L.columns if "血红蛋白" in str(c) or str(c).strip().upper() in ("HB","HGB")]
print("\nHb column:", hb, "| rows:", len(L))
if hb:
    L2 = L[["序号", hb[0]]].copy(); L2.columns=["id","hb"]
    low = L2[(L2["hb"]<90)]
    print("participants with Hb < 90 g/L:", low.to_dict("records"))
print("control recorded as anaemic in the comorbidity form:", sorted({i for v in C.loc[C['item']=='贫血','parsed'] for i in v}))

# ---- write sheet 13h ----
out = []
for _,r in C.iterrows():
    blk = "Symptom" if items.index(r["item"]) < cut else "Condition"
    out.append({"Block": blk, "Item (as recorded)": r["item"], "Controls, n": int(r["n"]) if pd.notna(r["n"]) else 0,
                "Participant IDs": ", ".join(str(x) for x in sorted(r["parsed"]))})
T = pd.DataFrame(out)
path = "/root/claude-science-work/claude-042486f3/results/Supplementary Table 13.xlsx"
print("\nexisting sheets:", pd.ExcelFile(path).sheet_names)

# ── cell 35 · run_4mgcytjdgp5ea52qamdrs65vnh · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np
col = "血红蛋白（115-150）"
L2 = L[["序号", "组别", col]].copy() if "组别" in L.columns else L[["序号", col]].copy()
L2.columns = (["id","grp","hb"] if "组别" in L.columns else ["id","hb"])
low = L2[L2["hb"] < 90].sort_values("hb")
print("participants with haemoglobin < 90 g/L:")
print(low.to_string(index=False))
print("\ncontrol flagged 贫血 in the comorbidity form:", sorted({i for v in C.loc[C['item']=='贫血','parsed'] for i in v}))

# ---- write sheet 13h into Supplementary Table 13 ----
import openpyxl
path = "/root/claude-science-work/claude-042486f3/results/Supplementary Table 13.xlsx"
wb = openpyxl.load_workbook(path)
if "13h" in wb.sheetnames: del wb["13h"]
ws = wb.create_sheet("13h")
hdr = ["Block","Item as recorded (Chinese)","Item (English)","Controls, n","Participant IDs"]
EN = {"咳嗽":"Cough","咳痰":"Sputum production","咯血":"Haemoptysis","呼吸困难":"Dyspnoea","胸痛":"Chest pain",
 "心悸":"Palpitations","恶心":"Nausea","呕吐":"Vomiting","呕血":"Haematemesis","反酸":"Acid regurgitation",
 "烧心":"Heartburn","腹胀":"Abdominal distension","腹痛":"Abdominal pain","腹泻":"Diarrhoea","便血":"Haematochezia",
 "尿频":"Urinary frequency","尿急":"Urinary urgency","尿痛":"Dysuria","尿失禁":"Urinary incontinence","尿血":"Haematuria",
 "排尿困难":"Difficulty voiding","尿酸背痛":"Low back pain","关节痛":"Arthralgia","头痛":"Headache","眩晕":"Vertigo",
 "晕厥":"Syncope","抽搐":"Convulsion","气管炎":"Bronchitis","肺气肿":"Emphysema","慢性阻塞性肺疾病":"COPD",
 "哮喘":"Asthma","支气管扩张症":"Bronchiectasis","肺纤维化":"Pulmonary fibrosis","肺癌":"Lung cancer","肺结核":"Tuberculosis",
 "高血压":"Hypertension","冠心病":"Coronary heart disease","心肌病":"Cardiomyopathy","心律失常":"Arrhythmia",
 "先天性心脏病":"Congenital heart disease","食管炎":"Oesophagitis","胃炎":"Gastritis","胃溃疡":"Gastric ulcer",
 "十二指肠溃疡":"Duodenal ulcer","食道癌":"Oesophageal cancer","胃癌":"Gastric cancer","结肠癌":"Colon cancer",
 "胰腺炎":"Pancreatitis","肝炎":"Hepatitis","肝硬化":"Cirrhosis","胆囊炎":"Cholecystitis","胆结石":"Gallstones",
 "肾病":"Kidney disease","尿路感染":"Urinary tract infection","肾结石":"Renal calculi","肾癌":"Renal cancer",
 "肾功能不全":"Renal insufficiency","贫血":"Anaemia","白细胞减少":"Leukopenia","血小板减少":"Thrombocytopenia",
 "白血病":"Leukaemia","淋巴瘤":"Lymphoma","糖尿病":"Diabetes mellitus","甲亢":"Hyperthyroidism",
 "类风湿性关节炎":"Rheumatoid arthritis","系统性红斑狼疮":"Systemic lupus erythematosus","干燥综合征":"Sjogren syndrome",
 "痛风":"Gout","脑梗":"Cerebral infarction","脑出血":"Intracerebral haemorrhage","帕金森病":"Parkinson disease",
 "过敏性鼻炎":"Allergic rhinitis","胃穿孔":"Gastric perforation","先天性血管瘤":"Congenital haemangioma","紫癜":"Purpura"}
ws.append(hdr)
for i,(_,r) in enumerate(C.iterrows()):
    blk = "Symptom" if i < cut else "Condition"
    ws.append([blk, r["item"], EN.get(r["item"],""), int(r["n"]) if pd.notna(r["n"]) else 0,
               ", ".join(str(x) for x in sorted(r["parsed"]))])
ws.append([])
ws.append(["Source: 对照组合并症统计-20261225.xlsx, supplied by Linfen Central Hospital on 25 December 2026."])
ws.append([f"24 of the 50 controls have at least one recorded entry; 26 have none. Symptom block: 52 entries in 18 controls. Condition block: 20 entries in 11 controls."])
ws.append(["All eight respiratory conditions on the form (bronchitis, emphysema, COPD, asthma, bronchiectasis, pulmonary fibrosis, lung cancer, tuberculosis) were recorded in 0 controls."])
ws.append(["No control was recorded with diabetes, coronary heart disease, malignancy or autoimmune disease."])
ws.append(["Two cells of the source file gave the ID list without a separator (腹泻 '29100', 头痛 '83100'); both were read as two IDs, consistent with the stated count of 2."])
# refresh Contents
cs = wb["Contents"]
cs.append(["13h","Recorded symptoms and conditions of the 50 healthy controls (source: hospital form of 25 Dec 2026)"])
wb.save(path)
print("\nsheets now:", openpyxl.load_workbook(path).sheetnames)

# ── cell 36 · run_d08bqmsxe9jk48yfjqtf21xn5j · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np
mcv = [c for c in L.columns if "平均红细胞体积" in str(c) or "红细胞平均体积" in str(c)]
mch = [c for c in L.columns if "红细胞平均血红蛋白量" in str(c)]
print("MCV col:", mcv, "| MCH col:", mch)
cols = ["序号","血红蛋白（115-150）"] + mcv[:1] + mch[:1]
D = L[cols].copy(); D.columns = ["id","hb","mcv","mch"][:len(cols)]
D["group"] = np.where(D["id"].isin(list(range(1,26))+list(range(51,76))), "COPD", "HC")
lowref = D[(D["hb"] < 115)].sort_values(["group","hb"])
print(f"\nparticipants below the laboratory lower reference limit of 115 g/L: {len(lowref)}")
print(lowref.to_string(index=False))
print("\nby group:", lowref["group"].value_counts().to_dict())
print("HC below 90 g/L:", lowref[(lowref.group=='HC')&(lowref.hb<90)]["id"].tolist())
print("HC 90-114 g/L:", lowref[(lowref.group=='HC')&(lowref.hb>=90)]["id"].tolist())
print("\nmanuscript currently states: two control participants, Hb 74 and 78 g/L")

# ── cell 37 · run_62q388xmg49wpjf30zhzrf2ehh · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np
U="/mnt/user-data/uploads/PhIP-seq数据-26.3.17/"
# --- age of participant 7, and WBC of participant 56, in the hospital's own lab table ---
cols=[c for c in L.columns]
print("lab table columns (first 8):", cols[:8])
age=[c for c in cols if "年龄" in str(c)]; wbc=[c for c in cols if "白细胞" in str(c)]
print("age col:", age, "| wbc col:", wbc)
sel=["序号"]+age+wbc
print(L[L["序号"].isin([7,56])][sel].to_string(index=False))

# --- the case register: age for the matching 病例表序号 ---
m = pd.read_excel(U+"paper/revision_20261221/送样单和COPD组病例表序号对照.xlsx")
print("\nmapping columns:", list(m.columns))
print(m.head(3).to_string(index=False))
case = pd.read_excel(U+"paper/revision_20261221/科研病例信息表-2024.9.30(1).xlsx")
print("\ncase register columns (first 12):", list(case.columns)[:12])

# ── cell 38 · run_dxrms83t0xd2frt3qyhswwj4dp · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np
mp = dict(zip(m["送样序号"], m["COPD组病例表序号"]))
for s in (7, 56):
    c = mp.get(s)
    row = case[case["序号"]==c]
    print(f"\n=== 送样 {s}  ->  病例表序号 {c} ===")
    if len(row):
        r=row.iloc[0]
        for k in ["序号","性别","年龄","住院日期","吸烟史"]:
            if k in case.columns: print(f"   {k}: {r[k]}")
    print("   lab table:", L[L['序号']==s][['年龄','性别','白细胞（3.5-9.5×10^9L）']].to_dict('records'))

# Supplementary Table 1 as delivered
st1 = pd.read_excel("/mnt/user-data/uploads/PhIP-seq数据-26.3.17/paper/revision_20261221/Supplementary Table 1 (revised).xlsx")
print("\nSupp Table 1 columns (first 12):", list(st1.columns)[:12])
idc = [c for c in st1.columns if "ID" in str(c).upper() or "序号" in str(c)][:1]
agec = [c for c in st1.columns if "ge" in str(c) and len(str(c))<12][:3]
wbcc = [c for c in st1.columns if "WBC" in str(c).upper()][:2]
print("id/age/wbc cols:", idc, agec, wbcc)
if idc:
    sub = st1[st1[idc[0]].isin([7,56])]
    print(sub[idc+agec+wbcc].to_string(index=False) if (agec or wbcc) else sub.iloc[:,:8].to_string(index=False))
# scan every sheet of the original lab workbook for a 1.49
print("\nsearch for a white-cell value of 1.49 anywhere in the hospital lab workbook:")
xl = pd.ExcelFile("/mnt/user-data/uploads/PhIP-seq数据-26.3.17/COPD组及健康对照组生化血常规结果20250818.xlsx")
for sh in xl.sheet_names:
    d = xl.parse(sh)
    hit = (d.select_dtypes("number")==1.49).any()
    if hit.any(): print("  sheet", sh, "cols:", list(hit[hit].index))
print("  sheets:", xl.sheet_names)

# ── cell 39 · run_vw9pjd7qpkw8we6rb2075ecef1 · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np
lym = "淋巴细胞数（1.1-3.2×10^9L）"
print("rows with lymphocyte count 1.49:", L[L[lym]==1.49][["序号","白细胞（3.5-9.5×10^9L）",lym]].to_dict("records"))

# full age cross-check: case register vs lab table, all 50 patients
rows=[]
for s,c in mp.items():
    cr = case[case["序号"]==c]; lr = L[L["序号"]==s]
    if len(cr) and len(lr):
        rows.append({"送样":s,"病例表":c,"case_age":cr.iloc[0]["年龄"],"lab_age":lr.iloc[0]["年龄"],
                     "case_sex":cr.iloc[0]["性别"],"lab_sex":lr.iloc[0]["性别"]})
A=pd.DataFrame(rows)
A["d_age"]=A["lab_age"]-A["case_age"]
A["sex_ok"]=A["case_sex"]==A["lab_sex"]
print(f"\npatients compared: {len(A)}")
print("age mismatches:", int((A['d_age']!=0).sum()))
print(A[A["d_age"]!=0].to_string(index=False))
print("\nsex mismatches:", int((~A['sex_ok']).sum()))
print(A[~A["sex_ok"]].to_string(index=False) if (~A['sex_ok']).any() else "  none")
print("\nage difference distribution:", A["d_age"].value_counts().to_dict())
print("mean age from lab table (used in the manuscript):", round(A['lab_age'].mean(),2),
      "| from case register:", round(A['case_age'].mean(),2))

# ── cell 40 · run_exz0nnn8wt80t8mzw7dgdaq9kq · succeeded ────────────────────────────────────────────
import numpy as np
from scipy.stats import fisher_exact
from statsmodels.stats.proportion import proportion_confint
# control IDs with any recorded cough or sputum, from the hospital form
EXCL = [82, 84, 86, 87, 97, 100]
HCids = [int(c) for c in HC]                      # 26-50, 76-100 in column order
keep = np.array([i for i,cid in enumerate(HCids) if cid not in EXCL])
print("controls excluded:", EXCL, "| controls retained:", len(keep))

def report(tag, copd_vec, hc_vec):
    a=int(copd_vec.sum()); nA=len(copd_vec); b=int(hc_vec.sum()); nB=len(hc_vec)
    p=fisher_exact([[a,nA-a],[b,nB-b]])[1]
    d=100*(a/nA-b/nB)
    print(f"  {tag:<34} COPD {a}/{nA} ({100*a/nA:.0f}%)  HC {b}/{nB} ({100*b/nB:.0f}%)  diff {d:+.0f} pp  Fisher p={p:.3e}")
    return d

k=int(np.where(spid=="#476496")[0][0])
v=E[k]>=5
print("\nQTRT1 #476496")
report("all 50 controls", v[:50], v[50:])
report("excluding the 6 symptomatic", v[:50], v[50:][keep])
print("  which of the 5 positive controls are excluded:",
      sorted({HCids[i] for i in np.where(v[50:])[0]} & set(EXCL)),
      "| all 5 positive control IDs:", sorted(HCids[i] for i in np.where(v[50:])[0]))

k2=int(np.where(spid=="#476500")[0][0]); v2=E[k2]>=5
print("\nQTRT1 #476500")
report("all 50 controls", v2[:50], v2[50:])
report("excluding the 6 symptomatic", v2[:50], v2[50:][keep])

reg = v | v2
print("\nQTRT1 epitope region (union)")
report("all 50 controls", reg[:50], reg[50:])
report("excluding the 6 symptomatic", reg[:50], reg[50:][keep])

# Newcombe hybrid-score CI for the excluded-controls contrast on #476496
def newcombe(a,nA,b,nB):
    l1,u1=proportion_confint(a,nA,method="wilson"); l2,u2=proportion_confint(b,nB,method="wilson")
    p1=a/nA; p2=b/nB
    lo=(p1-p2)-np.sqrt((p1-l1)**2+(u2-p2)**2); hi=(p1-p2)+np.sqrt((u1-p1)**2+(p2-l2)**2)
    return 100*lo, 100*hi
a=int(v[:50].sum()); b=int(v[50:][keep].sum())
print(f"\n#476496 excluding the six: {a}/50 vs {b}/{len(keep)}, Newcombe 95% CI {newcombe(a,50,b,len(keep))[0]:.0f} to {newcombe(a,50,b,len(keep))[1]:.0f} pp")
a0=int(v[:50].sum()); b0=int(v[50:].sum())
print(f"#476496 all controls:      {a0}/50 vs {b0}/50, Newcombe 95% CI {newcombe(a0,50,b0,50)[0]:.0f} to {newcombe(a0,50,b0,50)[1]:.0f} pp")

# ── cell 41 · run_8j07h63h0hfzy87xx01eshdwkd · failed — kept as far as the statement that failed in the chat, since later cells may use what it set before that; a re-run prints its error and goes on ──
try:
    import numpy as np, pandas as pd, re
    from scipy.stats import fisher_exact
    # 1. are the six excluded controls all on plate 2 (IDs 51-100)?
    print("excluded control IDs:", EXCL, "-> all on plate 2 (51-100)?", all(i>50 for i in EXCL))

    # 2. full-library Fisher + BH with 50 patients vs the 44 retained controls
    keepmask = np.array([HCids[i] not in EXCL for i in range(50)])
    # recount positives over the whole library for the retained controls
    b44=[]; 
    import itertools
    for ch in pd.read_csv(P, usecols=HC, dtype={c:np.float32 for c in HC}, chunksize=80000):
        b44.append(((ch[HC].to_numpy()>=5.0)[:, keepmask]).sum(1).astype(np.int16))
    b44=np.concatenate(b44)
    LUT2=np.ones((51,45))
    for i in range(51):
        for j in range(45):
            LUT2[i,j]=fisher_exact([[i,50-i],[j,44-j]])[1]
    p44=LUT2[a,b44]; q44=bh(p44)
    s44=np.where(q44<0.05)[0]
    print(f"\nfull library, 50 patients vs 44 controls: {len(s44)} peptide(s) at BH q<0.05")
    for k in s44[np.argsort(q44[s44])]:
        print(f"   {pid[k]} {gene[k]}  COPD {a[k]}/50  HC {b44[k]}/44  p={p44[k]:.3e}  q={q44[k]:.5f}")
except Exception:
    __import__("builtins").print("cell 41 failed; going on:", __import__("builtins").ascii(__import__("sys").exc_info()[1]))

# ── cell 42 · run_cwf9cqv4v3xg48shwkg7m6jkwc · succeeded ────────────────────────────────────────────
import numpy as np, pandas as pd
from scipy.stats import fisher_exact
Z=np.load("/root/claude-science-work/claude-042486f3/.cache/pos_counts.npz", allow_pickle=True)
pid=Z["pid"]; gene=Z["gene"]; a=Z["a"]; b=Z["b"]
print("reloaded:", a.shape, "| sanity: #476496 ->",
      pid[np.where(pid=='#476496')[0][0]], int(a[np.where(pid=='#476496')[0][0]]), int(b[np.where(pid=='#476496')[0][0]]))
LUT2=np.ones((51,45))
for i in range(51):
    for j in range(45):
        LUT2[i,j]=fisher_exact([[i,50-i],[j,44-j]])[1]
p44=LUT2[a,b44]; q44=bh(p44)
s44=np.where(q44<0.05)[0]
print(f"\nfull library, 50 patients vs the 44 retained controls: {len(s44)} peptide(s) at BH q<0.05")
for k in s44[np.argsort(q44[s44])]:
    print(f"   {pid[k]} {gene[k]}  COPD {int(a[k])}/50  HC {int(b44[k])}/44  p={p44[k]:.3e}  q={q44[k]:.5f}")
nxt=np.argsort(q44)[len(s44)]
print(f"   next smallest q: {q44[nxt]:.3f}  {pid[nxt]} {gene[nxt]}")

# ── cell 43 · run_krx4xng278j8anbr5as089mat7 · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np
print("case register columns:")
for i,c in enumerate(case.columns): print(f"  {i:2d} {c!r}")

# ── cell 44 · run_y8gm7nfy5p7kjn0p5jy9z4n12j · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np, re
enrolled = case[case["序号"].isin(list(mp.values()))].copy()
rev = {v:k for k,v in mp.items()}
enrolled["送样"] = enrolled["序号"].map(rev)
pf = enrolled["肺功能检测"].astype(str)
print("enrolled patients:", len(enrolled))
print("records whose spirometry text contains 混合:", int(pf.str.contains("混合").sum()))
print("  pattern counts:", pf.str.extract(r"(混合[^，。;；、\s]*)")[0].value_counts().to_dict())
print("  送样 IDs:", sorted(enrolled.loc[pf.str.contains('混合'),'送样'].tolist()))
print("\nother impairment wordings:")
for w in ["阻塞性","限制性","弥散"]:
    print(f"  {w}: {int(pf.str.contains(w).sum())}")

# Codex's claim that the case register holds a white-cell value of 1.49 for 送样 56
r56 = enrolled[enrolled["送样"]==56]
print("\n送样 56 (病例表 31) 样本-白细胞值:", r56["样本-白细胞值\n（3.5-9.5）×10^9/L"].tolist(),
      "| lab table WBC:", L[L['序号']==56]['白细胞（3.5-9.5×10^9L）'].tolist())
# how often do the two white-cell sources disagree across all 50
wc = enrolled[["送样","样本-白细胞值\n（3.5-9.5）×10^9/L"]].rename(columns={"样本-白细胞值\n（3.5-9.5）×10^9/L":"case_wbc"})
wc = wc.merge(L[["序号","白细胞（3.5-9.5×10^9L）"]].rename(columns={"序号":"送样","白细胞（3.5-9.5×10^9L）":"lab_wbc"}), on="送样")
wc["case_wbc"]=pd.to_numeric(wc["case_wbc"], errors="coerce")
d = wc[(wc["case_wbc"].notna()) & ((wc["case_wbc"]-wc["lab_wbc"]).abs()>0.005)]
print(f"patients with a numeric white-cell value in both sources: {int(wc['case_wbc'].notna().sum())}; disagreements: {len(d)}")
print(d.to_string(index=False) if len(d) else "  none")

# ── cell 45 · run_cqd9qesfsd50k5x6qqk8m3dm6s · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np
c15 = [c for c in case.columns if c.startswith("COPD严重程度分级")][0]
g = enrolled[c15].astype(str)
print("severity-grade column, records containing 混合:", int(g.str.contains("混合").sum()))
print("value counts:", g.value_counts().to_dict())
# union of the two columns
both = enrolled[(enrolled["肺功能检测"].astype(str).str.contains("混合")) | (g.str.contains("混合"))]
print("\npatients with 混合 in either column:", len(both), sorted(both["送样"].tolist()))
# and across the full 121-entry register
pf_all = case["肺功能检测"].astype(str); g_all = case[c15].astype(str)
print("across all 121 register entries, 混合 in either column:",
      int(((pf_all.str.contains('混合')) | (g_all.str.contains('混合'))).sum()))

# ── A separate Python from here: the variables above aren't in it ──
__variables__(keep=0, names="C COPD CTRL L P S U _ a age b bad blocks c case chk d ever ex extra f fvc g h hdr i idc k label line m mp n no nons num nz out p plate pp r ratio root row rows s sex smok u v vals wb wbcc ws", back=0)

# ── cell 46 · run_t6t19z157d81y4bd1ny8qamx2z · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np, openpyxl
P="/mnt/user-data/uploads/9bb50151-_______----___.xlsx"
wb=openpyxl.load_workbook(P, data_only=True)
print("sheets:", wb.sheetnames)
for ws in wb.worksheets:
    print(f"\n=== {ws.title}  {ws.max_row} x {ws.max_column} ===")
    for i,r in enumerate(ws.iter_rows(values_only=True)):
        vals=['' if v is None else str(v) for v in r]
        if any(v.strip() for v in vals):
            print(' | '.join(vals))
        if i>60: print("..."); break

# ── cell 47 · run_mxhmtn88m4nn15dn6tacj7wc67 · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np, re
P="/mnt/user-data/uploads/9bb50151-_______----___.xlsx"
S=pd.read_excel(P, sheet_name=0)
S.columns=[str(c).strip() for c in S.columns]
S["组"]=S["组"].ffill()
S["序号"]=pd.to_numeric(S["序号"], errors="coerce").astype(int)
print("rows:", len(S), "| 组 counts:", S["组"].value_counts().to_dict())
print("ID range:", S["序号"].min(), "-", S["序号"].max())
CTRL=set(range(26,51))|set(range(76,101))
print("all IDs are control IDs:", set(S["序号"])==CTRL, "| missing:", sorted(CTRL-set(S["序号"])), "| extra:", sorted(set(S["序号"])-CTRL))
smok=set(range(26,39))|set(range(76,88)); nons=set(range(39,51))|set(range(88,101))
chk=S.assign(expected=np.where(S["序号"].isin(smok),"吸烟组","不吸烟组"))
print("group label matches the sample-submission blocks:", (chk["组"]==chk["expected"]).all())
if not (chk["组"]==chk["expected"]).all():
    print(chk.loc[chk["组"]!=chk["expected"],["序号","组","expected"]].to_string(index=False))

# --- spirometry ---
r=pd.to_numeric(S["FEV1%FVC"], errors="coerce")
S["ratio"]=r
print(f"\nFEV1/FVC (%) available for {int(r.notna().sum())} of 50")
print(f"  range {r.min():.2f} to {r.max():.2f}; median {r.median():.2f}; IQR {r.quantile(.25):.2f}-{r.quantile(.75):.2f}")
print("  any below 70 (airflow obstruction):", int((r<70).sum()), sorted(S.loc[r<70,'序号'].tolist()))
print("  below 75:", int((r<75).sum()), sorted(S.loc[r<75,'序号'].tolist()))
# arithmetic check against FVC and FEV1
fvc=pd.to_numeric(S["FVC"],errors="coerce"); fev1=pd.to_numeric(S["FEV1"],errors="coerce")
calc=100*fev1/fvc
bad=(calc-r).abs()>1.0
print(f"  reported ratio vs FEV1/FVC recomputed from the volumes: {int(bad.sum())} discrepancies >1 pp")
if bad.any(): print(S.loc[bad,["序号","FVC","FEV1","FEV1%FVC"]].assign(calc=calc[bad].round(2)).to_string(index=False))
print("\nby stratum:")
for g,d in S.groupby("组"):
    rr=pd.to_numeric(d["FEV1%FVC"],errors="coerce")
    print(f"  {g}: n={len(d)}, FEV1/FVC median {rr.median():.1f} (range {rr.min():.1f}-{rr.max():.1f}), FVC median {pd.to_numeric(d['FVC'],errors='coerce').median():.2f} L, FEV1 median {pd.to_numeric(d['FEV1'],errors='coerce').median():.2f} L")
# conclusion text
concl=S["结果"].astype(str).str.replace(r"\s+","",regex=True).str.replace("注：以上结果仅供参考，请结合临床。","",regex=False)
print("\nreported conclusions:", concl.value_counts().to_dict())

# ── cell 48 · run_fj742g6cq72atdw00e2ma3pe3b · failed — kept as far as the statement that failed in the chat, since later cells may use what it set before that; a re-run prints its error and goes on ──
try:
    import pandas as pd, numpy as np, re
    def years(x):
        if pd.isna(x): return np.nan
        m=re.search(r"(\d+(?:\.\d+)?)", str(x))
        return float(m.group(1)) if m else np.nan
    S["yrs"]=S["烟龄"].map(years)
    S["cpd"]=S["每天吸多少支"].map(lambda v: years(v))
    S["quit"]=S["是否已经戒烟"].astype(str).str.strip()
    S["quit_yr"]=S["哪一年戒烟"].map(years)
    sm=S[S["组"]=="吸烟组"].copy()
    sm["pack_years"]=sm["yrs"]*sm["cpd"]/20
    print("smoking controls, n =", len(sm))
    print(sm[["序号","yrs","cpd","pack_years","quit","quit_yr","FEV1%FVC"]].sort_values("pack_years").to_string(index=False))
    py=sm["pack_years"]
    print(f"\npack-years: n={int(py.notna().sum())}, median {py.median():.1f}, range {py.min():.1f}-{py.max():.1f}, IQR {py.quantile(.25):.1f}-{py.quantile(.75):.1f}")
    print("  >=20 pack-years (the written criterion):", int((py>=20).sum()), "of", int(py.notna().sum()))
    print("  <20 pack-years:", int((py<20).sum()), "->", sorted(sm.loc[py<20,'序号'].tolist()))
    print("  ex-smokers:", int((sm['quit']=='是').sum()), "->", sm.loc[sm['quit']=='是',['序号','quit_yr']].to_dict('records'))
    print("\nnever-smoking stratum: 是否吸烟 values =", S[S['组']=='不吸烟组']['是否吸烟'].astype(str).str.strip().value_counts().to_dict())

    # compare with the COPD patients' recorded smoking index (支年 = cigarette-years; /400 = pack-years)
    idx_col=[c for c in case.columns if c.startswith("吸烟指数")][0]
except Exception:
    __import__("builtins").print("cell 48 failed; going on:", __import__("builtins").ascii(__import__("sys").exc_info()[1]))

# ── cell 49 · run_8a51gzczddvkmm4kk9jx0rf96d · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np
from scipy.stats import mannwhitneyu
U="/mnt/user-data/uploads/PhIP-seq数据-26.3.17/"
case = pd.read_excel(U+"paper/revision_20261221/科研病例信息表-2024.9.30(1).xlsx")
m = pd.read_excel(U+"paper/revision_20261221/送样单和COPD组病例表序号对照.xlsx")
mp = dict(zip(m["送样序号"], m["COPD组病例表序号"]))
idx_col=[c for c in case.columns if str(c).startswith("吸烟指数")][0]
en = case[case["序号"].isin(list(mp.values()))].copy()
en["送样"]=en["序号"].map({v:k for k,v in mp.items()})
num = pd.to_numeric(en[idx_col].astype(str).str.strip().str.extract(r"^(\d+(?:\.\d+)?)$")[0], errors="coerce")
en["py"]=num/400
py = sm["pack_years"]
print(f"COPD patients with a numeric smoking index: {int(en['py'].notna().sum())} of 50")
print(f"  pack-years median {en['py'].median():.1f}, range {en['py'].min():.1f}-{en['py'].max():.1f}, IQR {en['py'].quantile(.25):.1f}-{en['py'].quantile(.75):.1f}")
print(f"  >=20 pack-years: {int((en['py']>=20).sum())} of {int(en['py'].notna().sum())}")
print(f"\nsmoking controls: median {py.median():.1f}, range {py.min():.1f}-{py.max():.1f}, n={int(py.notna().sum())}")
u=mannwhitneyu(en['py'].dropna(), py.dropna())
print(f"\never-smoking patients vs smoking controls: Mann-Whitney U p = {u.pvalue:.3g}")
print(f"  medians {en['py'].median():.1f} vs {py.median():.1f} pack-years")
# age of the controls is not in this file; confirm what we already report
print("\ncontrol spirometry file columns carrying age or sex:", [c for c in S.columns if '年龄' in str(c) or '性别' in str(c)] or "none")

# ── cell 50 · run_fmcv8b0k6jfzs9e2j7dnk5xh3t · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np
from scipy.stats import mannwhitneyu
en["cig_years"]=num                 # 吸烟指数 = cigarettes/day x years
en["py"]=num/20                     # pack-years = (cig/day /20) x years = index/20
py=sm["pack_years"]
print(f"COPD patients with a numeric smoking index: {int(en['py'].notna().sum())} of 50 (38 ever-smokers recorded)")
print(f"  cigarette-years median {en['cig_years'].median():.0f}, range {en['cig_years'].min():.0f}-{en['cig_years'].max():.0f}")
print(f"  pack-years median {en['py'].median():.1f}, range {en['py'].min():.1f}-{en['py'].max():.1f}, IQR {en['py'].quantile(.25):.1f}-{en['py'].quantile(.75):.1f}")
print(f"  >=20 pack-years (>=400 cigarette-years): {int((en['py']>=20).sum())} of {int(en['py'].notna().sum())}")
print(f"  <20 pack-years: {int((en['py']<20).sum())} -> 送样 {sorted(en.loc[en['py']<20,'送样'].astype(int).tolist())}")
print(f"  exactly 20 pack-years: {int((en['py']==20).sum())}")
print(f"\nsmoking controls (n={int(py.notna().sum())}): pack-years median {py.median():.1f}, range {py.min():.1f}-{py.max():.1f}, IQR {py.quantile(.25):.1f}-{py.quantile(.75):.1f}")
print(f"  >=20 pack-years: {int((py>=20).sum())} of {int(py.notna().sum())}")
u=mannwhitneyu(en['py'].dropna(), py.dropna())
print(f"\never-smoking patients vs smoking controls: medians {en['py'].median():.0f} vs {py.median():.0f} pack-years, Mann-Whitney p = {u.pvalue:.3g}")

# ── cell 51 · run_xjnxjtyz664bjm2jzqszeffkqq · failed — kept as far as the statement that failed in the chat, since later cells may use what it set before that; a re-run prints its error and goes on ──
try:
    import pandas as pd, numpy as np
    raw = en[["送样", idx_col, "吸烟史"]].copy(); raw.columns=["送样","index","history"]
    raw["index"]=raw["index"].astype(str).str.strip()
    print("all non-empty smoking-index cells among the 50 patients:")
    nz = raw[~raw["index"].isin(["nan",""])]
    print(f"  {len(nz)} cells")
    import re
    def kind(s):
        if re.fullmatch(r"\d+(?:\.\d+)?", s): return "numeric"
        if re.search(r"[><≥≤]|以上|多于|大于", s): return "censored"
        return "text"
    nz=nz.assign(kind=nz["index"].map(kind))
except Exception:
    __import__("builtins").print("cell 51 failed; going on:", __import__("builtins").ascii(__import__("sys").exc_info()[1]))

# ── cell 52 · run_916xzs8942344j5sbqd7hncrgq · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np, re
raw = en[["送样", idx_col, "吸烟史"]].copy(); raw.columns=["送样","index","history"]
raw["index"]=raw["index"].apply(lambda v: "" if pd.isna(v) else str(v).strip())
nz = raw[raw["index"]!=""].copy()
def kind(s):
    s=str(s)
    if re.fullmatch(r"\d+(?:\.\d+)?", s): return "numeric"
    if re.search(r"[><≥≤]|以上|多于|大于", s): return "censored"
    return "text"
nz["kind"]=nz["index"].map(kind)
print(f"non-empty smoking-index cells: {len(nz)} of 50")
print(nz["kind"].value_counts().to_dict())
print("\nnon-numeric cells:")
print(nz.loc[nz["kind"]!="numeric",["送样","index"]].to_string(index=False))
hist = raw["history"].apply(lambda v: "" if pd.isna(v) else str(v))
never = hist.str.contains("不吸烟|无吸烟|否认吸烟", na=False)
print(f"\never-smokers by 吸烟史 text: {int((~never).sum())}; never-smokers: {int(never.sum())}")
v=pd.to_numeric(nz.loc[nz['kind']=='numeric','index'], errors='coerce')/20
print(f"numeric pack-years: n={len(v)}, <20: {int((v<20).sum())}, ==20: {int((v==20).sum())}, >=20: {int((v>=20).sum())}")
print("  <20 ->", sorted(nz.loc[nz['kind']=='numeric'].assign(py=v).query('py<20')['送样'].astype(int).tolist()))

# ── cell 53 · run_vb3k48a25ymc2be5hry36w3eh4 · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np, re
from scipy.stats import mannwhitneyu
def exact(s):
    s=str(s).strip()
    m=re.fullmatch(r"(\d+(?:\.\d+)?)\s*(?:支年)?", s)
    return float(m.group(1)) if m else np.nan
nz["cig_years"]=nz["index"].map(exact)
ex=nz.dropna(subset=["cig_years"]).copy(); ex["py"]=ex["cig_years"]/20
print(f"patients with an exact cumulative figure: {len(ex)}")
print(f"  pack-years median {ex['py'].median():.0f}, range {ex['py'].min():.1f}-{ex['py'].max():.0f}, IQR {ex['py'].quantile(.25):.0f}-{ex['py'].quantile(.75):.0f}")
print(f"  >=20: {int((ex['py']>=20).sum())}, exactly 20: {int((ex['py']==20).sum())}, <20: {int((ex['py']<20).sum())} -> 送样 {sorted(ex.loc[ex['py']<20,'送样'].astype(int).tolist())}")
py=sm["pack_years"]
print(f"\nsmoking controls with a computable figure: {int(py.notna().sum())} of 25 (序号 33 has cigarettes/day but no duration)")
print(f"  pack-years median {py.median():.0f}, range {py.min():.1f}-{py.max():.0f}, IQR {py.quantile(.25):.0f}-{py.quantile(.75):.0f}")
print(f"  >=20: {int((py>=20).sum())} of {int(py.notna().sum())}")
u=mannwhitneyu(ex['py'], py.dropna())
print(f"\npatients vs smoking controls: {ex['py'].median():.0f} vs {py.median():.0f} pack-years, Mann-Whitney p = {u.pvalue:.2g}")
r=pd.to_numeric(S['FEV1%FVC'],errors='coerce')
print(f"\nFOR THE MANUSCRIPT -- controls: all 50 had spirometry; FEV1/FVC median {r.median():.1f}% (range {r.min():.1f}-{r.max():.1f}), none <70%")
print(f"  smoking stratum median {r[S['组']=='吸烟组'].median():.1f}% (range {r[S['组']=='吸烟组'].min():.1f}-{r[S['组']=='吸烟组'].max():.1f})")
print(f"  never-smoking stratum median {r[S['组']=='不吸烟组'].median():.1f}% (range {r[S['组']=='不吸烟组'].min():.1f}-{r[S['组']=='不吸烟组'].max():.1f})")

# ── cell 54 · run_xsqznnf3bqby3vjfbamzveezd9 · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np, openpyxl
ST1P="/mnt/user-data/uploads/PhIP-seq数据-26.3.17/paper/revision_20261225/Supplementary Table 1 (revised, corrected 20261225).xlsx"
import os
if not os.path.exists(ST1P):
    ST1P="/root/claude-science-work/claude-042486f3/results/Supplementary Table 1 (revised, corrected 20261225).xlsx"
print("using:", ST1P, os.path.exists(ST1P))
wb=openpyxl.load_workbook(ST1P); print("sheets:", wb.sheetnames)
ws=wb[wb.sheetnames[0]]
hdr=[c.value for c in ws[1]]
print("columns:", hdr)
# locate the WBC column and the row for ID 56
idc=hdr.index("ID")+1
wbcc=[i for i,h in enumerate(hdr) if h and "WBC" in str(h)][0]+1
print("WBC column:", hdr[wbcc-1])
for r in range(2, ws.max_row+1):
    if ws.cell(r, idc).value == 56:
        print("row", r, "current WBC:", ws.cell(r, wbcc).value)
        ws.cell(r, wbcc).value = 1.49
        print("  -> set to", ws.cell(r, wbcc).value)
        break
# spirometry columns present?
print("\nspirometry-related columns:", [h for h in hdr if h and ("FEV" in str(h) or "FVC" in str(h) or "pack" in str(h).lower() or "Smok" in str(h))])

# ── cell 55 · run_tesdtm6xn0mdb4ds5yj72z1t4e · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np, openpyxl, re
# map control ID -> ratio and cigarette-years
ratio = dict(zip(S["序号"], pd.to_numeric(S["FEV1%FVC"], errors="coerce")))
cigyr = {}
for _,r in S.iterrows():
    if r["组"]=="吸烟组" and not pd.isna(r["yrs"]) and not pd.isna(r["cpd"]):
        cigyr[int(r["序号"])] = float(r["yrs"]*r["cpd"])
newcol = ws.max_column+1
ws.cell(1,newcol).value = "FEV1/FVC (%) at health check (HCs only)"
sidx = hdr.index("Smoking index (cigarette-years)")+1
filled=0; sfilled=0
for rr in range(2, ws.max_row+1):
    pid_ = ws.cell(rr, idc).value
    if pid_ in ratio:
        ws.cell(rr,newcol).value = round(float(ratio[pid_]),2); filled+=1
        if pid_ in cigyr and ws.cell(rr,sidx).value in (None,"","NA"):
            ws.cell(rr,sidx).value = cigyr[pid_]; sfilled+=1
print(f"control FEV1/FVC written for {filled} rows; control smoking index written for {sfilled} rows")
OUT="/root/claude-science-work/claude-042486f3/results/Supplementary Table 1 (revised, corrected 20261230).xlsx"
wb.save(OUT); print("saved", OUT)

# ---- Supplementary Table 13i ----
P13="/root/claude-science-work/claude-042486f3/results/Supplementary Table 13.xlsx"
w13=openpyxl.load_workbook(P13)
if "13i" in w13.sheetnames: del w13["13i"]
s=w13.create_sheet("13i")
s.append(["Participant ID","Stratum","Current smoker","Smoking duration (years)","Cigarettes per day",
          "Cumulative exposure (pack-years)","Stopped smoking","Year stopped",
          "FVC (L)","FEV1 (L)","FEV1/FVC (%)","PEF (L/min)","Reported conclusion"])
for _,r in S.sort_values("序号").iterrows():
    py = (r["yrs"]*r["cpd"]/20) if (not pd.isna(r["yrs"]) and not pd.isna(r["cpd"])) else None
    s.append([int(r["序号"]), "Smoking" if r["组"]=="吸烟组" else "Never-smoking",
              "Yes" if str(r["是否吸烟"]).strip()=="是" else "No",
              None if pd.isna(r["yrs"]) else r["yrs"], None if pd.isna(r["cpd"]) else r["cpd"],
              None if py is None else round(py,2),
              "Yes" if str(r["是否已经戒烟"]).strip()=="是" else ("No" if str(r["组"])=="吸烟组" else ""),
              None if pd.isna(r["quit_yr"]) else int(r["quit_yr"]),
              r["FVC"], r["FEV1"], r["FEV1%FVC"], r["PEF"], "Normal ventilatory function"])
s.append([])
for line in [
 "Source: 健康对照组问卷----肺功能.xlsx, supplied by Linfen Central Hospital on 29 December 2026.",
 "Spirometry was performed at the health check in all 50 controls; the reported conclusion was normal ventilatory function in every case.",
 "FEV1/FVC exceeded 70% in all 50 (median 82.07, range 76.07 to 97.29). Smoking stratum median 80.32 (76.07 to 90.16); never-smoking stratum median 85.90 (78.62 to 97.29).",
 "The reported FEV1/FVC agreed with FEV1 divided by FVC in all 50 records to within one percentage point.",
 "Cumulative exposure could be computed for 24 of the 25 smoking controls; participant 33 has cigarettes per day but no recorded duration.",
 "Values are as supplied; no bronchodilator was administered, so these are not post-bronchodilator measurements."]:
    s.append([line])
c=w13["Contents"]; c.append(["13i","Spirometry and smoking questionnaire of the 50 healthy controls (source: hospital file of 29 Dec 2026)"])
w13.save(P13)
print("sheets now:", openpyxl.load_workbook(P13).sheetnames)

# ── cell 56 · run_7rjsmts6kg5pnzq7arkb1ant07 · failed — kept as far as the statement that failed in the chat, since later cells may use what it set before that; a re-run prints its error and goes on ──
try:
    import pandas as pd, numpy as np, openpyxl
    OUT="/root/claude-science-work/claude-042486f3/results/Supplementary Table 1 (revised, corrected 20261230).xlsx"
    d=pd.read_excel(OUT)
    print("ID 56 WBC now:", d.loc[d["ID"]==56,"WBC (3.5-9.5×10^9 L)"].tolist())
    sc="Smoking index (cigarette-years)"
    print("\ncontrol rows, smoking index values (first 12):")
    print(d[d["ID"]>=26][d["ID"]<=50][["ID","Smoking status",sc]].head(12).to_string(index=False))
except Exception:
    __import__("builtins").print("cell 56 failed; going on:", __import__("builtins").ascii(__import__("sys").exc_info()[1]))

# ── cell 57 · run_hr4js87ba47aq1mzee6yj28zny · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np, openpyxl
d=pd.read_excel(OUT)
d["idn"]=pd.to_numeric(d["ID"], errors="coerce")
sc="Smoking index (cigarette-years)"
ctr=d[d["idn"].between(26,50)|d["idn"].between(76,100)]
print("control rows:", len(ctr))
print(ctr[["idn","Smoking status",sc,"FEV1/FVC (%) at health check (HCs only)"]].head(8).to_string(index=False))
print("\nunique smoking-index values among controls:", ctr[sc].astype(str).unique()[:12])
# fill them with openpyxl, overwriting whatever placeholder is there
wb2=openpyxl.load_workbook(OUT); ws2=wb2[wb2.sheetnames[0]]
hdr2=[c.value for c in ws2[1]]; idc2=hdr2.index("ID")+1; sidx2=hdr2.index(sc)+1
n=0
for rr in range(2, ws2.max_row+1):
    v=ws2.cell(rr,idc2).value
    if isinstance(v,(int,float)) and int(v) in cigyr:
        ws2.cell(rr,sidx2).value=cigyr[int(v)]; n+=1
wb2.save(OUT)
print(f"\ncontrol smoking index written for {n} rows (the 24 smoking controls with a computable figure)")
chk=pd.read_excel(OUT); chk["idn"]=pd.to_numeric(chk["ID"],errors="coerce")
print(chk[chk["idn"].isin([26,33,78,88])][["idn","Smoking status",sc,"FEV1/FVC (%) at health check (HCs only)"]].to_string(index=False))

# ── cell 58 · run_0kza7z6fpp2q6aegg3ckm2bmg9 · succeeded ────────────────────────────────────────────
import pandas as pd, numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.impute import SimpleImputer
from sklearn.metrics import roc_auc_score
d=pd.read_excel(OUT); d["idn"]=pd.to_numeric(d["ID"],errors="coerce")
d=d[d["idn"].notna()].copy(); d["idn"]=d["idn"].astype(int)
labs=['TBil (3.4/20.5 μmol/L)','Urea (3.1/9.5 mmol/L)','TG (0-1.7 mmol/L)','ALT (9-50 U/L)','Glu (3.9-6.1 mmol/L)',
 'Cr (57-97 μmol/L)','AST (15-40 U/L)','TC (0-5.18 mmol/L)','WBC (3.5-9.5×10^9 L)',
 'RBC (female 3.8-5.1×10^12 L\nmale 4.3-5.8×10^12 L) ','MCV (82-100 fL)','MCH (27-34 pg)','MCHC (316-354 g/L)',
 'HCT (female 35-45%\nmale 40-50%) ','Hb (female 115-150 g/L\nmale 130-175 g/L) ','PLT (125-350×10^9 L)',
 'Mon% (3-10%)','Mon# (0.1-0.6×10^9 L)','RDW (39-53.9 fL)','RDW-CV (11.9-14.5%) ','Lym% (20-50%)','Lym# (1.1-3.2×10^9 L)',
 'MPV (6.8-13.5 fL)','BASO% (0-1%)','BASO# (0-0.06×10^9 L)','EOS% (0.4-8.0%)','EOS# (0.02-0.52×10^9 L)',
 'PDW (10-18 fL)','PCT (0.11-0.28%)','Neu% (40-75%)','Neu# (1.8-6.3×10^9 L)','P-LCR (19.1-47%)']
labs=[c for c in labs if c in d.columns]
print("clinical indices used:", len(labs))
X=d[labs].apply(pd.to_numeric, errors="coerce").to_numpy(float)
y=d["idn"].isin(list(range(1,26))+list(range(51,76))).astype(int).to_numpy()
plate=np.where(d["idn"]<=50, 1, 2)
wcol=labs.index('WBC (3.5-9.5×10^9 L)'); row56=int(np.where(d["idn"].to_numpy()==56)[0][0])
print("ID 56 WBC in the table:", X[row56,wcol])

def cross_plate(Xm, C):
    out={}
    for tr,te in ((1,2),(2,1)):
        m=make_pipeline(SimpleImputer(strategy="median"), StandardScaler(),
                        LogisticRegression(penalty="l1", solver="liblinear", C=C, max_iter=5000))
        m.fit(Xm[plate==tr], y[plate==tr])
        out[f"train{tr}->test{te}"]=roc_auc_score(y[plate==te], m.predict_proba(Xm[plate==te])[:,1])
    return out
Xold=X.copy(); Xold[row56,wcol]=2.06
print("\nWBC 2.06 (old) vs 1.49 (corrected), cross-plate AUC of the 32 clinical indices:")
for C in (0.1,0.5,1.0):
    a=cross_plate(Xold,C); b=cross_plate(X,C)
    print(f"  C={C}:  old {a['train1->test2']:.4f} / {a['train2->test1']:.4f}   corrected {b['train1->test2']:.4f} / {b['train2->test1']:.4f}   max |delta| = {max(abs(a[k]-b[k]) for k in a):.5f}")

