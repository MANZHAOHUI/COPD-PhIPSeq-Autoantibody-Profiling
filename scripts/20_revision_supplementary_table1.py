# -*- coding: utf-8 -*-
"""20_revision_supplementary_table1.py
Adds six columns to Supplementary Table 1 (Reviewer 1 comment 2, Reviewer 2 minor comment 7):
smoking status, acute exacerbation at index admission, smoking index, PhIP-Seq plate,
post-bronchodilator FEV1/FVC and FEV1 (% predicted). Existing cells are not modified.

Run from the repository root:  python scripts/20_revision_supplementary_table1.py
Inputs : data/raw/Supplementary Table 1 (original).xlsx, data/derived/participants.csv (script 10)
Output : data/derived/Supplementary Table 1 (revised).xlsx
         (individual-level table: it accompanies the manuscript and is not part of the code repository)
"""
import copy, csv, os, re
import openpyxl
from openpyxl.utils import get_column_letter

SRC = os.path.join("data", "raw", "Supplementary Table 1 (original).xlsx")
PART = os.path.join("data", "derived", "participants.csv")
OUT = os.path.join("data", "derived", "Supplementary Table 1 (revised).xlsx")
for f in (SRC, PART):
    if not os.path.exists(f):
        raise FileNotFoundError(f)
os.makedirs(os.path.join("data", "derived"), exist_ok=True)

part = {r["SampleID"]: r for r in csv.DictReader(open(PART, encoding="utf-8"))}
wb = openpyxl.load_workbook(SRC)
ws = wb.active
n0 = ws.max_column
assert n0 == 37 and ws.cell(1, 1).value == "ID"
new_headers = ["Smoking status", "Acute exacerbation at index admission", "Smoking index (cigarette-years)", "PhIP-Seq plate",
               "Post-bronchodilator FEV1/FVC", "FEV1 (% predicted)"]


def smoking_index(p):
    if p["Group"] != "COPD":
        return "/"
    if p["Smoking"] == "0":
        return "0"
    v = re.sub(r"\s", "", p["Smoking_index_recorded"]).replace("支年", "")   # drop the unit ("cigarette-years")
    return v if re.fullmatch(r">?[0-9.]+", v) else "not recorded"


def num(v):
    return None if v in ("", "NA") else float(v)


for j, h in enumerate(new_headers, start=n0 + 1):
    c = ws.cell(1, j, h)
    c._style = copy.copy(ws.cell(1, n0)._style)
    ws.column_dimensions[get_column_letter(j)].width = 16
n_rows = 0
for r in range(2, ws.max_row + 1):
    sid = ws.cell(r, 1).value
    if sid is None or str(sid) not in part:
        continue
    p = part[str(sid)]
    copd = p["Group"] == "COPD"
    assert (ws.cell(r, 4).value == "COPD") == copd and int(ws.cell(r, 3).value) == int(float(p["Age"]))
    fev = num(p["FEV1_pct_pred"])
    values = ["Ever-smoker" if p["Smoking"] == "1" else "Never-smoker",
              ("Yes" if p["AECOPD"] == "1" else "No") if copd else "/",
              smoking_index(p), int(p["Plate"]),
              num(p["FEV1_FVC"]) if copd else "/",
              (fev if fev is not None else "NR") if copd else "/"]
    for j, v in enumerate(values, start=n0 + 1):
        c = ws.cell(r, j, v)
        c._style = copy.copy(ws.cell(r, n0)._style)
    n_rows += 1
assert n_rows == 100

# footnote (merged cell in column A below the data)
fr = [r for r in range(102, ws.max_row + 1) if isinstance(ws.cell(r, 1).value, str) and ws.cell(r, 1).value.startswith("Footnotes")]
assert len(fr) == 1
fr = fr[0]
ws.cell(fr, 1).value = ws.cell(fr, 1).value.rstrip() + (
    "\nAdded in revision: Smoking status (ever-/never-smoker); Acute exacerbation at index admission (COPD only); "
    "Smoking index, cigarettes per day × years of smoking (400 cigarette-years = 20 pack-years; recorded for COPD patients only); "
    "PhIP-Seq plate, 96-well plate on which the sample was processed (1 or 2); post-bronchodilator FEV1/FVC and FEV1 (% predicted) as documented in the medical records. "
    "GOLD Grade is the grade documented in the medical record. NR, not retrievable; /, not applicable or not recorded.")
for rng in list(ws.merged_cells.ranges):
    if rng.min_row == fr:
        ws.unmerge_cells(str(rng))
ws.merge_cells(start_row=fr, start_column=1, end_row=fr, end_column=n0 + len(new_headers))
ws.row_dimensions[fr].height = (ws.row_dimensions[fr].height or 300) + 45
wb.save(OUT)
print("written:", OUT)
