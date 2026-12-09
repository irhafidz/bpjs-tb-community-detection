"""01 - Load the five claim tables, cache them, and profile them (paper Table I + Data paragraph).

Run:  %run 01_load_and_profile.py      (first run ~30-60 s; it also builds the cache for 02-07)
Out:  results/T1_tables.csv, tables/T1_tables.tex, results/cohort_profile.csv
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd
from common import C, has, load_tables, save_csv, save_tex, show

T = load_tables(harmonise=True, rebuild=True)
load_tables(harmonise=False, rebuild=True)          # 'before harmonisation' copy, used by 03
m, f, h, s, nc = T["member"], T["fktp"], T["fkrtl"], T["secdx"], T["noncap"]


def rng(x):
    x = x.dropna()
    return f"{x.min():%Y-%m-%d} to {x.max():%Y-%m-%d}" if len(x) else "-"


nc_date = pd.to_datetime(nc["PNK03"], errors="coerce") if "PNK03" in nc else pd.Series(pd.NaT, index=nc.index)
sec_members = s[C["sec_visit"]].map(h.set_index(C["fkrtl_id"])[C["member_id"]]).nunique()
t1 = pd.DataFrame([
    ["Membership (Kepesertaan)", "member", "PSTV01", len(m), m[C["member_id"]].nunique(), "snapshot"],
    ["FKTP capitation", "clinic visit", "FKP02", len(f), f[C["member_id"]].nunique(), rng(f.visit_date)],
    ["FKTP non-capitation", "service line", "PNK02+PNK16", len(nc), nc[C["member_id"]].nunique(), rng(nc_date)],
    ["FKRTL", "hospital visit", "FKL02", len(h), h[C["member_id"]].nunique(), rng(h.dis_date) + " (discharge)"],
    ["Secondary diagnoses", "visit x code", "FKL02+FKL24", len(s), sec_members, "via FKL02"],
], columns=["Table", "Grain", "Key", "Rows", "Members", "Period"])
t1["Members"] = t1["Members"].astype(int)
print("\nTable I. Claim tables")
show(t1)
save_csv(t1, "T1_tables")
save_tex(t1, "T1_tables", "BPJS Kesehatan TB sample: source tables and keys")

# visits per calendar year (all years in the files)
yr = pd.concat([f.visit_date.dt.year.value_counts().rename("FKTP clinic visits (FKP03)"),
                h.adm_date.dt.year.value_counts().rename("FKRTL admissions (FKL03)"),
                h.dis_date.dt.year.value_counts().rename("FKRTL discharges (FKL04)")], axis=1).fillna(0).astype(int).sort_index()
yr.index = yr.index.astype("Int64").rename("year")
print("\nVisits per year"); print(yr.to_string())
save_csv(yr.reset_index(), "T1b_visits_per_year")

# one-paragraph cohort profile for Section III (Data)
birth = pd.to_datetime(m[C["birth"]], errors="coerce") if has(m, "birth") else pd.Series(pd.NaT, index=m.index)
last_year = int(pd.concat([f.visit_date, h.dis_date]).dt.year.max())      # reference date = 1 July of the last year in the data
age = (pd.Timestamp(year=last_year, month=7, day=1) - birth).dt.days / 365.25
data_end = pd.concat([f.visit_date, h.dis_date]).max()
age = age.where((birth <= data_end) & (age <= 110)).clip(lower=0)   # infants born after 1 July count as age 0
seg = m[C["segment_snap"]].fillna("") if has(m, "segment_snap") else pd.Series("", index=m.index)
prof = pd.Series({
    "members": len(m),
    "members with any clinic or hospital visit": len(set(f[C["member_id"]]) | set(h[C["member_id"]])),
    "male (%)": round(100 * m[C["sex"]].eq("LAKI-LAKI").mean(), 1) if has(m, "sex") else np.nan,
    "female (%)": round(100 * m[C["sex"]].eq("PEREMPUAN").mean(), 1) if has(m, "sex") else np.nan,
    "sex missing/other (n)": int((~m[C["sex"]].isin(["LAKI-LAKI", "PEREMPUAN"])).sum()) if has(m, "sex") else np.nan,
    f"median age 1 Jul {last_year}": round(age.median(), 1),
    "subsidised PBI (%)": round(100 * seg.str.startswith("PBI").mean(), 1),
    "clinic visits with TB code A15-A19 (%)": round(100 * f.dx3.isin(("A15", "A16", "A17", "A18", "A19")).mean(), 1),
    "hospital visits with Z-code primary dx (%)": round(100 * h.dx3.str.startswith("Z", na=False).mean(), 1),
    "hospital visits with Z09 primary dx (%)": round(100 * h.dx3.eq("Z09").mean(), 1),
})
print("\nCohort profile"); print(prof.to_string())
save_csv(prof.rename("value").to_frame(), "cohort_profile", index=True)