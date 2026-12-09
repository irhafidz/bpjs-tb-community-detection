# net_10_sensitivity  --  Colab cells. Run after net_01 and net_09 (needs net_09 outputs for the figure).
# Same loading pattern as net_09. Every number is computed here; nothing is typed in.

# ===================== CELL 1: setup (same as net_09) =====================
# from google.colab import drive
# drive.mount('/content/drive')
# %cd /content/drive/MyDrive/2025_doktor_ITS/COLAB/PAPER 1 IEEE SNA/bpjs-tb-graph/pipeline
# %pip install -q python-igraph

import os, time, itertools
import numpy as np, pandas as pd, igraph as ig
from net_common import Config, default_out_dir, seeded

NET, SEED = "R1R2_weighted", 42
W_CLINIC, W_HH = 0.5, 1.0
cfg = Config()
RES = default_out_dir()
OUT = f"{RES}/robustness"; os.makedirs(OUT, exist_ok=True)
dt = {"PSTV01": str, "PSTV02": str, "src": str, "dst": str, "key": str, "district": str, "icd3": str}

def leiden(g, seed=SEED):
    seeded(seed); return g.community_leiden(objective_function="modularity", weights="weight", n_iterations=-1).membership
def louvain(g, seed=SEED):
    seeded(seed); return g.community_multilevel(weights="weight").membership
def infomap(g, seed=SEED):
    seeded(seed); return g.community_infomap(edge_weights="weight", trials=10).membership
ALGOS = {"Leiden": leiden, "Louvain": louvain, "Infomap": infomap}
def ari(a, b): return ig.compare_communities(list(a), list(b), "adjusted_rand")

edges = pd.read_csv(f"{RES}/networks/{NET}_edges.csv", dtype=dt)
keys = pd.read_csv(f"{RES}/networks/R2_patient_keys.csv", dtype=dt)
g = ig.Graph.DataFrame(edges[["src", "dst", "weight"]], directed=False, use_vids=False)
names = g.vs["name"]; nameset = set(names)
print(f"main: {g.vcount():,} patients, {g.ecount():,} edges")

# ===================== CELL 2: rebuild R2 from (district, ICD) and check it reproduces the main network =====================
kp = keys.drop_duplicates(["PSTV01", "district", "icd3"])
kp = kp[kp["PSTV01"].isin(nameset)].copy()
pair = lambda a, b: (a, b) if a < b else (b, a)

def clinic_pairs(df, label_col):
    out = set()
    for _, mem in df.groupby(["district", label_col])["PSTV01"]:
        mem = sorted(set(mem))
        if len(mem) > 1:
            out.update(itertools.combinations(mem, 2))
    return out

hh_pairs = {pair(a, b) for a, b in edges.loc[edges["relation"].str.contains("household"), ["src", "dst"]].itertuples(index=False)}
cl_main = {pair(a, b) for a, b in edges.loc[edges["relation"].str.contains("clinic"), ["src", "dst"]].itertuples(index=False)}

kp["icd_exact"] = kp["icd3"]
rebuilt = clinic_pairs(kp, "icd_exact")
print("CHECK clinic pairs rebuilt from (district, ICD-3):", f"{len(rebuilt):,}", "| in main network:", f"{len(cl_main):,}",
      "| identical:", rebuilt == cl_main)
# If 'identical' is False, STOP and send me this output: the key definition in net_01 differs from district + icd3.

# ===================== CELL 3: variant network, TB block A15-A19 merged =====================
kp["icd_block"] = kp["icd3"].where(~kp["icd3"].isin(["A15", "A16", "A17", "A18", "A19"]), "A15-A19")
block = clinic_pairs(kp, "icd_block")

def graph_from(hh, cl):
    allp = hh | cl
    df = pd.DataFrame([(a, b, W_HH * ((a, b) in hh) + W_CLINIC * ((a, b) in cl)) for a, b in allp], columns=["src", "dst", "weight"])
    return ig.Graph.DataFrame(df, directed=False, vertices=pd.DataFrame({"name": names}), use_vids=False)

gb = graph_from(hh_pairs, block)
print(f"ICD block variant: {gb.ecount():,} edges (main {g.ecount():,}); clinic pairs {len(block):,} vs {len(cl_main):,}")

# ===================== CELL 4: algorithms on both networks =====================
def aligned(h, m):  # membership in the order of `names`
    s = dict(zip(h.vs["name"], m)); return [s[n] for n in names]

part, rows = {}, []
for net, h in (("main (exact ICD-3)", g), ("TB block A15-A19 merged", gb)):
    for a, f in ALGOS.items():
        t0 = time.time(); m = f(h); dt_s = time.time() - t0
        part[(net, a)] = aligned(h, m)
        rows.append({"network": net, "algorithm": a, "edges": h.ecount(), "communities": len(set(m)),
                     "largest": int(pd.Series(m).value_counts().iloc[0]),
                     "Q": round(h.modularity(m, weights="weight"), 3), "seconds": round(dt_s, 1)})
res = pd.DataFrame(rows)
ref = part[("main (exact ICD-3)", "Leiden")]
res["ARI vs Leiden on main"] = [round(ari(part[(r.network, r.algorithm)], ref), 3) for r in res.itertuples()]
res.to_csv(f"{OUT}/sensitivity_infomap_icdblock.csv", index=False)
res

# ===================== CELL 5: figure (LNCS width, 300 dpi, markers + labels, readable without colour) =====================
import matplotlib.pyplot as plt
ws = pd.read_csv(f"{OUT}/weight_sensitivity.csv")
bs = pd.read_csv(f"{OUT}/community_vs_key_blocks_summary.csv").set_index("algorithm").loc["Leiden"]
W = ws[ws.algorithm == "Leiden"].set_index("clinic_weight")["ARI vs main (0.5)"]
R = res.set_index(["network", "algorithm"])["ARI vs Leiden on main"]

items = [
    ("Other algorithm", "Infomap", R[("main (exact ICD-3)", "Infomap")], "o"),
    ("Other R2 weight (Leiden)", "0.25", W[0.25], "s"),
    ("Other R2 weight (Leiden)", "1.0", W[1.0], "s"),
    ("Other R2 weight (Leiden)", "2.0", W[2.0], "s"),
    ("Other R2 definition", "TB block A15-A19 (Leiden)", R[("TB block A15-A19 merged", "Leiden")], "^"),
    ("Other R2 definition", "TB block A15-A19 (Infomap)", R[("TB block A15-A19 merged", "Infomap")], "^"),
    ("External partition (Leiden)", "main visit district", float(bs["ARI vs main visit district"]), "D"),
    ("External partition (Leiden)", "connected components", float(bs["ARI vs connected components"]), "D"),
]
plt.rcParams.update({"font.size": 8, "font.family": "serif", "axes.linewidth": 0.6})
fig, ax = plt.subplots(figsize=(4.8, 3.1))
y, yt, yl, last = 0, [], [], None
for grp, lab, v, mk in items:
    if grp != last:
        if last is not None: y += 0.6
        ax.text(0.0, y - 0.55, grp, fontsize=7.5, fontweight="bold", va="center", transform=ax.get_yaxis_transform())
        y += 0.2; last = grp
    ax.plot(v, y, mk, ms=6, mfc="black" if mk in "oD" else "white", mec="black", mew=1)
    ax.text(v + 0.025 if v < 0.9 else v - 0.025, y, f"{v:.3f}", va="center", ha="left" if v < 0.9 else "right", fontsize=7)
    yt.append(y); yl.append(lab); y += 1
ax.set_yticks(yt); ax.set_yticklabels(yl); ax.invert_yaxis()
ax.set_xlim(0, 1.02); ax.set_xlabel("ARI against the main Leiden partition")
ax.axvline(1, color="0.7", lw=0.6, ls=":")
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
os.makedirs("figs", exist_ok=True)
fig.savefig("figs/fig6_ari_construction_vs_algorithm.png", dpi=300, bbox_inches="tight")
fig.savefig("figs/fig6_ari_construction_vs_algorithm.pdf", bbox_inches="tight")
plt.show()