"""Extract read-only plotting caches for Fig. 1b and Fig. S1c from processed screens.

Run from the repository root:
    pixi run python paper/figures/scripts/00_extract_cache.py
"""
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parents[1] / "data_cache"
OUT.mkdir(parents=True, exist_ok=True)
PROG, PAIR = "e2f_targets", ("SNAI1", "ZBTB10")

A = ad.read_h5ad(ROOT / "data/processed/norman_four_arm.h5ad", backed="r")
t = A.obs.targets.astype(str).values
names = [str(x) for x in A.uns["program_names"]]
j = names.index(PROG)
arms = {"NT": "NT", PAIR[0]: "A", PAIR[1]: "B", f"{PAIR[0]}+{PAIR[1]}": "AB"}
rows = []
for target, lab in arms.items():
    score = np.asarray(A.obsm["programs"][t == target, j], dtype=float)
    rows.append(pd.DataFrame({"arm": lab, "arm_label": target, "score": score}))
df = pd.concat(rows, ignore_index=True)
df.to_csv(OUT / "fig1c_norman_case_cells.tsv", sep="\t", index=False, float_format="%.6g")

sd = df.groupby("arm").score.std(ddof=1)
v = df.groupby("arm").score.var(ddof=1)
i_obs = np.log(v["AB"]) - np.log(v["A"]) - np.log(v["B"]) + np.log(v["NT"])
tab = pd.read_csv(ROOT / "results/tables/dispersion_calibrated_norman.tsv", sep="\t")
ref = tab[(tab.pair_id == f"{PAIR[0]}+{PAIR[1]}") & (tab.program == PROG)].V_raw.iloc[0]
assert abs(i_obs - ref) < 1e-12, (i_obs, ref)

rep = pd.read_csv(ROOT / "results/tables/replogle_calibrated_B199999.tsv", sep="\t")
bh = rep[rep.q_BH <= 0.05].copy()
bh["anchor"] = np.where(bh.construct.str.contains("sgFDPSb"), "sgFDPSb",
               np.where(bh.construct.str.contains("sgFDPSa"), "sgFDPSa", "other"))
bh["partner"] = bh.construct.str.replace(r"sg(FDPS[ab])_?", "", regex=True)
bh[["construct", "program", "V_raw", "M", "q_BH", "q_BY", "anchor"]].to_csv(
    OUT / "fig2f_replogle_bh_pairs.tsv", sep="\t", index=False, float_format="%.6g")

rep_a = ad.read_h5ad(ROOT / "data/processed/replogle_four_arm.h5ad", backed="r")
rep_names = [str(x) for x in rep_a.uns["program_names"]]
pd.DataFrame({"program_index": list(range(len(rep_names))), "program_name": rep_names}).to_csv(
    OUT / "replogle_program_map.tsv", sep="\t", index=False)

print(f"fig1b cache: {len(df)} cells, I_V={i_obs:.6f} (table {ref:.6f}), SD " +
      " ".join(f"{k}={sd[k]:.3f}" for k in ("NT", "A", "B", "AB")))
print(f"figS1c cache: {len(bh)} BH records, anchor counts {bh.anchor.value_counts().to_dict()}")
