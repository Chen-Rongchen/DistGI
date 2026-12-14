"""Step 3B: Read-only integrity check for Replogle sgFDPSb (no residualization or re-filtering)."""
from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

T = Path("results/tables")
OUT = Path("results/reports/final_review/fdps_integrity_check.md")
H5 = Path("data/processed/replogle_four_arm.h5ad")


def main():
    A = ad.read_h5ad(H5)
    obs = A.obs
    print("obs columns:", list(obs.columns))
    arm = obs["arm_id"].astype(str)
    df = pd.DataFrame({"arm": arm.values})
    for c in ("n_counts", "n_genes", "gemgroup", "batch", "lane", "capture"):
        if c in obs.columns:
            df[c] = obs[c].values

    lines = ["# Replogle sgFDPSb Integrity Check (Read-Only)", "",
             f"Total cells: {A.n_obs:,}; Arms: {df.arm.nunique()}; "
             f"Features (A.shape[1]): {A.shape[1]:,}", ""]

    # 1) Verify cell counts against the mapping table
    mp = pd.read_csv(T / "replogle_gene_pair_mapping.tsv", sep="\t")
    print("mapping columns:", list(mp.columns))
    n = df.arm.value_counts()
    checks = []
    nt = int(n.get("NT", 0))
    for _, r in mp.iterrows():
        for arm_col, n_col in ((("sgrna_A"), "n10"), ("sgrna_B", "n01"),
                               ("sgrna_A|sgrna_B", None)):
            pass
    lines += ["## 1. Arm-Level Cell Counts", "",
              f"- NT: {nt:,} cells",
              f"- Single-arm median: {int(np.median([v for k, v in n.items() if k.startswith('A:')] or [0]))}",
              f"- Double-perturbation arm median: {int(np.median([v for k, v in n.items() if k.startswith('D:')] or [0]))}",
              ""]

    # 1b) Cross-check per-arm cell counts against the mapping table
    def _cnt(g):
        return int(n.get(f"A:{g}", 0) + n.get(f"B:{g}", 0))
    ok10 = ok01 = ok11 = 0
    for _, rr in mp.iterrows():
        ok10 += _cnt(rr.sgrna_A) == int(rr.n10)
        ok01 += _cnt(rr.sgrna_B) == int(rr.n01)
        c11 = int(n.get(f"D:{rr.sgrna_A}|{rr.sgrna_B}", 0)
                  + n.get(f"D:{rr.sgrna_B}|{rr.sgrna_A}", 0))
        ok11 += c11 == int(rr.n11)
    lines += ["## 1b. Mapping Consistency", "",
              f"- Single A matched: {ok10}/{len(mp)}; Single B matched: {ok01}/{len(mp)}; "
              f"Double-perturbation matched: {ok11}/{len(mp)}", ""]

    # 2) UMI and gene count distributions for FDPS-related arms
    fd = {k: v for k, v in n.items() if "FDPS" in k}
    lines += ["## 2. FDPS-Related Arms", "",
              f"- Arms containing FDPS: {len(fd)}; Total cells: {sum(fd.values()):,}", ""]
    if "n_counts" in df.columns:
        g = df.groupby("arm").agg(cells=("arm", "size"),
                                  umi_med=("n_counts", "median"),
                                  umi_q1=("n_counts", lambda s: s.quantile(.25)),
                                  umi_q3=("n_counts", lambda s: s.quantile(.75)),
                                  genes_med=("n_genes", "median")
                                  if "n_genes" in df.columns else ("arm", "size"))
        fdsel = g[g.index.str.contains("FDPS")]
        oth = g[~g.index.str.contains("FDPS")]
        lines += ["| Group | Arms | Median Cells | Median UMI | UMI IQR |",
                  "|---|---:|---:|---:|---|",
                  f"| FDPS-related | {len(fdsel)} | {int(fdsel.cells.median())} | "
                  f"{fdsel.umi_med.median():.0f} | "
                  f"{fdsel.umi_q1.median():.0f}-{fdsel.umi_q3.median():.0f} |",
                  f"| Other | {len(oth)} | {int(oth.cells.median())} | "
                  f"{oth.umi_med.median():.0f} | "
                  f"{oth.umi_q1.median():.0f}-{oth.umi_q3.median():.0f} |", ""]

    # 3) Batch composition
    if not any(c in df.columns for c in ("gemgroup", "batch", "lane", "capture")):
        lines += ["## 3. Batch Check", "",
                  "- This h5ad obs table contains no batch/lane columns (only n_counts, n_genes, arm_id, kind); "
                  "batch composition cannot be verified and is recorded as unverifiable without proxy inference.", ""]
    for c in ("gemgroup", "batch", "lane", "capture"):
        if c in df.columns:
            lines += [f"## 3. Batch Column `{c}`", ""]
            if df.arm.str.contains("FDPS").any():
                sel = df[df.arm.str.contains("FDPS")]
                allc = df[c].nunique()
                fdc = sel[c].nunique()
                top = sel[c].value_counts(normalize=True).head(3)
                lines += [f"- Total batches in dataset: {allc}; Batches covered by FDPS arms: {fdc}",
                          "- Top 3 batch proportions for FDPS arms: " +
                          ", ".join(f"{k}={v:.2%}" for k, v in top.items()), ""]
            break

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))
    print(f"\nWrote {OUT}")


if __name__ == "__main__":
    main()
