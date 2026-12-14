"""Reproducibility verification for frozen DistGI summary tables, Source Data, and core math."""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TBL = ROOT / "results/tables"
SD = ROOT / "paper/source_data"
CACHE = ROOT / "paper/figures/data_cache"

sys.path.insert(0, str(ROOT / "scripts"))
import calib_core as cc  # noqa: E402

checks: list[tuple[str, bool, str]] = []


def check(name: str, ok: bool, detail: str = "") -> None:
    checks.append((name, bool(ok), detail))


def main() -> int:
    # 1. Calibrated discovery counts across three screens (15,450 total tests)
    norman = pd.read_csv(TBL / "dispersion_calibrated_norman.tsv", sep="\t")
    wessels = pd.read_csv(TBL / "dispersion_calibrated_wessels.tsv", sep="\t")
    replogle = pd.read_csv(TBL / "replogle_calibrated_B199999.tsv", sep="\t")

    check("Norman test count == 6550", len(norman) == 6550, str(len(norman)))
    check("Wessels test count == 7100", len(wessels) == 7100, str(len(wessels)))
    check("Replogle test count == 1800", len(replogle) == 1800, str(len(replogle)))

    n_bh = norman[norman.q_BH <= 0.05]
    check("Norman BH == 591", len(n_bh) == 591, str(len(n_bh)))
    check("Norman BY == 268", int((norman.q_BY <= 0.05).sum()) == 268)
    check("Norman BH negative == 432", int((n_bh.V_raw < 0).sum()) == 432)
    check("Norman BH positive == 159", int((n_bh.V_raw > 0).sum()) == 159)
    check("Norman BH |M|<=0.20 == 144", int((n_bh.M.abs() <= 0.20).sum()) == 144)
    check("Norman BH |M|<=0.20 & BY == 39", int(((n_bh.M.abs() <= 0.20) & (n_bh.q_BY <= 0.05)).sum()) == 39)

    r_bh = replogle[replogle.q_BH <= 0.05]
    check("Replogle BH == 72", len(r_bh) == 72, str(len(r_bh)))
    check("Replogle BY == 7", int((replogle.q_BY <= 0.05).sum()) == 7)
    check("Replogle FDPS BH == 69", int(r_bh.construct.str.contains("sgFDPS").sum()) == 69)

    check("Wessels BH == 0", int((wessels.q_BH <= 0.05).sum()) == 0)
    check("Wessels min q_BH == 0.1242", abs(float(wessels.q_BH.min()) - 0.1242) < 1e-4, f"{wessels.q_BH.min():.6f}")

    # 2. Calibration summaries (matched nulls + 1:10 Norman-ratio stress test)
    cm = pd.read_csv(TBL / "calibration_matched_summary.tsv", sep="\t")
    cm_n05 = float(cm[(cm.dataset == "norman") & (cm.alpha == 0.05)].fpr.iloc[0])
    cm_r05 = float(cm[(cm.dataset == "replogle") & (cm.alpha == 0.05)].fpr.iloc[0])
    check("Norman matched FPR@0.05 == 0.060", abs(cm_n05 - 0.060) < 1e-6, f"{cm_n05:.4f}")
    check("Replogle matched FPR@0.05 == 0.0475", abs(cm_r05 - 0.0475) < 1e-6, f"{cm_r05:.4f}")

    nr = pd.read_csv(TBL / "_stage2/calibration_study_norman_ratio.tsv", sep="\t")
    nr_t6 = float(nr[(nr.dist == "t6") & (nr.alpha == 0.05)].fpr.iloc[0])
    nr_ln = float(nr[(nr.dist == "lognorm") & (nr.alpha == 0.05)].fpr.iloc[0])
    check("Norman-ratio stress t6 FPR@0.05 == 0.0975", abs(nr_t6 - 0.0975) < 1e-6, f"{nr_t6:.4f}")
    check("Norman-ratio stress lognorm FPR@0.05 == 0.1400", abs(nr_ln - 0.1400) < 1e-6, f"{nr_ln:.4f}")

    # 3. Norman depth sensitivity (584 -> 240 -> 109; 214 and 96 retained)
    dep_cal = pd.read_csv(TBL / "norman_depth_sensitivity_calibrated.tsv", sep="\t")
    dep = pd.read_csv(TBL / "norman_depth_sensitivity_summary.tsv", sep="\t").set_index("condition")
    n_orig_common = int((dep_cal["qBH_orig_full"] <= 0.05).sum())
    check("Depth BH counts == 584/240/109",
          [n_orig_common, int(dep.loc["sub", "BH"]), int(dep.loc["thin", "BH"])] == [584, 240, 109])
    check("Depth retained counts == 214/96",
          [int(dep.loc["sub", "BH_retained"]), int(dep.loc["thin", "BH_retained"])] == [214, 96])

    # 4. Shared-error conditional null and paired sample splitting
    q6 = pd.read_csv(TBL / "q6_null_shared.tsv", sep="\t", keep_default_na=False)
    for ds, col, want_null, want_diff in [
        ("wessels", "narrow_frac", 0.783, -0.391),
        ("wessels", "wide_frac", 0.742, -0.388),
        ("norman", "narrow_frac", 0.667, -0.200),
        ("norman", "wide_frac", 0.564, -0.072),
    ]:
        null_med = float(q6[(q6.dataset == ds) & (q6.scheme == "null")][col].median())
        c_df = q6[(q6.dataset == ds) & (q6.scheme == "half_coupled")].set_index("rep")[col]
        d_df = q6[(q6.dataset == ds) & (q6.scheme == "half_decoupled")].set_index("rep")[col]
        pair_med = float((d_df - c_df).median())
        check(f"{ds} {col} null median ~ {want_null}", abs(null_med - want_null) < 0.002, f"{null_med:.4f}")
        check(f"{ds} {col} split diff ~ {want_diff}", abs(pair_med - want_diff) < 0.002, f"{pair_med:.4f}")

    # 5. Paired 2x2 downsampling factorial interactions
    fac = pd.read_csv(TBL / "nt_counterfactual_factorial.tsv", sep="\t")
    for kind, stat, want in [
        ("coupled", "narrow_frac", -0.058),
        ("coupled", "wide_frac", -0.048),
        ("decoupled", "narrow_frac", 0.063),
        ("decoupled", "wide_frac", 0.009),
    ]:
        val = float(fac[(fac.kind == kind) & (fac.stat == stat) & (fac.term == "interaction")]["median"].iloc[0])
        check(f"2x2 {kind} {stat} interaction ~ {want:+.3f}", abs(val - want) < 0.002, f"{val:+.4f}")

    # 6. First-order allocation theory and empirical resampling (R0/R1/R2)
    th = pd.read_csv(TBL / "allocation_efficiency_theory.tsv", sep="\t").set_index("dataset")
    check("Norman CV^2(sqrt(w)) ~ 0.0091", abs(float(th.loc["norman", "cv2"]) - 0.009081) < 1e-4)
    check("Replogle CV^2(sqrt(w)) ~ 0.0219", abs(float(th.loc["replogle", "cv2"]) - 0.021932) < 1e-4)
    check("Norman RMSE efficiency == 99.55%", abs(float(th.loc["norman", "theory_efficiency_rmse"]) * 100 - 99.55) < 0.01)
    check("Replogle RMSE efficiency == 98.92%", abs(float(th.loc["replogle", "theory_efficiency_rmse"]) * 100 - 98.92) < 0.01)

    rp = pd.read_csv(TBL / "replay_r012_paired.tsv", sep="\t")
    for ds, cond, want in [
        ("norman", "R0", 39.4), ("norman", "R1", 8.3), ("norman", "R2", 14.7),
        ("replogle", "R0", 46.7), ("replogle", "R1", 14.6), ("replogle", "R2", 20.0),
    ]:
        val = float(rp[(rp.dataset == ds) & (rp.condition == cond)].red_median.iloc[0]) * 100
        check(f"Replay {ds} {cond} median gain ~ {want}%", abs(val - want) < 0.15, f"{val:.2f}%")

    # 7. Source Data workbooks and Table S1 schema checks
    for fn in [
        "SourceData_Fig1.xlsx", "SourceData_Fig2.xlsx", "SourceData_Fig3.xlsx",
        "SourceData_Fig4.xlsx", "SourceData_FigS1.xlsx", "SourceData_FigS2.xlsx",
    ]:
        check(f"{fn} exists", (SD / fn).exists())

    wb2 = openpyxl.load_workbook(SD / "SourceData_Fig2.xlsx", read_only=True)
    check("SourceData_Fig2 has replogle_program_map (50 rows)",
          "replogle_program_map" in wb2.sheetnames and wb2["replogle_program_map"].max_row == 51)
    wb2.close()

    wbs1 = openpyxl.load_workbook(SD / "SourceData_FigS1.xlsx", read_only=True)
    check("SourceData_FigS1 has norman_ratio_stress (4 rows)",
          "norman_ratio_stress" in wbs1.sheetnames and wbs1["norman_ratio_stress"].max_row == 5)
    wbs1.close()

    wbt1 = openpyxl.load_workbook(SD / "TableS1_inventory.xlsx", read_only=True)
    hdr = list(next(wbt1["TableS1"].iter_rows(min_row=1, max_row=1, values_only=True)))
    check("Table S1 header includes Reuse-weighted CV²(√w)", "Reuse-weighted CV\u00b2(\u221aw)" in hdr)
    wbt1.close()

    # 8. Core resampling kernel unit smoke test (zero true interaction under ddof=0 constraint)
    rng = np.random.default_rng(20261214)
    arms = {}
    for arm, sd_val in (("NT", 1.0), ("A", 1.2), ("B", 0.9), ("AB", 1.08)):
        x = rng.normal(0.0, sd_val, size=(120, 2))
        arms[arm] = (len(x), x, x ** 2)
    combos = [("AB", "A", "B", "NT")]
    scale = cc.null_scale(arms, combos, ddof=0)
    check("calib_core.null_scale returns finite log-shifts",
          "AB" in scale and bool(np.all(np.isfinite(scale["AB"]))))
    obs = np.array([[
        math.log(np.var(arms["AB"][1][:, j], ddof=1))
        - math.log(np.var(arms["A"][1][:, j], ddof=1))
        - math.log(np.var(arms["B"][1][:, j], ddof=1))
        + math.log(np.var(arms["NT"][1][:, j], ddof=1))
        for j in range(2)
    ]])
    k_cnt = cc.exceed_counts(arms, combos, obs, scale, rng, 199, 199, 20261214)
    check("calib_core.exceed_counts bounds [0, B]", bool(np.all((k_cnt >= 0) & (k_cnt <= 199))))

    # Summary
    n_fail = sum(1 for _, ok, _ in checks if not ok)
    for name, ok, detail in checks:
        status = "PASS" if ok else "FAIL"
        suffix = f" ({detail})" if detail else ""
        print(f"  [{status}] {name}{suffix}")
    print(f"\nTotal: {len(checks)} checks, {n_fail} failed.")
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
