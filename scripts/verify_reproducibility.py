"""Reproducibility verification for frozen DistGI v2.3.0 summary tables, Source Data, and core math."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
T23 = ROOT / "results/tables_v23"
T2 = ROOT / "results/tables_v2"
T1 = ROOT / "results/tables"
SD = ROOT / "paper/source_data"

sys.path.insert(0, str(ROOT / "scripts"))
import calib_core as cc  # noqa: E402

checks: list[tuple[str, bool, str]] = []


def check(name: str, ok: bool, detail: str = "") -> None:
    checks.append((name, bool(ok), detail))


def main() -> int:
    # 1. Three-screen record counts, nominal BY/BH selections, and FDPS concentration
    norman = pd.read_csv(T2 / "norman_records.tsv", sep="\t")
    replogle = pd.read_csv(T2 / "replogle_records.tsv", sep="\t")
    wessels = pd.read_csv(T2 / "wessels_records.tsv", sep="\t")

    check("Norman tests == 6550", len(norman) == 6550, str(len(norman)))
    check("Replogle tests == 1800", len(replogle) == 1800, str(len(replogle)))
    check("Wessels tests == 7100", len(wessels) == 7100, str(len(wessels)))
    check("Total tests == 15450", len(norman) + len(replogle) + len(wessels) == 15450)

    check("Norman BY == 268", int((norman.q_BY <= 0.05).sum()) == 268)
    check("Norman BH == 591", int((norman.q_BH <= 0.05).sum()) == 591)
    check("Replogle BY == 7", int((replogle.q_BY <= 0.05).sum()) == 7)
    check("Replogle BH == 72", int((replogle.q_BH <= 0.05).sum()) == 72)
    check("Wessels BY == 0", int((wessels.q_BY <= 0.05).sum()) == 0)
    check("Wessels BH == 0", int((wessels.q_BH <= 0.05).sum()) == 0)

    r_bh = replogle[replogle.q_BH <= 0.05]
    r_by = replogle[replogle.q_BY <= 0.05]
    check("Replogle FDPS BH == 69", int(r_bh.pair_id.str.contains("sgFDPS").sum()) == 69)
    check("Replogle sgFDPSb BY == 7", int(r_by.pair_id.str.contains("sgFDPSb").sum()) == 7)

    non_fdps = pd.read_csv(T2 / "non_FDPS.tsv", sep="\t")
    check("Non-FDPS Replogle tests == 550", len(non_fdps) == 550, str(len(non_fdps)))
    check("Non-FDPS BH == 0 (min q_BH ~ 0.2366)",
          int((non_fdps.q_BH <= 0.05).sum()) == 0 and abs(float(non_fdps.q_BH.min()) - 0.2366) < 5e-4,
          f"min={non_fdps.q_BH.min():.4f}")

    # 2. Control vs multiplicative reference sign reversals (15,450 records)
    ref = pd.read_csv(T2 / "reference_signs.tsv", sep="\t")
    check("reference_signs total == 15450", len(ref) == 15450, str(len(ref)))
    for ds, want in [("norman", 3295), ("replogle", 678), ("wessels", 3071)]:
        got = int(ref.loc[ref.dataset == ds, "opposite"].sum())
        check(f"{ds} reference sign reversals == {want}", got == want, str(got))
    check("Total reference sign reversals == 7044", int(ref.opposite.sum()) == 7044, str(int(ref.opposite.sum())))

    # 3. Norman depth sensitivity, fixed variance ratios, and 22 concordant BY candidates
    dep_cal = pd.read_csv(T2 / "norman_depth_sensitivity_calibrated.tsv", sep="\t")
    dep_vr = pd.read_csv(T2 / "norman_depth_variance_ratios.tsv", sep="\t")
    check("Common depth family == 6500", len(dep_cal) == 6500, str(len(dep_cal)))
    check("Depth Original/Subset/Multinomial BY == 270/83/23",
          [int((dep_cal.qBY_orig_full <= 0.05).sum()),
           int((dep_cal.qBY_sub <= 0.05).sum()),
           int((dep_cal.qBY_thin <= 0.05).sum())] == [270, 83, 23])
    check("Depth Original/Subset/Multinomial BH == 584/240/109",
          [int((dep_cal.qBH_orig_full <= 0.05).sum()),
           int((dep_cal.qBH_sub <= 0.05).sum()),
           int((dep_cal.qBH_thin <= 0.05).sum())] == [584, 240, 109])

    nt_vr = float(dep_vr.loc[dep_vr.arm == "NT", "k_thin_over_sub"].median())
    nt_sf = float(dep_vr.loc[dep_vr.arm == "NT", "k_sub_over_full"].median())
    check("Fixed multinomial/Subset NT variance ratio ~ 1.492", abs(nt_vr - 1.492) < 0.002, f"{nt_vr:.4f}")
    check("Fixed Subset/Original NT variance ratio ~ 0.907", abs(nt_sf - 0.907) < 0.002, f"{nt_sf:.4f}")

    cand = pd.read_csv(T2 / "concordant_candidates.tsv", sep="\t")
    c22 = cand[cand.BY_four == True]  # noqa: E712
    check("Four-condition BY candidates == 22 (21 neg, 1 pos)",
          len(c22) == 22 and int((c22.V_raw < 0).sum()) == 21 and int((c22.V_raw > 0).sum()) == 1)

    cs = pd.read_csv(T23 / "candidate_splits.tsv", sep="\t")
    w19 = cs[(cs.V_raw < 0) & (cs.S_A > 0) & (cs.S_B > 0)]
    check("22 candidates 100/100 split sign match in both halves",
          len(cs) == 22 and int(cs.match_first.min()) == 100 and int(cs.match_second.min()) == 100)
    check("19 negative wide-wide candidates: 1789/1900 wide-first, 1789/1789 neg-second",
          len(w19) == 19 and int(w19.wide_first.sum()) == 1789 and int(w19.wide_first_negative_second.sum()) == 1789)

    check("19 negative wide-wide candidates: 1808/1900 wide-second, 1808/1808 neg-first",
          int(w19.wide_second.sum()) == 1808 and int(w19.wide_second_negative_first.sum()) == 1808)
    pairs = pd.read_csv(T23 / "paired_directions.tsv", sep="\t")
    check("All 400 paired changes match both directions",
          len(pairs) == 400 and np.allclose(pairs.difference, (pairs.F12+pairs.F21-pairs.F11-pairs.F22)/2)
          and (pairs.difference < 0).all())

    # 4. Marginal and complete-family calibration + parametric stress checks
    marg = pd.read_csv(T2 / "marginal.tsv", sep="\t")
    for ds, want in [("norman", 0.0650), ("replogle", 0.0625), ("wessels", 0.0655)]:
        got = float(marg[(marg.dataset == ds) & (marg.effect == 0) & (marg.alpha == 0.05)].rate.iloc[0])
        check(f"{ds} marginal null FPR@0.05 == {want:.4f}", abs(got - want) < 1e-6, f"{got:.4f}")

    fam = pd.read_csv(T2 / "family_summary.tsv", sep="\t", keep_default_na=False)
    for ds, want_fwer, want_fdp in [("norman", 0.01, 0.0189), ("replogle", 0.20, 0.1081), ("wessels", 0.31, 0.2715)]:
        g_fwer = float(fam[(fam.dataset == ds) & (fam.model == "null")].BY_fdp.iloc[0])
        g_fdp = float(fam[(fam.dataset == ds) & (fam.model == "mixed")].BY_fdp.iloc[0])
        check(f"{ds} global-null BY FWER == {want_fwer:.2f}", abs(g_fwer - want_fwer) < 1e-6, f"{g_fwer:.3f}")
        check(f"{ds} mixed BY mean FDP ~ {want_fdp:.4f}", abs(g_fdp - want_fdp) < 5e-4, f"{g_fdp:.4f}")

    cs_par = pd.read_csv(T1 / "calibration_study.tsv", sep="\t")
    nr_par = pd.read_csv(T1 / "_stage2/calibration_study_norman_ratio.tsv", sep="\t")
    check("Parametric stress Gaussian bal/unbal == 5.50%/8.25%",
          abs(float(cs_par[(cs_par.config == "balanced") & (cs_par.dist == "gaussian") & (cs_par.alpha == 0.05)].fpr.iloc[0]) - 0.0550) < 1e-6
          and abs(float(cs_par[(cs_par.config == "unbalanced") & (cs_par.dist == "gaussian") & (cs_par.alpha == 0.05)].fpr.iloc[0]) - 0.0825) < 1e-6)
    check("Parametric stress 1:10 t6/lognorm == 9.75%/14.00%",
          abs(float(nr_par[(nr_par.dist == "t6") & (nr_par.alpha == 0.05)].fpr.iloc[0]) - 0.0975) < 1e-6
          and abs(float(nr_par[(nr_par.dist == "lognorm") & (nr_par.alpha == 0.05)].fpr.iloc[0]) - 0.1400) < 1e-6)

    # 5. Small estimated mean interactions
    n_bh = norman[norman.q_BH <= 0.05]
    check("Norman BH |M|<=0.10/0.20/0.30 == 71/144/201",
          [int((n_bh.M.abs() <= t).sum()) for t in (0.10, 0.20, 0.30)] == [71, 144, 201])
    check("Norman BH |M|<=0.20 & BY == 39",
          int(((n_bh.M.abs() <= 0.20) & (n_bh.q_BY <= 0.05)).sum()) == 39)

    # 6. Shared-error conditional null, paired splits, capping, and ground-truth simulations
    paired = pd.read_csv(T23 / "paired.tsv", sep="\t")
    for ds, stat, want in [
        ("norman", "narrow_frac", -0.208),
        ("norman", "wide_frac", -0.076),
        ("wessels", "narrow_frac", -0.375),
        ("wessels", "wide_frac", -0.388),
    ]:
        row = paired[(paired.dataset == ds) & (paired.analysis == "split") & (paired.stat == stat)].iloc[0]
        med_v, lo_v, hi_v = float(row["median"]), float(row["lo"]), float(row["hi"])
        check(f"{ds} split {stat} median ~ {want:.3f} (hi < 0)",
              round(med_v, 3) == want and hi_v < 0 and row["negative"] == 1,
              f"{med_v:.3f} [{lo_v:.3f}, {hi_v:.3f}]")

    truth = pd.read_csv(T23 / "TableS4_truth.tsv", sep="\t")
    check("TableS4_truth rows == 10 (1000 runs each)", len(truth) == 10 and (truth.runs == 1000).all())
    for scen, strat, ws, wp in [
        ("zero_interaction", "narrower", 0.8097, 0.4950),
        ("zero_interaction", "wider", 0.8150, 0.4958),
        ("zero_interaction", "pooled", 0.8124, 0.4954),
        ("buffering", "narrower", 0.9115, 0.6167),
        ("buffering", "wider", 0.9162, 0.6166),
        ("buffering", "pooled", 0.9139, 0.6166),
        ("reinforcement", "narrower", 0.6179, 0.3729),
        ("reinforcement", "wider", 0.6247, 0.3807),
        ("reinforcement", "pooled", 0.6213, 0.3769),
        ("all_zero", "pooled", 0.8744, 0.4976),
    ]:
        r = truth[(truth.scenario == scen) & (truth.stratum == strat)].iloc[0]
        check(f"Truth {scen}/{strat} shared~{ws:.4f}, split~{wp:.4f}",
              abs(float(r.shared) - ws) < 5e-4 and abs(float(r.split) - wp) < 5e-4,
              f"{r.shared:.4f} -> {r.split:.4f}")

    # 7. Allocation theory, R2/R1/R0 replay, and 20% pilot simulations
    eff = pd.read_csv(T1 / "allocation_efficiency_theory.tsv", sep="\t").set_index("dataset")
    check("Norman first-order RMSE efficiency ~ 99.55%",
          abs(float(eff.loc["norman", "theory_efficiency_rmse"]) - 0.9955) < 5e-4)
    check("Replogle first-order RMSE efficiency ~ 98.92%",
          abs(float(eff.loc["replogle", "theory_efficiency_rmse"]) - 0.9892) < 5e-4)

    rep = pd.read_csv(T2 / "replay.tsv", sep="\t")
    for ds, want_ab in [("norman", 14.7), ("replogle", 19.7), ("wessels", 46.7)]:
        r2 = rep[(rep.dataset == ds) & (rep.condition == "R2")]
        gain = 100.0 * r2.gain_vs_original
        check(f"{ds} R2 median gain vs abundance ~ {want_ab:.1f}%",
              abs(float(gain.median()) - want_ab) < 0.2, f"{gain.median():.2f}%")

    pilot = pd.read_csv(T2 / "pilot_summary.tsv", sep="\t")
    for ds, want in [("norman", 0.9620), ("replogle", 0.9603)]:
        sub = pilot[(pilot.dataset == ds) & (pilot.pilot == 0.2) & (pilot.strategy == "pooled")].sort_values("D")
        got = float(sub.iloc[-1].ratio)
        check(f"{ds} 20% pilot max-D ratio ~ {want:.4f}", abs(got - want) < 5e-4, f"{got:.4f}")

    # 8. Supplementary Tables S1-S4 workbook integrity
    wb = openpyxl.load_workbook(SD / "Tables_S1-S4.xlsx", data_only=True)
    check("Tables_S1-S4.xlsx sheets == 5 expected sheets",
          wb.sheetnames == ["S1_inventory", "S2_sensitivity", "S3a_pilot", "S3b_candidates", "S4_truth"],
          str(wb.sheetnames))

    sheet = pd.DataFrame(list(wb["S4_truth"].values)[1:],columns=truth.columns)
    check("Table S4 matches two-way network estimates",
          (SD / "TableS4_truth.tsv").read_bytes() == (T23 / "TableS4_truth.tsv").read_bytes()
          and sheet.iloc[:, :2].equals(truth.iloc[:, :2])
          and np.allclose(sheet.iloc[:, 2:].astype(float),truth.iloc[:, 2:],equal_nan=True))

    # 9. Core constrained bootstrap unit check
    rng = np.random.default_rng(42)
    arms = {}
    for key in ("NT", "A", "B", "AB"):
        y = rng.normal(0.0, 1.0, size=(60, 4))
        arms[key] = (60, y, y * y)
    combos = [("AB", "A", "B", "NT")]
    scale = cc.null_scale(arms, combos, ddof=0)
    k_cnt = cc.exceed_counts(arms, combos, np.zeros((1, 4)), scale, np.random.default_rng(7), 199, 100, 7)
    check("calib_core exceed_counts runs cleanly", k_cnt.shape == (1, 4) and bool(np.all((k_cnt >= 0) & (k_cnt <= 199))))

    n_fail = sum(1 for _, ok, _ in checks if not ok)
    for name, ok, detail in checks:
        status = "PASS" if ok else "FAIL"
        suffix = f" ({detail})" if detail else ""
        print(f"  [{status}] {name}{suffix}")
    print(f"\nTotal: {len(checks)} checks, {n_fail} failed.")
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
