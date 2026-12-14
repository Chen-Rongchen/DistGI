"""Replogle exp6: guide-exact-matched four-arm eligibility (primary analysis specification).

Frozen matching rules:
  1 Target gene identity standardized via official annotation (strip trailing _<digit> sgRNA index).
  2 Guide identity: exact match between single- and dual-perturbation arms (same sgRNA and vector slot).
  3 Vector slot consistency: position A single arm matches slot A; position B matches slot B.
  4 NT control: non-targeting constructs in the same dual-slot vector backbone.
  5 Cell QC: good_coverage == True.
  6 Minimum arm size: DistGI threshold MIN_ARM.
  7 Retain experimental provenance without pooling incompatible experiments.

Note: guide-exact matching retains combinations involving HUS1_2 / FDPS_2 whenever
their corresponding exact-matched single-perturbation arms pass QC.

Representative construct selection for multi-construct gene pairs (sample-size only,
blind to V/M/p):
  c* = argmax_c min(n_00, n_10, n_01, n_11), ties broken lexicographically by construct ID.

Outputs five summary tables plus arm reuse statistics.
"""
import re
from collections import Counter

import numpy as np
import pandas as pd
from pathlib import Path

RAW = Path("data/raw/replogle")
RES = Path("results/tables")
MIN_ARM = 20


def gene_of(label):
    """Resolve target gene symbol: strip trailing _<digit> sgRNA index; map NegCtrl -> NT."""
    s = str(label)
    if s.startswith("NegCtrl"):
        return "NT"
    return re.sub(r"_\d+$", "", s)


def build():
    i = pd.read_csv(RAW / "GSM4367984_exp6.cell_identities.csv.gz")
    i = i[i.good_coverage == True].copy()
    i["gene_A2"] = i.gene_A.map(gene_of)
    i["gene_B2"] = i.gene_B.map(gene_of)
    i["cA"] = i.A.astype(str)   # position A sgRNA identity
    i["cB"] = i.B.astype(str)   # position B sgRNA identity
    kind = np.where(i.gene_A2.eq("NT") & i.gene_B2.eq("NT"), "NT",
                    np.where(i.gene_A2.eq("NT") | i.gene_B2.eq("NT"), "single", "double"))
    i["kind"] = kind

    # ---------- guide mapping ----------
    rows = []
    for pos, sg, ps, gc in (("A", "cA", "protospacer_A", "gene_A2"),
                            ("B", "cB", "protospacer_B", "gene_B2")):
        sub = i[[gc, sg, ps]].dropna().drop_duplicates()
        for _, r in sub.iterrows():
            rows.append(dict(position=pos, raw_label=r[gc], gene=r[gc],
                             sgrna=r[sg], protospacer=r[ps],
                             is_control=r[gc] == "NT"))
    gm = pd.DataFrame(rows).drop_duplicates(["position", "sgrna"]).sort_values(
        ["position", "gene", "sgrna"])
    gm.to_csv(RES / "replogle_guide_mapping.tsv", sep="\t", index=False)

    # ---------- Cell counts per unique sgRNA arm (observed sampling arms for allocation study) ----------
    armA = i.groupby("cA").agg(n=("cell_barcode", "size"),
                               gene=("gene_A2", "first"),
                               pos=("kind", lambda s: "A")).reset_index()
    armB = i.groupby("cB").agg(n=("cell_barcode", "size"),
                               gene=("gene_B2", "first"),
                               pos=("kind", lambda s: "B")).reset_index()
    armA = armA.rename(columns={"cA": "sgrna"}); armA["position"] = "A"
    armB = armB.rename(columns={"cB": "sgrna"}); armB["position"] = "B"
    arms = pd.concat([armA[["sgrna", "position", "gene", "n"]],
                      armB[["sgrna", "position", "gene", "n"]]], ignore_index=True)
    arms = arms.sort_values(["position", "n"], ascending=[True, False])

    # ---------- Construct summary table ----------
    cons = (i.groupby(["cA", "cB", "gene_A2", "gene_B2", "kind"])
            .agg(n=("cell_barcode", "size")).reset_index()
            .rename(columns={"cA": "sgrna_A", "cB": "sgrna_B"}))
    cons["construct"] = cons.sgrna_A + "|" + cons.sgrna_B

    n_nt = int(cons.loc[cons.kind == "NT", "n"].sum())

    # ---------- Exact matching per dual-perturbation construct ----------
    recs = []
    for _, d in cons[cons.kind == "double"].iterrows():
        ga, gb = d.gene_A2, d.gene_B2
        # Position A single arm: exact same slot-A sgRNA with NT in slot B
        sa = cons[(cons.kind == "single") & (cons.sgrna_A == d.sgrna_A)
                  & (cons.gene_B2 == "NT")]
        # Position B single arm: exact same slot-B sgRNA with NT in slot A
        sb = cons[(cons.kind == "single") & (cons.sgrna_B == d.sgrna_B)
                  & (cons.gene_A2 == "NT")]
        n10, n01 = int(sa.n.sum()), int(sb.n.sum())
        n11 = int(d.n)
        # Exclusion criteria
        reasons = []
        if n10 == 0: reasons.append("missing_exact_arm_A")
        if n01 == 0: reasons.append("missing_exact_arm_B")
        for nm, v in (("arm_A", n10), ("arm_B", n01), ("double", n11), ("NT", n_nt)):
            if 0 < v < MIN_ARM: reasons.append(f"{nm}_cells<{MIN_ARM}")
        if n_nt < MIN_ARM: reasons.append(f"NT_cells<{MIN_ARM}")
        recs.append(dict(
            construct=d.construct, sgrna_A=d.sgrna_A, sgrna_B=d.sgrna_B,
            gene_a=ga, gene_b=gb, gene_pair="+".join(sorted([ga, gb])),
            n_containing=int(
                (cons[(cons.kind == "single") & (cons.gene_A2 == ga)].n.sum())
                + 0),  # diagnostic: all single arms for this gene across guides (not used for matching)
            n00=n_nt, n10=n10, n01=n01, n11=n11,
            min_arm=min(n_nt, n10, n01, n11),
            exact_match_ok=len(reasons) == 0,
            exclude_reason=";".join(reasons)))
    gpd = pd.DataFrame(recs).sort_values("n11", ascending=False)
    gpd.to_csv(RES / "replogle_gene_pair_mapping.tsv", sep="\t", index=False)
    cons.to_csv(RES / "replogle_construct_eligibility.tsv", sep="\t", index=False)

    ok = gpd[gpd.exact_match_ok]
    # ---------- Multi-construct gene pairs: select representative by min_arm ----------
    ok = ok.sort_values(["gene_pair", "min_arm", "construct"],
                        ascending=[True, False, True])
    rep = ok.drop_duplicates("gene_pair", keep="first")

    # ---------- Summary report ----------
    print("=" * 68)
    print("Guide-exact-match eligibility (primary analysis specification)")
    print("=" * 68)
    print(f"Total QC-passed cells {len(i)} | NT {n_nt} | single "
          f"{int(i.kind.eq('single').sum())} | double {int(i.kind.eq('double').sum())}")
    print(f"Dual constructs {int(cons.kind.eq('double').sum())} -> exact-match eligible {len(ok)}")
    if len(gpd) > len(ok):
        print("  Exclusion reasons:")
        for r, c in Counter(gpd.loc[~gpd.exact_match_ok, "exclude_reason"]).items():
            print(f"    {r}: {c}")
    print(f"Unique gene pairs (exact-matched): {ok.gene_pair.nunique()}")
    print(f"  Multi-construct gene pairs: {int((ok.groupby('gene_pair').size() > 1).sum())}")
    print(f"\nFormal tests = {ok.gene_pair.nunique()} x 50 = {ok.gene_pair.nunique() * 50}")
    m = rep.gene_pair.nunique() * 50
    print(f"  BH rank-1 threshold = 0.05/{m} = {0.05 / m:.3e}")

    # ---------- Shared perturbation arm network (for allocation study) ----------
    used = set(rep.sgrna_A) | set(rep.sgrna_B)
    # Include NT arms appearing in either slot A or slot B
    nt_arms = set(cons.loc[cons.kind.isin(["single", "NT"]), "sgrna_A"]) | \
              set(cons.loc[cons.kind.isin(["single", "NT"]), "sgrna_B"])
    reuse = Counter()
    for _, r in rep.iterrows():
        reuse[r.sgrna_A] += 1          # slot A in dual construct
        reuse[r.sgrna_B] += 1          # slot B in dual construct
    for _, r in gpd[gpd.exact_match_ok].iterrows():
        pass
    # Actual single-arm reuse: each dual construct requires its paired single arms
    single_reuse = Counter()
    for _, r in ok.iterrows():
        single_reuse[r.sgrna_A] += 1
        single_reuse[r.sgrna_B] += 1

    arm_rows = []
    for sg in sorted(used | nt_arms):
        gene = arms.loc[arms.sgrna == sg, "gene"].iloc[0] if (arms.sgrna == sg).any() else "?"
        pos = arms.loc[arms.sgrna == sg, "position"].iloc[0] if (arms.sgrna == sg).any() else "?"
        n = int(arms.loc[arms.sgrna == sg, "n"].sum()) if (arms.sgrna == sg).any() else 0
        arm_rows.append(dict(sgrna=sg, position=pos, gene=gene, n_cells=n,
                             n_double_uses=reuse.get(sg, 0),
                             n_single_uses=single_reuse.get(sg, 0)))
    armdf = pd.DataFrame(arm_rows).sort_values("n_single_uses", ascending=False)
    armdf.to_csv(RES / "replogle_arm_reuse.tsv", sep="\t", index=False)
    print("\n=== Most Reused Perturbation Arms (Allocation Study) ===")
    print(armdf.head(12).to_string(index=False))

    counts = pd.DataFrame([
        dict(level="raw dual constructs", n=int(cons.kind.eq("double").sum())),
        dict(level="exact-match eligible constructs", n=len(ok)),
        dict(level="raw unique gene pairs", n=int(gpd.gene_pair.nunique())),
        dict(level="exact-match eligible gene pairs", n=int(ok.gene_pair.nunique())),
        dict(level="representative constructs (one per pair)", n=int(rep.shape[0])),
        dict(level="formal tests (pair x 50)", n=m),
        dict(level="BH rank-1 threshold", n=round(0.05 / m, 9)),
    ])
    counts.to_csv(RES / "replogle_four_arm_counts.tsv", sep="\t", index=False)
    print("\n=== Formal Denominators ===")
    print(counts.to_string(index=False))
    print(f"\nMedian cells per arm: NT {int(rep.n00.median())} single_A {int(rep.n10.median())} "
          f"single_B {int(rep.n01.median())} double {int(rep.n11.median())}")


if __name__ == "__main__":
    build()