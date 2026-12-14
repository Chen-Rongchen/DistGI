"""Replogle exp6: guide and construct mapping, plus four-arm eligibility denominators.

Four identity tiers (avoiding naive string suffix stripping):
  1 raw label     HUS1_2
  2 target gene   HUS1
  3 guide         sgHUS1_2a + protospacer
  4 construct     guideA x guideB x vector position

Outputs:
  replogle_guide_mapping.tsv
  replogle_construct_eligibility.tsv
  replogle_gene_pair_mapping.tsv
  replogle_four_arm_counts.tsv
"""
import re
import numpy as np
import pandas as pd
from pathlib import Path

RAW = Path("data/raw/replogle")
RES = Path("results/tables")
MIN_ARM = 20


def gene_of(label):
    """Parse target gene symbol from raw label by stripping trailing _<digit> sgRNA index."""
    s = str(label)
    if s.startswith("NegCtrl"):
        return "NT"
    return re.sub(r"_\d+$", "", s)


def build():
    i = pd.read_csv(RAW / "GSM4367984_exp6.cell_identities.csv.gz")
    i = i[i.good_coverage == True].copy()

    # ---- Tiers 1-3: guide-to-target mapping (organized by vector position)
    rows = []
    for pos, gcol, sgcol, pcol in (("A", "gene_A", "A", "protospacer_A"),
                                   ("B", "gene_B", "B", "protospacer_B")):
        sub = i[[gcol, sgcol, pcol]].dropna().drop_duplicates()
        for _, r in sub.iterrows():
            rows.append(dict(position=pos, raw_label=r[gcol],
                             gene=gene_of(r[gcol]), sgrna=r[sgcol],
                             protospacer=r[pcol]))
    gm = pd.DataFrame(rows).sort_values(["position", "gene", "sgrna"])
    gm["is_control"] = gm.gene.eq("NT")
    gm.to_csv(RES / "replogle_guide_mapping.tsv", sep="\t", index=False)

    # Check whether any gene has multiple guides at the same vector position
    multi = (gm[~gm.is_control].groupby(["position", "gene"]).size()
             .loc[lambda s: s > 1])
    print(f"Guide mappings: {len(gm)}")
    print(f"  Genes with multiple guides at the same position: {len(multi)}")
    if len(multi):
        print(multi.to_string())

    # ---- Tier 4: constructs as observed (guideA, guideB) combinations
    i["gene_A2"], i["gene_B2"] = i.gene_A.map(gene_of), i.gene_B.map(gene_of)
    i["construct"] = i.A.astype(str) + "|" + i.B.astype(str)
    cons = (i.groupby(["construct", "A", "B", "gene_A2", "gene_B2"])
            .agg(n_cells=("cell_barcode", "size")).reset_index())
    cons["kind"] = np.where(cons.gene_A2.eq("NT") & cons.gene_B2.eq("NT"), "NT",
                            np.where(cons.gene_A2.eq("NT") | cons.gene_B2.eq("NT"),
                                     "single", "double"))
    cons.to_csv(RES / "replogle_construct_eligibility.tsv", sep="\t", index=False)
    print(f"\nConstructs: {len(cons)} | "
          f"NT {int((cons.kind=='NT').sum())} single {int((cons.kind=='single').sum())} "
          f"double {int((cons.kind=='double').sum())}")
    print(f"  Total control cells: {int(cons.loc[cons.kind=='NT','n_cells'].sum())}")

    # ---- Gene-pair level: identify required single-perturbation arms per dual construct
    dbl = cons[cons.kind == "double"]
    gp = []
    for _, r in dbl.iterrows():
        ga, gb = r.gene_A2, r.gene_B2
        key = "+".join(sorted([ga, gb]))
        # Single-arm constructs: same-position partner paired with NT at the other slot
        partner_a = cons[(cons.kind == "single") & (cons.gene_A2 == ga)
                         & (cons.gene_B2 == "NT")]
        partner_b = cons[(cons.kind == "single") & (cons.gene_B2 == gb)
                         & (cons.gene_A2 == "NT")]
        gp.append(dict(
            gene_pair=key, gene_a=ga, gene_b=gb, construct=r.construct,
            sgrna_A=r.A, sgrna_B=r.B, n_double=int(r.n_cells),
            n_single_a=int(partner_a.n_cells.sum()),
            n_single_b=int(partner_b.n_cells.sum()),
            n_control=int(cons.loc[cons.kind == "NT", "n_cells"].sum()),
            single_a_constructs=len(partner_a),
            single_b_constructs=len(partner_b),
            four_arm_ok=bool(min(r.n_cells, partner_a.n_cells.sum(),
                                 partner_b.n_cells.sum(),
                                 cons.loc[cons.kind == "NT", "n_cells"].sum()) >= MIN_ARM)))
    gpdf = pd.DataFrame(gp).sort_values("n_double", ascending=False)
    gpdf.to_csv(RES / "replogle_gene_pair_mapping.tsv", sep="\t", index=False)
    print(f"\nDual constructs -> {len(gpdf)} rows; unique gene pairs: {gpdf.gene_pair.nunique()}")
    print(f"  Four-arm eligible (n >= {MIN_ARM} per arm): {int(gpdf.four_arm_ok.sum())} constructs; "
          f"{gpdf[gpdf.four_arm_ok].gene_pair.nunique()} unique gene pairs")

    # ---- Formal analysis denominators
    ok = gpdf[gpdf.four_arm_ok]
    counts = pd.DataFrame([dict(
        level="double construct (raw)", n=len(gpdf)),
        dict(level="double construct (four-arm eligible)", n=int(ok.shape[0])),
        dict(level="unique gene pair (raw)", n=int(gpdf.gene_pair.nunique())),
        dict(level="unique gene pair (four-arm eligible)", n=int(ok.gene_pair.nunique())),
        dict(level="expected tests (pair x 50 program)",
             n=int(ok.gene_pair.nunique() * 50))])
    counts.to_csv(RES / "replogle_four_arm_counts.tsv", sep="\t", index=False)
    print("\n=== Formal Denominators ===")
    print(counts.to_string(index=False))
    if len(ok):
        print(f"\nMedian cells per arm (eligible pairs): double {int(ok.n_double.median())}, "
              f"single A {int(ok.n_single_a.median())}, single B {int(ok.n_single_b.median())}")


if __name__ == "__main__":
    build()