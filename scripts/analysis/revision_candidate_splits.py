"""Verify interaction sign stability of Norman four-condition BY candidates across the original Fig. 3c paired splits."""
from collections import Counter

import numpy as np
import pandas as pd

import q6_null_shared as q
from revision import OUT, read, save, screen


def matched_splits():
    # Replay the shared RNG stream across Wessels and Norman to match original Fig. 3c split indices without refitting the null.
    rng = np.random.default_rng(20261211)
    for tag in ("wessels", "norman"):
        scores, labels, _, programs, _, _ = screen(tag)
        counts = Counter(labels)
        pairs = sorted(tuple(k.split("+")) for k in counts if "+" in k)

        def eligible(minimum):
            return [(a, b) for a, b in pairs
                    if min(counts[k] for k in ("NT", a, b, q.ab_name(a, b))) >= minimum]

        full = eligible(20)
        keys = ["NT"] + sorted({g for pair in full for g in pair}) + [q.ab_name(*p) for p in full]
        sizes = [counts[k] for k in keys]
        for _ in range(2000):
            for n in sizes:
                rng.integers(0, n, n)

        half = eligible(40)
        idx = {"NT": np.flatnonzero(labels == "NT")}
        for g in sorted({g for pair in half for g in pair}):
            idx["S:" + g] = np.flatnonzero(labels == g)
        for pair in half:
            name = q.ab_name(*pair)
            idx["AB:" + name] = np.flatnonzero(labels == name)
        if tag == "wessels":
            for _ in range(100):
                q.half_splits(rng, idx, idx)
    return scores, programs, half, idx, rng


def main():
    keys = ["pair_id", "program"]
    candidates = read("concordant_candidates", OUT).query("BY_four")[keys + ["V_raw"]]
    ref = read("paired_raw", OUT).query("dataset == 'norman' and analysis == 'split'")
    ref = ref.set_index(["rep", "stat"])
    scores, programs, pairs, idx, rng = matched_splits()
    pair_ids = [q.ab_name(*p) for p in pairs]
    loc = ([pair_ids.index(k) for k in candidates.pair_id],
           [list(programs).index(k) for k in candidates.program])
    sa, sb, iv = q.split_contrasts(scores, idx, pairs)
    np.testing.assert_allclose(iv[loc], candidates.V_raw, rtol=0, atol=1e-12)
    candidates = candidates.assign(S_A=sa[loc], S_B=sb[loc])
    rows = []
    for rep in range(100):
        first, second = q.half_splits(rng, idx, idx)
        a, b, shared = q.split_contrasts(scores, first, pairs)
        _, _, separate = q.split_contrasts(scores, second, pairs)
        # Verify exact agreement with frozen buffering fractions across both strata and estimators on each split.
        for method, values in (("coupled", shared), ("decoupled", separate)):
            fractions = q.summarize(a, b, values)
            for stat in ("wide_frac", "narrow_frac"):
                np.testing.assert_allclose(fractions[stat], ref.loc[(rep, stat), method],
                                           atol=1e-14, rtol=0)
        wide = (a[loc] > 0) & (b[loc] > 0)
        rows.append(candidates[keys].assign(rep=rep, S_A_first=a[loc], S_B_first=b[loc],
                    IV_first=shared[loc], IV_second=separate[loc], wide_first=wide,
                    match_first=shared[loc]*iv[loc] > 0, match_second=separate[loc]*iv[loc] > 0,
                    wide_first_negative_second=wide & (separate[loc] < 0)))
    raw = pd.concat(rows, ignore_index=True)
    stats = raw.groupby(keys).agg(splits=("rep","size"), match_first=("match_first","sum"),
              match_second=("match_second","sum"), median_IV_second=("IV_second","median"),
              wide_first=("wide_first","sum"),
              wide_first_negative_second=("wide_first_negative_second","sum"))
    summary = candidates.merge(stats, on=keys, validate="one_to_one")
    save(raw, "candidate_splits_raw")
    save(summary, "candidate_splits")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
