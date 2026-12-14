"""Counts and typical parameters of the single-transit search that selected TIC 402710280 (Section 4 of the paper).

Inputs, all under results/candidates/:
  trackb_candidates.csv   every star with planet-like single events (stage2.py), with the TOI flags of known.py
  trackb_final.csv        those that were not TOIs when the search was first compared with the TOI list
                          (finalize_b.py), with the verdict of the all-sector check
  deep_vet.json           the stars brighter than T = 10.5 that were vetted individually (vet_deep.py)
  toi_dispositions.csv    TFOPWG dispositions of the TOIs on the flagged stars (ExoFOP; written by --fetch)

  python search_summary.py --fetch <exofop_toi.csv>   refresh toi_dispositions.csv from an ExoFOP TOI table
  python search_summary.py                            write results/candidates/search_summary.json
"""
import json
import sys
from collections import Counter

import env  # noqa: F401
import numpy as np
import pandas as pd

from env import RESULTS

C = RESULTS / "candidates"
TARGET = 402710280
DISP_DATE = "2026-12-14"   # date of the ExoFOP TOI table behind toi_dispositions.csv


def fetch(path):
    """Keep the TOI rows of the flagged stars from a full ExoFOP TOI table (download_toi.php, CSV)."""
    c = pd.read_csv(C / "trackb_candidates.csv")
    t = pd.read_csv(path, low_memory=False)
    t = t[t["TIC ID"].isin(c.tic[c.is_toi])][["TIC ID", "TOI", "TFOPWG Disposition"]]
    t.columns = ["tic", "toi", "tfopwg_disposition"]
    t.sort_values("toi").to_csv(C / "toi_dispositions.csv", index=False)
    print(f"wrote toi_dispositions.csv: {len(t)} TOIs on {t.tic.nunique()} stars")


def star_class(dispositions):
    """One class per star, from the dispositions of all its TOIs: the most planet-like wins."""
    d = set(dispositions)
    if d & {"CP", "KP"}:
        return "confirmed_or_known_planet"
    if "PC" in d:
        return "planet_candidate"
    if "APC" in d:
        return "ambiguous_candidate"
    if d & {"FP", "FA"}:
        return "false_positive"
    return "no_disposition"


def pct(x):
    x = np.asarray(x, float)
    return [float(v) for v in np.percentile(x[np.isfinite(x)], [16, 50, 84])]


def main():
    import prior
    import report

    c = pd.read_csv(C / "trackb_candidates.csv")
    f = pd.read_csv(C / "trackb_final.csv")
    assert set(f.tic) <= set(c.tic)
    known = c[~c.tic.isin(f.tic)]   # TOIs at the first comparison (the list of 2026 February)
    assert bool(known.is_toi.all())

    disp = pd.read_csv(C / "toi_dispositions.csv")
    cls = disp[disp.tic.isin(known.tic)].groupby("tic").tfopwg_disposition.apply(
        lambda s: star_class(s.fillna("none"))).value_counts().to_dict()

    v = f.verdict.value_counts().to_dict()
    repeating = f[(f.verdict == "repeating") & f.period_guess.notna()]

    dv = json.load(open(C / "deep_vet.json"))
    verdict = {int(k): report.deep_verdict(r)[0] for k, r in dv.items() if "error" not in r}
    assert set(verdict) <= set(f.tic)
    passed = [t for t, x in verdict.items() if x == "candidate"]
    kinds = Counter(str(prior.prior(t)["kind"]) for t in passed)
    new = f[f.tic.isin([t for t in passed if prior.prior(t)["kind"] is None])]
    assert TARGET in set(new.tic)
    others = new[new.tic != TARGET]
    assert bool((others.n_events == 1).all())

    out = {
        "n_stars_planet_like": int(len(c)),
        "n_toi_at_search": int(len(known)),
        "toi_dispositions_date": DISP_DATE,
        "n_toi_listed_now": int(sum(cls.values())),
        "toi_star_class": cls,
        "n_not_toi": int(len(f)),
        "n_eclipsing_binary": int(v["EB (deeper eclipses)"]),
        "n_toi_on_neighbour": int(v["TOI on neighbour"]),
        "n_became_toi_2026": int(f.is_toi.sum()),
        "n_confirmed_planet_hosts_without_toi": int(f.known_planet.notna().sum()),
        "not_toi_percentiles_16_50_84": {
            "tmag": pct(f.Tmag), "depth_ppm": pct(f.depth * 1e6), "duration_h": pct(f.t14_h), "radius_rearth": pct(f.rp_rearth)},
        "n_repeating_with_period": int(len(repeating)),
        "repeating_period_d_percentiles_16_50_84": pct(repeating.period_guess),
        "n_vetted_bright": int(len(verdict)),
        "vetted_verdicts": dict(Counter(verdict.values())),
        "n_pass_on_record": {"community_toi": int(kinds.get("ctoi", 0)), "confirmed_planet": int(kinds.get("confirmed", 0))},
        "n_pass_unreported": int(len(new)),
        "unreported_others": {
            "n": int(len(others)), "tmag_range": [float(others.Tmag.min()), float(others.Tmag.max())],
            "radius_rearth_range": [float(others.rp_rearth.min()), float(others.rp_rearth.max())]},
    }
    assert sum(out["vetted_verdicts"].values()) == out["n_vetted_bright"]
    assert len(passed) == sum(out["n_pass_on_record"].values()) + out["n_pass_unreported"]
    json.dump(out, open(C / "search_summary.json", "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[1] == "--fetch":
        fetch(sys.argv[2])
    else:
        main()
