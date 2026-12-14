"""Counts and typical parameters of the single-transit search that selected TIC 402710280 (Section 4 of the paper).

Inputs, all under results/candidates/:
  trackb_candidates.csv     every star with planet-like events (stage2.py), flagged against the TOI list (known.py)
  trackb_final.csv          the stars that list did not contain (finalize_b.py), with the verdict of the all-sector check
  deep_vet.json             the bright stars that were vetted individually (vet_deep.py); centroid_vet.json their centroids
  kelt_targets.json, period_hunt_singles.json   the unreported stars searched for further transits (period_hunt.py)
  toi_dispositions.csv      TOIs on, or within 10 arcsec of, the flagged stars, with their TFOPWG dispositions
                            (ExoFOP TOI table; written by --fetch)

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
NEAR_ARCSEC = 10.0


def fetch(path):
    """From a full ExoFOP TOI table (download_toi.php, CSV), keep the TOIs hosted by a flagged star and, for a star
    that the survey's TOI list matched but that hosts none, the nearest TOI within NEAR_ARCSEC."""
    from astropy import units as u
    from astropy.coordinates import SkyCoord

    c = pd.read_csv(C / "trackb_candidates.csv")
    f = pd.read_csv(C / "trackb_final.csv")
    t = pd.read_csv(path, low_memory=False)
    host = t[t["TIC ID"].isin(c.tic)]
    rows = [{"tic": int(r["TIC ID"]), "toi": r["TOI"], "toi_tic": int(r["TIC ID"]), "sep_arcsec": 0.0,
             "tfopwg_disposition": r["TFOPWG Disposition"]} for _, r in host.iterrows()]
    known = c[~c.tic.isin(f.tic)]
    orphan = known[~known.tic.isin(host["TIC ID"])]
    tc = SkyCoord(t["RA"].values, t["Dec"].values, unit=(u.hourangle, u.deg))
    for _, s in orphan.iterrows():
        sep = SkyCoord(s.ra * u.deg, s.dec * u.deg).separation(tc).arcsec
        i = int(np.argmin(sep))
        assert sep[i] < NEAR_ARCSEC, f"TIC {s.tic}: matched by the survey's TOI list but no TOI within {NEAR_ARCSEC} arcsec"
        rows.append({"tic": int(s.tic), "toi": t["TOI"].iloc[i], "toi_tic": int(t["TIC ID"].iloc[i]),
                     "sep_arcsec": round(float(sep[i]), 2), "tfopwg_disposition": t["TFOPWG Disposition"].iloc[i]})
    out = pd.DataFrame(rows).sort_values(["toi", "tic"])
    out.to_csv(C / "toi_dispositions.csv", index=False)
    print(f"wrote toi_dispositions.csv: {len(out)} rows, {int((out.sep_arcsec == 0).sum())} on host stars")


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
        return "false_positive_or_alarm"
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
    per_lc = c.sectors.astype(str).map(lambda x: max(Counter(x.split(";")).values()))
    assert int(per_lc.max()) == 2, "the text says 'one or two per light curve'"
    known = c[~c.tic.isin(f.tic)]   # stars that the TOI list of the search matched
    assert bool(known.is_toi.all())

    disp = pd.read_csv(C / "toi_dispositions.csv")
    hosts = disp[disp.sep_arcsec == 0]
    near = disp[disp.sep_arcsec > 0]
    known_hosts = known[known.tic.isin(hosts.tic)]
    assert len(known) == len(known_hosts) + len(near) and set(near.tic) <= set(known.tic)
    cls = hosts[hosts.tic.isin(known_hosts.tic)].groupby("tic").tfopwg_disposition.apply(
        lambda s: star_class(s.fillna("none"))).value_counts().to_dict()
    toi_now = f[f.tic.isin(hosts.tic)]   # not in the list of the search, TOI hosts in the table of DISP_DATE

    v = f.verdict.value_counts().to_dict()
    n_ev = f.event_times.fillna("").map(lambda s: len([x for x in str(s).split(";") if x]))
    multi = f[(f.verdict == "repeating") & f.period_guess.notna() & (n_ev >= 3)]

    # confirmed transiting planets without a TOI whose transits are among the events (report.CONFIRMED_LIT, checked
    # there against the published periods), and the one that the cut on deeper dips removed (report.MISSED)
    recovered = f[f.tic.isin(report.CONFIRMED_LIT)]
    assert len(recovered) == len(report.CONFIRMED_LIT) == len(report.RECOVERED) and bool(recovered.known_planet.notna().all())
    assert not set(recovered.tic) & set(toi_now.tic)
    missed = f[f.tic == 245076932]
    assert len(report.MISSED) == 1 and missed.verdict.iloc[0] == "EB (deeper eclipses)" and missed.known_planet.notna().all()

    # the cuts that precede the individual vetting (report.trackb_shortlist, without its three stars set aside by hand)
    x = f[f.verdict.isin(["single", "repeating"]) & ~f.is_toi.astype(bool)]
    longp = (x.verdict == "single") | x.period_guess.isna() | (x.period_guess >= 15)
    bright = x[(x.rp_rearth <= 16) & (x.n_spoc_tce.fillna(0) < 5) & longp & (x.Tmag < 10.5)]

    dv = json.load(open(C / "deep_vet.json"))
    report.PIX_SETTLED = {}   # no exception for the target: its centroid verdict is counted as it stands
    verdict = {int(k): report.deep_verdict(r)[0] for k, r in dv.items() if "error" not in r}
    assert set(verdict) <= set(bright.tic)
    not_vetted = sorted(set(bright.tic) - set(verdict))
    cen = {t: str(report.cv(t).get("verdict", "")) for t in verdict}
    amb = [t for t, s in verdict.items() if s == "ambiguous pixels"]
    unresolved = [t for t in amb if cen[t].startswith("target or")]
    offset = [t for t in amb if cen[t].startswith("offset")]
    assert len(unresolved) + len(offset) == len(amb) and TARGET in unresolved
    passed = [t for t, s in verdict.items() if s == "candidate"]
    kinds = Counter(str(prior.prior(t)["kind"]) for t in passed)
    new = f[f.tic.isin([t for t in passed if prior.prior(t)["kind"] is None])]
    conf_vetted = {t: verdict[t] for t in report.CONFIRMED_LIT if t in verdict}

    kt = [r for r in json.load(open(C / "kelt_targets.json")) if "events" in r]
    assert all(r["tic"] in verdict and prior.prior(r["tic"])["kind"] is None for r in kt)
    ph = {r["tic"]: r for r in json.load(open(C / "period_hunt_singles.json"))}
    with_ffi = [r["tic"] for r in kt if ph[r["tic"]].get("ffi_sectors")]
    assert TARGET in with_ffi

    out = {
        "n_stars_planet_like": int(len(c)),
        "n_in_toi_list_of_search": int(len(known)),
        "n_toi_hosts_in_list": int(len(known_hosts)),
        "n_near_a_toi": int(len(near)), "near_a_toi_max_sep_arcsec": float(near.sep_arcsec.max()),
        "toi_dispositions_date": DISP_DATE,
        "toi_host_class": cls,
        "n_not_in_list": int(len(f)),
        "n_toi_hosts_now_among_them": int(len(toi_now)),
        "n_probable_eclipsing_binary": int(v["EB (deeper eclipses)"]),
        "n_toi_on_neighbour": int(v["TOI on neighbour"]),
        "n_confirmed_transiting_recovered": int(len(recovered)),
        "n_confirmed_removed_by_deeper_dip_cut": int(len(missed)),
        "not_in_list_percentiles_16_50_84": {
            "tmag": pct(f.Tmag), "depth_ppm": pct(f.depth * 1e6), "duration_h": pct(f.t14_h), "radius_rearth": pct(f.rp_rearth)},
        "n_three_or_more_events_on_one_ephemeris": int(len(multi)),
        "their_period_d_percentiles_16_50_84": pct(multi.period_guess),
        "n_bright_after_cuts": int(len(bright)), "n_vetted_bright": int(len(verdict)), "bright_not_vetted": not_vetted,
        "vetted_verdicts": dict(Counter(verdict.values())),
        "n_centroid_unresolved": int(len(unresolved)), "n_centroid_offset_no_source": int(len(offset)),
        "n_pass_on_record": {"community_toi": int(kinds.get("ctoi", 0)), "confirmed_planet": int(kinds.get("confirmed", 0))},
        "n_pass_unreported": int(len(new)),
        "pass_unreported": {
            "n_no_usable_centroid": int(sum(cen[t] == "no usable centroids" for t in new.tic)),
            "tmag_range": [float(new.Tmag.min()), float(new.Tmag.max())],
            "radius_rearth_range": [float(new.rp_rearth.min()), float(new.rp_rearth.max())]},
        "target_radius_rearth_in_search": float(f.rp_rearth[f.tic == TARGET].iloc[0]),
        "confirmed_hosts_vetted": {str(k): s for k, s in conf_vetted.items()},
        "n_unreported_searched_for_more_transits": int(len(kt)), "n_of_them_with_own_photometry_s99_108": int(len(with_ffi)),
    }
    assert sum(out["vetted_verdicts"].values()) == out["n_vetted_bright"]
    assert len(passed) == sum(out["n_pass_on_record"].values()) + out["n_pass_unreported"]
    assert out["pass_unreported"]["radius_rearth_range"][0] > out["target_radius_rearth_in_search"]
    json.dump(out, open(C / "search_summary.json", "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[1] == "--fetch":
        fetch(sys.argv[2])
    else:
        main()
