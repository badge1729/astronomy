"""Verify the fixed regional draw, held-out comparisons, alerts and timing fits."""

import contextlib
import hashlib
import io
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest, fisher_exact


def main():
    root = Path(sys.argv[1])
    key = "region-20261220|"
    frame = pd.read_csv("frame.csv")
    old = pd.read_csv("excluded.csv")
    fr = [i for i in frame.source_id if i not in set(old.source_id)]
    ids = sorted(
        fr, key=lambda v: hashlib.sha256((key + str(v)).encode("ascii")).hexdigest()
    )[:1000]
    q = pd.read_csv("complete.csv")
    if not (ids == q.source_id.to_list()):
        raise ValueError("Check failed: ids==q.source_id.to_list()")
    if not (len(fr) == 6520 and len(q) == q.seq.nunique() == 1000):
        raise ValueError(
            "Check failed: len(fr)==6520 and len(q)==q.seq.nunique()==1000"
        )
    if not (
        (
            q.zt_good
            == (
                (q.z_corr >= 0.35) & (q.z_r2 >= 0.1) & (q.z_test >= 30) & (q.z_n >= 150)
            )
        ).all()
    ):
        raise ValueError(
            "Check failed: (q.zt_good==((q.z_corr>=.35)&(q.z_r2>=.1)&(q.z_test>=30)&(q.z_n>=150))).all()"
        )
    if not (
        (
            q.both == (q.zt_good & q.tess_match_ztf.eq(True) & (q.tess_corr >= 0.15))
        ).all()
    ):
        raise ValueError(
            "Check failed: (q.both==(q.zt_good&q.tess_match_ztf.eq(True)&(q.tess_corr>=.15))).all()"
        )
    flag = (
        q.both
        & (q.group == "distinct")
        & ~q.tess_match_gaia
        & (q.delta_r2 > 0.15)
        & (q.tess_simple_corr > 0.10)
    )
    if not ((flag == q.lead).all()):
        raise ValueError("Check failed: (flag==q.lead).all()")
    print(
        "Random sample",
        len(q),
        "ZTF reliable",
        q.zt_good.sum(),
        "review flags",
        q.lead.sum(),
    )
    print(
        "95 percent Wilson interval",
        binomtest(int(q.lead.sum()), len(q)).proportion_ci(0.95, method="wilson"),
    )
    # The exploratory comparison excludes the two catalog periods >= 35 d.
    long = q.gaia_period.between(4, 35, inclusive="left")
    short = q.gaia_period < 4
    table = [
        [int((q.lead & mask).sum()), int((~q.lead & mask).sum())]
        for mask in (long, short)
    ]
    if table != [[10, 66], [23, 899]] or q.zt_good.sum() != 864 or q.lead.sum() != 34:
        raise ValueError("Period-bin or audit counts have changed")
    print(
        "Flagged by period group",
        table,
        "two-sided Fisher p",
        fisher_exact(table).pvalue,
    )
    leads = pd.read_csv("leads.csv")
    if not (set(q.seq[q.lead]) == set(leads.seq)):
        raise ValueError("Check failed: set(q.seq[q.lead])==set(leads.seq)")
    print(
        "Second sector tests",
        leads.second_corr.notna().sum(),
        "replicated",
        leads.replicated.eq(True).sum(),
    )
    pairs = pd.read_csv("pairfits.csv")
    print("Two-dip candidates passing stricter tests", pairs.checked.sum())
    confirmed = pairs[pairs.checked]
    if not (
        len(confirmed) == 9
        and set(confirmed.seq).issubset(set(leads[leads.replicated.eq(True)].seq))
    ):
        raise ValueError(
            "Check failed: len(confirmed)==9 and set(confirmed.seq).issubset(set(leads[leads.replicated.eq(True)].seq))"
        )
    obs = pd.read_csv("negatives.csv")
    obs = obs[obs.seq.isin(confirmed.seq)]
    if not (len(obs) == 180 and obs.seq.nunique() == 8):
        raise ValueError("Check failed: len(obs)==180 and obs.seq.nunique()==8")
    count = 0
    late_events = set()
    for star, v in obs.groupby("seq"):
        r = confirmed[confirmed.seq == star].iloc[0]
        t = v.t.values
        d = t + 2400000.5 - r.epoch
        phase = lambda x: abs(x - r.P_ZTF * np.rint(x / r.P_ZTF))
        if not (np.all((phase(d) < r.wa) | (phase(d - r.offset) < r.wb))):
            raise ValueError(
                "Check failed: np.all((phase(d)<r.wa)|(phase(d-r.offset)<r.wb))"
            )
        late = t > np.load("phot/z%d.npy" % star)[:, 0].max() + 0.1
        for kind, shift, width in [("A", 0, r.wa), ("B", r.offset, r.wb)]:
            active = late & (phase(d - shift) < width)
            late_events.update(
                (star, kind, int(n)) for n in np.rint((d[active] - shift) / r.P_ZTF)
            )
        if not (np.array_equal(late, v.later.values)):
            raise ValueError("Check failed: np.array_equal(late,v.later.values)")
        count += late.sum()
    if not (count == 35 and obs[obs.later].seq.nunique() == 6):
        raise ValueError("Check failed: count==35 and obs[obs.later].seq.nunique()==6")
    print(
        "All 180 negative detections in the shortlist match, including 35 later observations."
    )
    if len(late_events) != 28:
        raise ValueError("Unexpected number of distinct late eclipses")
    ref = pd.read_csv("TIC235443083-times.csv")
    if not (len(ref[ref.good]) == 42 and ref.sector.nunique() == 4):
        raise ValueError(
            "Check failed: len(ref[ref.good])==42 and ref.sector.nunique()==4"
        )
    s = pd.read_csv("clock413.csv").iloc[0]
    if not (abs(s.P_tess - 3.19808786) < 1.0e-7):
        raise ValueError("Check failed: abs(s.P_tess-3.19808786)<1.e-7")
    if not ((pd.read_csv("holdout.csv")["drop"] > 0).all()):
        raise ValueError("Check failed: (pd.read_csv('holdout.csv')['drop']>0).all()")
    b = pd.read_csv("legacy.csv")
    ps = b[(b.survey == "PS1") & (b.expected > 0.02)]
    if not (
        len(ps) == 4
        and ps.controls.min() >= 25
        and ((ps.dm - ps.expected).abs() < 0.02).all()
    ):
        raise ValueError(
            "Check failed: len(ps)==4 and ps.controls.min()>=25 and ((ps.dm-ps.expected).abs()<.02).all()"
        )
    g = pd.read_csv("neighbors.csv")
    if not ((g[g.gaia_dr4 == 3355808585757709440].median_core.abs() < 0.013).all()):
        raise ValueError(
            "Check failed: (g[g.gaia_dr4==3355808585757709440].median_core.abs()<.013).all()"
        )
    print("Three archival follow-ups and highlighted timing fit checked.")
    if "--full" in sys.argv:
        from adjudicate import compare

        rows = pd.read_csv("reference.csv").set_index("seq")
        for record in q.itertuples():
            v = compare(record.seq, rows.loc[record.seq])
            if not (
                v is not None
                and v["group"] == record.group
                and v["zt_good"] == record.zt_good
                and v["both"] == record.both
            ):
                raise ValueError(
                    "Check failed: v is not None and v['group']==record.group and v['zt_good']==record.zt_good and v['both']==record.both"
                )
            for col in ["z_r2", "z_corr", "tess_corr", "delta_r2"]:
                if not (
                    np.isclose(
                        getattr(record, col),
                        v.get(col, np.nan),
                        equal_nan=True,
                        atol=0.00001,
                    )
                ):
                    raise ValueError(
                        "Check failed: np.isclose(getattr(record,col),v.get(col,np.nan),equal_nan=True,atol=.00001)"
                    )
        print("Held-out scores recomputed from both survey series for all draws.")

    # Compare public tables and recompute the review decisions before any refit writes results.
    if leads.replicated.eq(True).sum() != 28 or leads.second_corr.notna().sum() != 33:
        raise ValueError("Unexpected second-sector recovery")
    public = pd.read_csv(root / "catalog/audit.csv")
    review = pd.read_csv(root / "catalog/review.csv")
    if public.Gaia_DR4_ID.to_list() != (
        "Gaia DR4 " + q.source_id.astype(str)
    ).to_list() or not np.array_equal(public.lead, q.lead):
        raise ValueError("Exported audit does not match the sample")
    if set(review.seq) != set(leads.seq) or set(
        review[review.checked.eq(True)].seq
    ) != set(confirmed.seq):
        raise ValueError("Exported review differs from selection")
    import clock413
    import paired
    import replicate

    with contextlib.redirect_stdout(io.StringIO()):
        replicate.independent()
        replicate.refit()
        paired.run()
        clock413.run()
    rerun = pd.read_csv("leads.csv")
    new = pd.read_csv("pairfits.csv")
    if set(rerun[rerun.replicated.eq(True)].seq) != set(
        leads[leads.replicated.eq(True)].seq
    ):
        raise ValueError("Second-sector results changed")
    if set(new[new.checked].seq) != set(confirmed.seq) or set(new.seq) != set(
        pairs.seq
    ):
        raise ValueError("Two-eclipse shortlist changed")
    for df in [pairs, review[review.seq.isin(pairs.seq)]]:
        if not np.allclose(
            new.set_index("seq").loc[df.seq].P_ZTF, df.P_ZTF, rtol=0, atol=2e-7
        ):
            raise ValueError("Refitted period changed")
    clock = pd.read_csv("clock413.csv").iloc[0]
    if abs(clock.P_tess - s.P_tess) > 1e-7 or clock.times != 42:
        raise ValueError("Four-sector timing regression")
    print("Refits reproduced | 28 repeats, 9 two-eclipse systems, 42 timings.")
    if "--full" in sys.argv:
        search_again(
            q if "--all-peaks" in sys.argv else confirmed, "--all-peaks" in sys.argv
        )


def search_again(rows, entire_sample):
    from blind import getpeaks, optimize

    total = 0
    for idx, i in enumerate(rows.seq):
        for tag, folder, key in [
            ("z", "blindz", "f"),
            ("t", "blindt", "f"),
            ("b", "second", "frequency"),
        ]:
            path = Path(folder) / f"{i}.json"
            if not path.exists():
                if tag != "b" or not entire_sample:
                    raise FileNotFoundError(path)
                continue
            saved = json.loads(path.read_text())
            if key not in saved:
                if not entire_sample:
                    raise ValueError(f"No peak for {i}")
                continue
            b = np.load(f"phot/{tag}{i}.npy", allow_pickle=False)
            if tag == "z":
                t, y, e = b[b[:, 4] == 0, :3].T
            else:
                t, y = b[:, :2].T
                e = np.ones(len(t))
            freqs, _, _ = getpeaks(t, y, e, tag != "z")
            peak, _ = optimize(t, y, e, freqs, tag != "z")
            if not np.isclose(peak, saved[key], atol=1.0e-9, rtol=0, equal_nan=True):
                raise ValueError(f"Changed peak {tag}{i}")
            total += 1
        if entire_sample and (idx + 1) % 100 == 0:
            print("Searched", idx + 1, flush=True)
    if not entire_sample and total != 27:
        raise ValueError("Expected 27 independent peak recalculations")
    print(f"Reproduced {total} stored frequency estimates from reduced photometry.")


if __name__ == "__main__":
    main()
