# Copyright 2026 Munim, Inc.
# SPDX-License-Identifier: Apache-2.0
# Made with AI agents working in MV2's name.
"""Frozen grading rules for the AT2023uqm sixth-flare test (PREREGISTRATION.md, 2026-11-26).

Input: the text file returned by the ATLAS forced-photometry server (Shingles et al. 2021) for
RA 347.66257, Dec +34.90306. Standard library only. Usage:

    python grade_atlas.py <atlas_fp.txt> <out.json>
"""
import json
import math
import sys

VERSION = "0.1.0"

# ---------------------------------------------------------------- frozen numbers (PREREGISTRATION.md section 3)
PERIOD = 526.75            # d, observer frame (Wang et al. 2026)
PRED_PEAK1 = 61280.0       # MJD, predicted first peak of flare 6
RISE = 10.0                # d, rise time to first peak (Wang et al. 2026)
PRED_ONSET = PRED_PEAK1 - RISE

MAG5SIG_MIN = 17.5
CHIN_MAX = 10.0
ABS_UJY_MAX = 1.0e5
NIGHT_GAP = 0.3            # d: exposures closer than this form one nightly bin
MIN_EXPOSURES = 2          # per nightly bin

Z_DET = 5.0
N_DET = 3
SPAN_DET = 40.0            # d: the >= 3 significant nights must start a run within 40 d

WINDOWS = {
    # name: (baseline_lo, baseline_hi, search_lo, search_hi)
    "flare4": (60100.0, 60190.0, 60200.0, 60290.0),
    "flare5": (60640.0, 60725.0, 60740.0, 60830.0),
    "flare6": (61000.0, 61215.0, 61220.0, 61345.0),
}

ONSET_EARLY = 61250.0      # onset < this: EARLY
ONSET_LATE = 61290.0       # onset > this: LATE
RUN3_SPAN = 6.0            # d: 3 consecutive nightly bins within 6 d form one amplitude run
R_GROWING = 1.3
R_FAINTER = 0.7

COVER_LO, COVER_HI = 61255.0, 61320.0
COVER_MIN_NIGHTS = 8
GAP_LO, GAP_HI = 61260.0, 61315.0
GAP_MAX = 12.0
DATA_END_MIN = 61320.0


# ---------------------------------------------------------------- parsing and cleaning
def _num(s):
    try:
        x = float(s)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(x) else x


def parse_atlas(text):
    """Rows of an ATLAS forced-photometry text file as dicts. The header line starts with '#'
    (e.g. '###MJD m dm uJy duJy F err chi/N RA Dec x y maj min phi apfit mag5sig Sky Obs')."""
    header = None
    rows = []
    for line in text.splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith("#"):
            cols = s.lstrip("#").split()
            if cols and cols[0].lower() == "mjd":
                header = [c.lower() for c in cols]
            continue
        parts = s.split()
        if header is None:
            header = ["mjd", "m", "dm", "ujy", "dujy", "f", "err", "chi/n", "ra", "dec", "x", "y",
                      "maj", "min", "phi", "apfit", "mag5sig", "sky", "obs"]
        if len(parts) < len(header):
            continue
        r = dict(zip(header, parts))
        rows.append({
            "mjd": _num(r.get("mjd")),
            "ujy": _num(r.get("ujy")),
            "dujy": _num(r.get("dujy")),
            "f": (r.get("f") or "").strip().lower(),
            "err": _num(r.get("err")),
            "chin": _num(r.get("chi/n")),
            "mag5sig": _num(r.get("mag5sig")),
            "obs": r.get("obs", ""),
        })
    return rows


def clean(rows):
    out = []
    for r in rows:
        if r["mjd"] is None or r["ujy"] is None or r["dujy"] is None:
            continue
        if r["f"] not in ("c", "o"):
            continue
        if r["dujy"] <= 0 or abs(r["ujy"]) > ABS_UJY_MAX:
            continue
        if r["err"] is not None and r["err"] != 0:
            continue
        if r["mag5sig"] is not None and r["mag5sig"] < MAG5SIG_MIN:
            continue
        if r["chin"] is not None and r["chin"] > CHIN_MAX:
            continue
        out.append(r)
    return out


def nightly(rows, filt):
    """Inverse-variance weighted nightly bins of one filter: list of (mjd, flux, err, n)."""
    pts = sorted((r["mjd"], r["ujy"], r["dujy"]) for r in rows if r["f"] == filt)
    bins, cur = [], []
    for p in pts:
        if cur and p[0] - cur[-1][0] > NIGHT_GAP:
            bins.append(cur)
            cur = []
        cur.append(p)
    if cur:
        bins.append(cur)
    out = []
    for b in bins:
        if len(b) < MIN_EXPOSURES:
            continue
        w = [1.0 / (e * e) for _, _, e in b]
        sw = sum(w)
        t = sum(wi * p[0] for wi, p in zip(w, b)) / sw
        f = sum(wi * p[1] for wi, p in zip(w, b)) / sw
        out.append((t, f, 1.0 / math.sqrt(sw), len(b)))
    return out


# ---------------------------------------------------------------- statistics
def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return None
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def baseline(bins, lo, hi):
    sel = [b for b in bins if lo <= b[0] <= hi]
    if len(sel) < 3:
        return None
    fl = [b[1] for b in sel]
    b0 = median(fl)
    mad = median([abs(x - b0) for x in fl])
    s_b = 1.4826 * mad
    med_var = median([b[2] ** 2 for b in sel])
    s_extra = math.sqrt(max(0.0, s_b * s_b - med_var))
    return {"level": b0, "robust_sd": s_b, "extra_sd": s_extra, "n": len(sel)}


def excess(bins, base, lo, hi, filt):
    out = []
    for t, f, e, n in bins:
        if lo <= t <= hi:
            sig = math.sqrt(e * e + base["extra_sd"] ** 2)
            ex = f - base["level"]
            out.append({"mjd": t, "excess": ex, "sigma": sig, "z": ex / sig, "f": filt, "n": n})
    return out


def detect(ex):
    """Earliest night N1 with z >= 5 such that >= 3 distinct significant nights fall in [N1, N1 + 40]."""
    nights = sorted({round(x["mjd"]) for x in ex if x["z"] >= Z_DET and x["excess"] > 0})
    for i, n1 in enumerate(nights):
        if sum(1 for n in nights[i:] if n <= n1 + SPAN_DET) >= N_DET:
            first = min(x["mjd"] for x in ex
                        if round(x["mjd"]) == n1 and x["z"] >= Z_DET and x["excess"] > 0)
            return True, first, len(nights)
    return False, None, len(nights)


def runs3(ex_one_filter):
    """Weighted means of 3 consecutive nightly bins spanning <= 6 d: list of (t_mid, mean, sigma)."""
    s = sorted(ex_one_filter, key=lambda x: x["mjd"])
    out = []
    for i in range(len(s) - 2):
        g = s[i:i + 3]
        if g[-1]["mjd"] - g[0]["mjd"] > RUN3_SPAN:
            continue
        w = [1.0 / (x["sigma"] ** 2) for x in g]
        sw = sum(w)
        m = sum(wi * x["excess"] for wi, x in zip(w, g)) / sw
        out.append((g[1]["mjd"], m, 1.0 / math.sqrt(sw)))
    return out


def amplitude(ex_one_filter):
    r = runs3(ex_one_filter)
    if not r:
        return None
    return max(r, key=lambda x: x[1])


def upper_limit(ex_one_filter):
    r = runs3(ex_one_filter)
    if not r:
        return None
    return max(m + 3.0 * s for _, m, s in r)


def timing_label(onset):
    if onset < ONSET_EARLY:
        return "EARLY"
    if onset > ONSET_LATE:
        return "LATE"
    return "ON_SCHEDULE"


def ratio_label(r):
    if r >= R_GROWING:
        return "GROWING"
    if r < R_FAINTER:
        return "FAINTER"
    return "SIMILAR"


def coverage_ok(ex, a5):
    """>= 8 nightly bins (any filter) in [61255, 61320] with sigma <= A5/5 and no gap > 12 d
    across [61260, 61315]."""
    good = sorted({round(x["mjd"], 3) for x in ex
                   if COVER_LO <= x["mjd"] <= COVER_HI and x["sigma"] <= a5 / Z_DET})
    nights = sorted({round(t) for t in good})
    inner = [t for t in good if GAP_LO < t < GAP_HI]
    seq = [GAP_LO] + inner + [GAP_HI]
    max_gap = max(b - a for a, b in zip(seq, seq[1:]))
    return (len(nights) >= COVER_MIN_NIGHTS and max_gap <= GAP_MAX), len(nights), max_gap


# ---------------------------------------------------------------- full grade
def analyse_window(rows, name):
    blo, bhi, slo, shi = WINDOWS[name]
    res = {"window": name, "baseline_mjd": [blo, bhi], "search_mjd": [slo, shi], "filters": {}}
    all_ex = []
    for filt in ("o", "c"):
        bins = nightly(rows, filt)
        base = baseline(bins, blo, bhi)
        if base is None:
            res["filters"][filt] = {"baseline": None}
            continue
        ex = excess(bins, base, slo, shi, filt)
        all_ex.extend(ex)
        amp = amplitude(ex)
        res["filters"][filt] = {"baseline": base, "n_bins": len(ex),
                                "amplitude_3night": (None if amp is None else
                                                     {"t_mid": amp[0], "excess_ujy": amp[1],
                                                      "sigma_ujy": amp[2]}),
                                "upper_limit_3sigma_ujy": upper_limit(ex)}
    det, onset, n_sig = detect(all_ex)
    res["detected"] = det
    res["onset_mjd"] = onset
    res["n_significant_nights"] = n_sig
    res["excess_rows"] = sorted(all_ex, key=lambda x: x["mjd"])
    return res


def amp_filter(w5, w6):
    """o band if both flare-5 and flare-6 windows have a 3-night amplitude in o, else c."""
    for f in ("o", "c"):
        a = w5["filters"].get(f, {}).get("amplitude_3night")
        b = w6["filters"].get(f, {})
        if a and b.get("baseline") is not None and b.get("n_bins", 0) >= 3:
            return f
    return None


def grade(text):
    rows = clean(parse_atlas(text))
    out = {"version": VERSION, "n_clean_rows": len(rows),
           "data_end_mjd": max((r["mjd"] for r in rows), default=None)}
    w = {k: analyse_window(rows, k) for k in WINDOWS}
    out["windows"] = w
    out["gate_g0_data_reach"] = bool(out["data_end_mjd"] and out["data_end_mjd"] >= DATA_END_MIN)
    out["gate_g1_controls"] = bool(w["flare4"]["detected"] and w["flare5"]["detected"])
    if not (out["gate_g0_data_reach"] and out["gate_g1_controls"]):
        out["outcome"] = "UNGRADABLE"
        return out
    f = amp_filter(w["flare5"], w["flare6"])
    out["amplitude_filter"] = f
    a5 = w["flare5"]["filters"][f]["amplitude_3night"]["excess_ujy"] if f else None
    out["flare5_amplitude_ujy"] = a5
    if w["flare6"]["detected"]:
        out["timing"] = timing_label(w["flare6"]["onset_mjd"])
        a6 = w["flare6"]["filters"][f]["amplitude_3night"] if f else None
        if a6 and a5 and a5 > 0:
            out["ratio_6_to_5"] = a6["excess_ujy"] / a5
            out["brightness"] = ratio_label(out["ratio_6_to_5"])
        else:
            out["brightness"] = "NO_RATIO"
        out["outcome"] = "FLARE6_SEEN"
        return out
    ok, n_nights, max_gap = coverage_ok(w["flare6"]["excess_rows"], a5) if a5 else (False, 0, None)
    out["coverage"] = {"ok": ok, "n_good_nights": n_nights, "max_gap_days": max_gap}
    if ok:
        ul = w["flare6"]["filters"][f]["upper_limit_3sigma_ujy"]
        out["upper_limit_3sigma_ujy"] = ul
        out["upper_limit_ratio_to_flare5"] = (ul / a5) if (ul is not None and a5) else None
        out["outcome"] = "FLARE6_MISSING"
    else:
        out["outcome"] = "NOT_COVERED"
    return out


def main(argv):
    with open(argv[1], encoding="utf-8", errors="replace") as fh:
        res = grade(fh.read())
    with open(argv[2], "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=1)
    print("OUTCOME", res["outcome"], res.get("timing", ""), res.get("brightness", ""),
          "ratio=%s" % res.get("ratio_6_to_5", res.get("upper_limit_ratio_to_flare5")))


if __name__ == "__main__":
    main(sys.argv)
