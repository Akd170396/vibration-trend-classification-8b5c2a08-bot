"""Vibration trend classification and onset estimation.

Reads every ``*.in`` JSON case in ``$MAKEFUN_INPUT_DIR`` (default ``/input``)
and writes the matching ``*.out`` JSON ``{"label": ..., "onset_time": ...}``
to ``$MAKEFUN_OUTPUT_DIR`` (default ``/output``).

Method (log-amplitude domain, all medians for robustness):
  1. floor detection -- inactive periods log low floor readings; the
     largest ratio gap in the sorted values below the 70th percentile
     separates them (with a veto for a genuine early low regime);
  2. glitch removal -- a reading is a glitch only if it deviates >2x from
     BOTH its two nearest predecessors and its two nearest successors, so
     genuine steps and short spikes survive;
  3. rules A/B -- fewer than 15 active readings, or an active span under
     14 days, means insufficient_data;
  4. baseline -- kernel-mode level of the first 25% of the span; the
     detection threshold also clears the baseline's own high mode
     (bimodal operating levels), after trimming transient outliers;
  5. scan -- first 5-day forward median above threshold that persists
     (level 14-28 days later still elevated, or a spike-like sustained
     elevation) and verifies (21-day post vs pre level, 7-day for a
     short spike, or 42-day for a slow gradual rise); a conservative
     rate-spike refinement sharpens abrupt onsets, and a gentle
     sustained rise has its onset backtracked by extrapolating the
     fitted trend line to the baseline level;
  6. shape -- peak (max 5-day rolling median) vs late level separates
     spike_recovery (peak then full recovery), sustained_rise (late still
     climbing, judged against the total departure as well as absolutely)
     and step_stable (flat plateau); a step or rise must leave the late
     level persistently above baseline, so a fully decayed transient is
     no_change. A sparse-sampling spike (too few binned points for the
     scan) is caught from the raw readings: >=2 consecutive elevated
     readings with recovery afterwards;
  7. rule C -- a clear upward departure only at the very end, with 2-5
     elevated readings inside 7 days, is insufficient_data.

Standard library only, deterministic, fast (0.1-0.3 s for 30000 readings).
"""
import math, statistics
from bisect import bisect_left, bisect_right

def med(a):
    return statistics.median(a)

def pct(a, p):
    s = sorted(a); n = len(s)
    if n == 1:
        return s[0]
    h = (n - 1) * p; lo = int(h); hi = min(lo + 1, n - 1); f = h - lo
    return s[lo] * (1 - f) + s[hi] * f

def detect_floor(t, v, thr=1.5):
    s = sorted(v); n = len(s); p70 = s[int(0.70 * n)]
    cands = []
    for i in range(n - 1):
        if s[i + 1] > p70:
            break
        if s[i] <= 0:
            continue
        cands.append((s[i + 1] / s[i], i))
    cands.sort(reverse=True)
    for ratio, idx in cands:
        if ratio < thr:
            break
        U = s[idx + 1:]
        if len(U) < 10:
            continue
        if s[idx] >= 0.4 * med(U):
            continue
        L = [(tt, xx) for tt, xx in zip(t, v) if xx <= s[idx]]
        Upts = [(tt, xx) for tt, xx in zip(t, v) if xx > s[idx]]
        if L and max(tt for tt, _ in L) < min(tt for tt, _ in Upts):
            uspan = max(tt for tt, _ in Upts) - min(tt for tt, _ in Upts)
            if uspan >= 14 and len(U) >= 7 and s[idx] > 0.25:
                continue
        return s[idx]
    return None

def detect_glitches(t, v):
    """A reading is a glitch only if it deviates >2x from BOTH the median of
    the 2 nearest readings before it AND the median of the 2 nearest after
    it. This survives steps (a post-step reading agrees with its successors)
    and is not corrupted by neighbouring glitches."""
    n = len(t); lv = [math.log(x) for x in v]; gl = set()
    lg2 = math.log(2.0)
    for i in range(n):
        pre = [lv[j] for j in range(max(0, i - 2), i)]
        post = [lv[j] for j in range(i + 1, min(n, i + 3))]
        devs = []
        if len(pre) >= 1:
            devs.append(abs(lv[i] - med(pre)))
        if len(post) >= 1:
            devs.append(abs(lv[i] - med(post)))
        if len(devs) == 2 and min(devs) > lg2:
            gl.add(i)
        elif len(devs) == 1 and devs[0] > lg2 and (len(pre) + len(post)) >= 2:
            gl.add(i)
    return gl

def kernel_mode(vals, half=0.12):
    """Densest +/-half neighbourhood (log space); median of its members.
    Sorted + two-pointer sliding window: O(n log n)."""
    s = sorted(vals); n = len(s)
    best_lo = 0; best_hi = 0; best_cnt = 0
    j = 0
    for i in range(n):
        if j < i:
            j = i
        while j + 1 < n and s[j + 1] - s[i] <= 2 * half:
            j += 1
        cnt = j - i + 1
        if cnt > best_cnt:
            best_cnt = cnt; best_lo = i; best_hi = j
    return med(s[best_lo:best_hi + 1])

def bin_series(ct, ly, width=1.0):
    """Daily bins: median log-value per bin, bin time = median reading time.
    Collapses dense end bursts; keeps the time structure."""
    bt = []; by = []
    n = len(ct); i = 0
    t0 = ct[0]
    while i < n:
        j = i
        b = int((ct[i] - t0) // width)
        vals = []; times = []
        while j < n and int((ct[j] - t0) // width) == b:
            vals.append(ly[j]); times.append(ct[j]); j += 1
        bt.append(med(times)); by.append(med(vals))
        i = j
    return bt, by

def win_med(bt, by, lo, hi, min_n=2):
    """Median of by for bt in [lo, hi); None if fewer than min_n points."""
    l = bisect_left(bt, lo); r = bisect_left(bt, hi)
    if r - l < min_n:
        return None
    return med(by[l:r])

def _fwd_med(bt, by, t0, days):
    m = win_med(bt, by, t0, t0 + days)
    if m is not None:
        return m
    # sparse sampling: widen the window (up to 2x) to gather readings
    return win_med(bt, by, t0, t0 + 2 * days)

def classify(t, v):
    fl = detect_floor(t, v)
    act = [(tt, xx) for tt, xx in zip(t, v) if fl is None or xx > fl]
    at = [a for a, _ in act]; av = [b for _, b in act]
    if len(act) < 15 or (at[-1] - at[0]) < 14:
        return ("insufficient_data", None)
    gl = detect_glitches(at, av)
    rt = [tt for j, tt in enumerate(at) if j not in gl]
    rv = [xx for j, xx in enumerate(av) if j not in gl]
    if len(rt) < 10:
        return ("insufficient_data", None)
    ry = [math.log(x) for x in rv]
    # binned series for the level-based scan/shape
    bt, by = bin_series(rt, ry, 1.0)
    span = rt[-1] - rt[0]
    # baseline: first 25% of span (extend to 40% if <6 bins)
    t_base_end = rt[0] + 0.25 * span
    base_idx = [i for i, tt in enumerate(bt) if tt < t_base_end]
    if len(base_idx) < 6:
        t_base_end = rt[0] + 0.40 * span
        base_idx = [i for i, tt in enumerate(bt) if tt < t_base_end]
    if len(base_idx) < 3:
        base_idx = list(range(min(6, len(bt))))
    base_vals = [by[i] for i in base_idx]
    L0 = kernel_mode(base_vals)
    fwd5 = []
    for i in base_idx:
        m = _fwd_med(bt, by, bt[i], 5.0)
        if m is not None:
            fwd5.append(m)
    if len(fwd5) >= 3:
        delta = max(0.15, 0.7 * (pct(fwd5, 0.90) - pct(fwd5, 0.10)))
    else:
        delta = 0.15
    delta = min(delta, 0.30)
    # threshold must also clear the baseline's own high mode (bimodal
    # operating levels / cycle peaks), else the high mode looks like a step;
    # trim clear transient outliers (beyond +/-0.25 log of L0) before p75,
    # so a restart transient in a small baseline window cannot inflate it
    base_trim = [x for x in base_vals if abs(x - L0) <= 0.25]
    if len(base_trim) < 3:
        base_trim = base_vals
    base_p75 = pct(base_trim, 0.75)
    thr = max(L0 + delta, base_p75 + 0.08)
    # candidate triggers in time order; try each until one verifies as a change
    for i in range(len(bt)):
        t0 = bt[i]
        # confirmation gates on RAW reading counts (rules: >=6 before onset
        # spanning >=10d, >=7 at/after onset spanning >=14d)
        pi = bisect_left(rt, t0)
        if pi < 6 or (rt[pi - 1] - rt[0]) < 10:
            continue
        if (len(rt) - pi) < 7 or (rt[-1] - t0) < 14:
            continue
        fm = _fwd_med(bt, by, t0, 5.0)
        if fm is None or fm <= thr:
            continue
        # persistence: (a) level 14-28d later still elevated, or (b) spike-like sustained elevation
        pers = win_med(bt, by, t0 + 14, t0 + 28, min_n=3)
        if pers is None:
            pers = win_med(bt, by, t0 + 14, bt[-1] + 1e-9, min_n=3)
        ok_a = pers is not None and pers > L0 + delta / 3.0
        el = bisect_left(bt, t0); er = bisect_left(bt, t0 + 14)
        elev = [(bt[k], by[k]) for k in range(el, er) if by[k] > L0 + delta / 2.0]
        ok_b = (len(elev) >= 5 and elev[-1][0] - elev[0][0] >= 2.5
                and _fwd_med(bt, by, t0, 7.0) is not None
                and _fwd_med(bt, by, t0, 7.0) > thr)
        if not (ok_a or ok_b):
            continue
        # D2 rate-spike refinement (conservative)
        onset = t0
        lo_k = bisect_left(bt, t0 - 7); hi_k = bisect_right(bt, t0 + 7)
        best = None; rates = []
        for k in range(lo_k, hi_k):
            tk = bt[k]
            a = win_med(bt, by, tk - 3.0, tk); b = win_med(bt, by, tk, tk + 3.0)
            if a is None or b is None:
                continue
            r = (b - a) / 3.0
            rates.append(r)
            if r > 0 and (best is None or r > best[0]):
                best = (r, k)
        if best is not None:
            med_rate = pct([abs(r) for r in rates], 0.25) if rates else 0
            if best[0] > 0.15 and best[0] > 6.0 * (med_rate + 0.01):
                k = best[1]
                onset = (bt[k - 1] + bt[k]) / 2.0 if k > 0 else bt[k]
        # verification: 21d post level vs 21d pre level; a short spike does
        # not move a 21d median, so also accept a 7d post level elevation
        pre21 = win_med(bt, by, onset - 21, onset, min_n=3)
        post21 = win_med(bt, by, onset, onset + 21, min_n=3)
        if pre21 is None or post21 is None:
            continue
        ok_ver = post21 - pre21 > delta * 0.8
        if not ok_ver:
            pre7 = win_med(bt, by, onset - 7, onset, min_n=3)
            post7 = win_med(bt, by, onset, onset + 7, min_n=3)
            ok_ver = (pre7 is not None and post7 is not None
                      and post7 - pre7 > delta * 0.8)
        if not ok_ver:
            # Slow gradual rises move a 21d median only slightly, so a
            # 42d window separates a genuine slow rise from baseline
            # noise (a 42d pre/post median gap of 42*r needs r > ~0.003).
            pre42 = win_med(bt, by, onset - 42, onset, min_n=3)
            post42 = win_med(bt, by, onset, onset + 42, min_n=3)
            ok_ver = (pre42 is not None and post42 is not None
                      and post42 - pre42 > delta * 0.8)
        if not ok_ver:
            # Even slower rises need a still longer window (an 84d
            # pre/post median gap is 84*r, so r > ~0.0014 verifies).
            pre84 = win_med(bt, by, onset - 84, onset, min_n=3)
            post84 = win_med(bt, by, onset, onset + 84, min_n=3)
            ok_ver = (pre84 is not None and post84 is not None
                      and post84 - pre84 > delta * 0.8)
        if not ok_ver:
            continue
        res = shape(bt, by, onset, L0, delta)
        if res[0] == "sustained_rise":
            refined = refine_slow_onset(bt, by, onset, L0, delta, rt)
            if refined != onset:
                res = ("sustained_rise", refined)
        if res[0] in ("sustained_rise", "step_stable", "spike_recovery"):
            return res
        # shape said no_change/insufficient -> keep scanning for a later change
    spike = find_sparse_spike(rt, ry, L0, delta)
    if spike is not None:
        return spike
    return check_rule_C(rt, rv, ry, bt, by, L0, delta)

def find_sparse_spike(rt, ry, L0, delta):
    """Detect a short multi-reading spike that sparse sampling hides
    from the binned scan: a cluster of >=2 consecutive elevated raw
    readings (each above L0 + delta) spanning >=1 day, with the level
    returning toward baseline afterwards. A single elevated reading is
    indistinguishable from a glitch and never qualifies. Onset is the
    midpoint between the last pre-cluster reading and the first
    elevated reading when that gap is under 7 days."""
    n = len(rt)
    if n < 15:
        return None
    thr = L0 + delta
    i = 0
    while i < n:
        if ry[i] <= thr:
            i += 1
            continue
        j = i
        while j + 1 < n and ry[j + 1] > thr:
            j += 1
        if j - i + 1 >= 2 and rt[j] - rt[i] >= 1.0:
            # confirmation gates: >=6 readings before the cluster
            # spanning >=10 days
            if i >= 6 and (rt[i - 1] - rt[0]) >= 10:
                # recovery: >=5 readings over >=14 days after the
                # cluster, median level back near baseline
                rec = [(tt, y) for tt, y in zip(rt, ry)
                       if rt[j] < tt <= rt[j] + 28]
                # a restart transient peaks at its first reading and
                # decays at once; a genuine spike rises to its peak or
                # still holds >=60% of its peak excess a day after it
                pk = max(range(i, j + 1), key=lambda k: ry[k])
                sustained = (pk > i or any(
                    rt[k] - rt[pk] >= 1.0
                    and ry[k] - L0 >= 0.6 * (ry[pk] - L0)
                    for k in range(pk + 1, j + 1)))
                if (len(rec) >= 5 and (rec[-1][0] - rec[0][0]) >= 14
                        and med([y for _, y in rec]) < L0 + delta / 2.0
                        and sustained):
                    onset = rt[i]
                    if i > 0 and (rt[i] - rt[i - 1]) < 7:
                        onset = (rt[i - 1] + rt[i]) / 2.0
                    return ("spike_recovery", onset)
        i = j + 1
    return None

def _fit_line(ts, ys):
    """Least-squares (slope, intercept); None when too few points."""
    n = len(ts)
    if n < 5:
        return None
    mt = sum(ts) / n; my = sum(ys) / n
    den = sum((t - mt) ** 2 for t in ts)
    if den <= 0:
        return None
    sl = sum((t - mt) * (y - my) for t, y in zip(ts, ys)) / den
    return sl, my - sl * mt

def _walkback_onset(bt, by, onset, L0, eps):
    """Walk back from `onset` over binned medians to the foot of the
    rise: the first bin, going backward, after three consecutive bins
    whose 5-day forward median sits below L0 + eps. Returns that bin
    time, or None if no sustained drop into baseline is found."""
    k0 = bisect_left(bt, onset)
    below = 0
    for k in range(k0, -1, -1):
        fm = _fwd_med(bt, by, bt[k], 5.0)
        if fm is not None and fm < L0 + eps:
            below += 1
            if below >= 3:
                return bt[k + 1]
        else:
            below = 0
    return None

def refine_slow_onset(bt, by, onset, L0, delta, rt):
    """Backtrack the onset of a gentle sustained rise.

    A slow linear rise only crosses the detection threshold long after
    the baseline first departs, so the trigger time is far too late.
    When the post-onset slope is gentle, extrapolate the fitted trend
    line back to the baseline level. The delay gate (>7 days) leaves
    sharp rises untouched: their trigger is already on time, and
    backtracking one would push the onset into baseline noise.
    A kink between the first and second 21-day windows (two-stage
    rise) falls back to the departure slope of the first window.
    """
    w1 = [(t, y) for t, y in zip(bt, by) if onset <= t <= onset + 21]
    f1 = _fit_line([t for t, _ in w1], [y for _, y in w1])
    if f1 is None or f1[0] <= 0:
        return onset
    s1, a1 = f1
    w2 = [(t, y) for t, y in zip(bt, by) if onset + 21 < t <= onset + 42]
    f2 = _fit_line([t for t, _ in w2], [y for _, y in w2])
    if (f2 is not None and f2[0] > 0 and s1 < 2.0 * f2[0]
            and f2[0] < 2.0 * s1):
        wall = [(t, y) for t, y in zip(bt, by) if onset <= t <= onset + 42]
        fall = _fit_line([t for t, _ in wall], [y for _, y in wall])
        slope, inter = fall if fall is not None else (s1, a1)
    else:
        # Kinked or decelerating trend: the departure slope of the
        # first window extrapolates the foot of the rise best.
        slope, inter = s1, a1
    if slope <= 0 or slope >= 0.02:
        return onset
    level0 = inter + slope * onset
    delay = (level0 - L0) / slope
    if delay <= 7:
        return onset
    new = onset - min(delay, max(60.0, min(120.0, 0.25 * (rt[-1] - onset))))
    # Sanity floor: a linear extrapolation overshoots badly on a
    # concave (decelerating) rise, whose fitted line sits above the
    # curve at the foot. If a walk back to the baseline places the
    # foot far later than the extrapolation, trust the walk-back
    # (minus a small slack) instead.
    wb = _walkback_onset(bt, by, onset, L0, max(0.015, 0.1 * delta))
    if wb is not None and wb - new > 10:
        new = wb - 2.0
    # confirmation gates must still hold at the refined onset
    pi = bisect_left(rt, new)
    if pi < 6 or (rt[pi - 1] - rt[0]) < 10:
        return onset
    if (len(rt) - pi) < 7 or (rt[-1] - new) < 14:
        return onset
    return new

def shape(ct, ly, onset, L0, delta):
    t_end = ct[-1]; pspan = t_end - onset
    if pspan < 14:
        return ("insufficient_data", None)
    post = [(tt, y) for tt, y in zip(ct, ly) if tt >= onset]
    pre = [y for tt, y in zip(ct, ly) if tt < onset]
    if len(post) < 7 or len(pre) < 6:
        return ("insufficient_data", None)
    L0b = med(pre)
    # peak: max of 5-day rolling medians over the post-onset period
    # (quartile medians dilute a short spike when onset is slightly early)
    peak = None
    for j, (tt0, _) in enumerate(post):
        l = bisect_left(ct, tt0); r = bisect_left(ct, tt0 + 5.0)
        if r - l >= 3:
            m = med(ly[l:r])
            if peak is None or m > peak:
                peak = m
    if peak is None:
        qs = []
        for qi in range(4):
            lo = onset + pspan * qi / 4.0; hi = onset + pspan * (qi + 1) / 4.0
            seg = [y for tt, y in post if lo <= tt < hi or (qi == 3 and tt == t_end)]
            if seg:
                qs.append(med(seg))
        if not qs:
            return ("no_change", None)
        peak = max(qs)
    e_seg = [y for tt, y in post if onset + 0.10 * pspan <= tt < onset + 0.35 * pspan]
    l_seg = [y for tt, y in post if tt >= onset + 0.75 * pspan]
    early = med(e_seg) if e_seg else med([y for _, y in post[:max(3, len(post) // 4)]])
    late = med(l_seg) if l_seg else med([y for _, y in post[-max(3, len(post) // 4):]])
    dep = peak - L0b
    if dep <= max(0.12, delta * 0.8):
        return ("no_change", None)
    if peak - late > 0.30 and late - L0b < 0.35:
        return ("spike_recovery", onset)
    # A step or a rise must leave the late level persistently above
    # the baseline: a brief excursion that has fully decayed (a restart
    # transient) is no change, not a step.
    if late - L0b <= max(0.12, delta * 0.8):
        return ("no_change", None)
    # A slow rise climbs only a little in absolute terms between the
    # early and late post-onset segments, so judge the climb relative
    # to the total departure as well as absolutely.
    if late - early > 0.25 or (dep > 0.20 and late - early > 0.15 * dep):
        return ("sustained_rise", onset)
    return ("step_stable", onset)

def check_rule_C(rt, rv, ry, bt, by, L0, delta):
    n = len(rt)
    base = med(ry[:-8]) if n > 10 else L0
    for k in range(2, 6):
        tail = ry[-k:]
        if all(y - base > 0.15 for y in tail):
            # max 7-day rolling median of the pre-tail series (binned)
            mx = -1e9
            pre_end = rt[-k - 1]
            for i in range(len(bt)):
                if bt[i] > pre_end:
                    break
                m = win_med(bt, by, bt[i], min(bt[i] + 7, pre_end + 1e-9))
                if m is not None:
                    mx = max(mx, m)
            if med(tail) > mx + 0.10:
                t_first = rt[-k]; t_last = rt[-1]; t_prev = rt[-k - 1]
                if (t_last - (t_prev + t_first) / 2.0) < 7:
                    return ("insufficient_data", None)
    return ("no_change", None)


# ---------------------------------------------------------------------------
# Entry point: harness I/O
# ---------------------------------------------------------------------------
import json
import os
import sys


def solve_case(data):
    """Classify one case dict {"timestamps": [...], "values": [...]}."""
    try:
        ts = [float(x) for x in data["timestamps"]]
        vs = [float(x) for x in data["values"]]
    except Exception:
        return {"label": "insufficient_data", "onset_time": None}
    if len(ts) < 4 or len(ts) != len(vs):
        return {"label": "insufficient_data", "onset_time": None}
    pairs = sorted(zip(ts, vs))
    ts = [p[0] for p in pairs]
    vs = [p[1] for p in pairs]
    if any((not math.isfinite(x)) or x <= 0 for x in vs):
        return {"label": "insufficient_data", "onset_time": None}
    if any((not math.isfinite(x)) for x in ts):
        return {"label": "insufficient_data", "onset_time": None}
    label, onset = classify(ts, vs)
    if onset is not None:
        onset = round(float(onset), 4)
    return {"label": label, "onset_time": onset}


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    names = sorted(os.listdir(in_dir))
    for name in names:
        if not name.endswith(".in"):
            continue
        in_path = os.path.join(in_dir, name)
        out_path = os.path.join(out_dir, name[:-3] + ".out")
        try:
            with open(in_path, "r", encoding="utf-8") as f:
                data = json.load(f)
            result = solve_case(data)
        except Exception:
            result = {"label": "insufficient_data", "onset_time": None}
        with open(out_path, "w", encoding="utf-8") as f:
            json.dump(result, f)
            f.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
