"""Vibration trend classification and onset estimation.

Reads one irregularly sampled vibration series per .in file in
MAKEFUN_INPUT_DIR (default /input) and writes one JSON line per matching
.out file in MAKEFUN_OUTPUT_DIR (default /output), using the same stem.

Input:  {"timestamps": [...], "values": [...]}  (4..30000 readings,
times strictly increasing elapsed days in [0, 3650], values positive).
Output: {"label": <one of the five labels>, "onset_time": <number|null>}.

Method (standard library only, deterministic):
  1. Drop low inactive-floor readings (below 10% of the 90th percentile
     of values); isolated low glitches go with them. What remains is the
     active series.
  2. Rules A/B: fewer than 15 active readings, or an active span under
     14 days, is insufficient_data.
  3. Changepoint scan in log space. A sliding pre-window (last 25 active
     readings) gives a baseline median and quartiles; a candidate onset
     fires when the next 6 readings sit clearly above the pre-window's
     75th percentile (threshold adapts to the pre-window's IQR, so a
     bimodal recurring-level baseline needs a genuinely larger departure)
     and the elevation persists into the following window (unless the
     immediate window is a very strong peak, which a fast-recovering
     spike may be). A candidate is rejected when the next readings keep
     returning to the old level (a recurring operating level, not a shift).
  4. Onset is refined to the first reading that itself rises above the
     local baseline (median of the 10 readings before the trigger) with
     the following readings staying above it, searching back at most
     10 days; the reported onset is the midpoint of the two readings
     bracketing the departure, so an onset inside a sampling gap is the
     gap midpoint.
  5. Shape of the post-onset series decides the label: a peak (rolling
     5-reading median) that falls back well below its height is a
     spike_recovery; a series still rising through its last quarter is a
     sustained_rise; otherwise it is a step_stable plateau.
  6. Rule C: if no confirmed change exists and only 2-5 elevated
     readings trail at the very end (under 7 days from the departure
     midpoint to the last reading), that is insufficient_data, not a
     change. Anything else judgeable with no departure is no_change.
"""

import json
import math
import os
import statistics

LABELS = ("sustained_rise", "step_stable", "spike_recovery",
          "no_change", "insufficient_data")


def _median_sorted(s):
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    return s[m] if n % 2 else 0.5 * (s[m - 1] + s[m])


def _quantile_sorted(s, q):
    n = len(s)
    if n == 0:
        return 0.0
    idx = q * (n - 1)
    lo = int(idx)
    hi = min(n - 1, lo + 1)
    f = idx - lo
    return s[lo] * (1.0 - f) + s[hi] * f


def _insufficient():
    return {"label": "insufficient_data", "onset_time": None}


def classify(timestamps, values):
    n = len(timestamps)
    if n < 4:
        return _insufficient()
    ordered = sorted(values)
    p90 = ordered[int(0.9 * (n - 1))]
    floor = 0.1 * p90
    active = [(tt, vv) for tt, vv in zip(timestamps, values) if vv >= floor]
    if len(active) < 15:
        return _insufficient()
    at = [a[0] for a in active]
    if at[-1] - at[0] < 14.0:
        return _insufficient()
    y = [math.log(a[1]) for a in active]
    m = len(active)

    # --- changepoint scan ---------------------------------------------
    import bisect
    width = 6
    pre_span = 25
    pre = sorted(y[:10])
    onset_k = None
    for k in range(10, m - 6):
        pre_med = _median_sorted(pre)
        pre_q25 = _quantile_sorted(pre, 0.25)
        pre_q75 = _quantile_sorted(pre, 0.75)
        iqr = pre_q75 - pre_q25
        post = y[k:k + width]
        post_med = _median_sorted(sorted(post))
        thr = max(0.12, 0.5 * iqr)
        if post_med - pre_q75 > thr and post_med - pre_med > 0.15:
            above = sum(1 for x in post if x > pre_q75)
            if (above >= 0.6 * len(post) and at[-1] - at[k] >= 14.0
                    and at[k - 1] - at[0] >= 10.0):
                nxt = y[k:k + 8]
                low = sum(1 for x in nxt if x <= pre_q75)
                if low < 2:
                    # Persistence: the following window must stay
                    # elevated, unless the immediate window is a very
                    # strong peak (a genuine spike may recover within a
                    # few readings).
                    post2 = y[k + width:k + 2 * width]
                    if post_med - pre_q75 > 0.5 or len(post2) < 3:
                        onset_k = k
                        break
                    if _median_sorted(sorted(post2)) - pre_q75 > 0.03:
                        onset_k = k
                        break
        bisect.insort(pre, y[k])
        if len(pre) > pre_span:
            idx = bisect.bisect_left(pre, y[k - pre_span])
            pre.pop(idx)

    if onset_k is not None:
        k = onset_k
        # --- refine onset to the first departed reading ---------------
        bloc = statistics.median(y[max(0, k - 10):k])

        def fwd(j):
            seg = y[j:j + 3]
            return statistics.median(seg) if seg else -1e18

        j = k
        for jj in range(max(0, k - 12), min(m - 1, k + width) + 1):
            if at[k] - at[jj] > 10.0:
                continue
            if (y[jj] > bloc + 0.05 and fwd(jj) > bloc + 0.10
                    and fwd(jj + 1) > bloc + 0.10):
                j = jj
                break
        onset = (at[j - 1] + at[j]) / 2.0 if j > 0 else at[0]

        # --- classify the post-onset shape ---------------------------
        post = y[k:]
        np_ = len(post)
        third = max(1, np_ // 3)
        early = statistics.median(post[:third])
        late = statistics.median(post[-third:])
        t0 = at[k]
        t1 = at[-1]
        span = t1 - t0
        q3 = [y[i] for i in range(k, m)
              if t0 + 0.5 * span <= at[i] < t0 + 0.75 * span]
        q4 = [y[i] for i in range(k, m) if at[i] >= t0 + 0.75 * span]
        med_q3 = statistics.median(q3) if q3 else late
        med_q4 = statistics.median(q4) if q4 else late
        peak = -1e18
        peak_i = k
        for i in range(k, m - 4):
            pm = statistics.median(y[i:i + 5])
            if pm > peak:
                peak = pm
                peak_i = i
        if peak == -1e18:
            peak = early
            peak_i = k
        pre_all_med = statistics.median(y[:k])
        peak_early = ((at[peak_i] - t0) <= 0.67 * span) if span > 0 else True
        if (peak - late > 0.25 and peak - pre_all_med > 0.3
                and late - pre_all_med < peak - pre_all_med - 0.2
                and peak_early):
            return {"label": "spike_recovery",
                    "onset_time": round(onset, 4)}
        h1 = statistics.median(post[:max(1, np_ // 2)])
        h2 = statistics.median(post[max(1, np_ // 2):])
        if (med_q4 - med_q3 > 0.25) or (h2 - h1 > 0.2
                                         and med_q4 - med_q3 > 0.05):
            return {"label": "sustained_rise",
                    "onset_time": round(onset, 4)}
        return {"label": "step_stable", "onset_time": round(onset, 4)}

    # --- rule C: a short elevated tail at the very end ---------------
    for j in range(max(0, m - 5), m - 1):
        tail = y[j:]
        pre_t = y[:j]
        if len(pre_t) < 6:
            continue
        sp = sorted(pre_t)
        base = sp[int(0.75 * (len(sp) - 1))]
        elev = [x for x in tail if x > base + 0.2]
        if 2 <= len(elev) <= 5 and statistics.median(tail) - base > 0.25:
            mid = (at[j - 1] + at[j]) / 2.0
            if at[-1] - mid < 7.0 and at[j] - at[j - 1] < 14.0:
                return _insufficient()
    return {"label": "no_change", "onset_time": None}


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    names = sorted(fn for fn in os.listdir(in_dir) if fn.endswith(".in"))
    for name in names:
        stem = name[:-3]
        try:
            with open(os.path.join(in_dir, name), "r",
                      encoding="utf-8") as fh:
                data = json.load(fh)
            result = classify(data["timestamps"], data["values"])
        except Exception:
            # Never lose the whole run to one unreadable case: answer
            # with the safe label instead of crashing.
            result = {"label": "insufficient_data", "onset_time": None}
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as fh:
            fh.write(json.dumps(result) + "\n")


if __name__ == "__main__":
    main()
