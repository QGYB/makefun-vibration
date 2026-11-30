"""Vibration Trend Classification and Onset Estimation.

Reads an irregularly sampled vibration series (timestamps in elapsed days,
values as positive amplitudes) and classifies its trend:
  sustained_rise  - baseline keeps rising through the end
  step_stable     - baseline moves to a persistent higher plateau
  spike_recovery  - a multi-reading elevation peaks then recovers
  no_change       - baseline essentially unchanged
  insufficient_data - too few active readings / too short a span /
                      an upward departure only at the very end

Method: drop inactive floor readings and isolated glitches, then look for
a sustained departure from a robust baseline level; a local peak plus
recovery identifies a spike, and a whole-series two-segment change-point
fit separates a rise from a step and refines the onset. Standard library
only; runs in well under the 1.2 s per-case cap (the change-point scan
subsamples to at most 600 points, so even a 30000-reading series grades
in about half a second).

I/O: for every *.in file in MAKEFUN_INPUT_DIR (default /input), read one
UTF-8 JSON line {"timestamps": [...], "values": [...]}, write one UTF-8
JSON line {"label": ..., "onset_time": ...} to the matching *.out file in
MAKEFUN_OUTPUT_DIR (default /output), same stem.
"""
import json
import math
import os
import statistics


def med(a):
    return statistics.median(a)


def pct(a, q):
    s = sorted(a)
    i = q * (len(s) - 1)
    lo = int(i)
    hi = min(len(s) - 1, lo + 1)
    return s[lo] + (s[hi] - s[lo]) * (i - lo)


def clean(ts, vs):
    """Drop floor (inactive-sensor) readings: much lower than the backward
    local level (75th pct of previous 7 raw readings), or below 10% of the
    global 90th percentile."""
    n = len(ts)
    sv = sorted(vs)
    p90 = sv[min(n - 1, int(0.9 * (n - 1)))]
    keep = []
    for j in range(n):
        prev = vs[max(0, j - 7):j]
        floor = False
        if len(prev) >= 3:
            b = pct(prev, 0.75)
            if vs[j] < 0.45 * b:
                floor = True
        if vs[j] < 0.10 * p90:
            floor = True
        if not floor:
            keep.append(j)
    return [ts[j] for j in keep], [vs[j] for j in keep]


def neighbor_clean(ts, vs):
    """Second pass: drop a reading far below the level of its temporal
    neighbours (isolated floor readings surviving the global threshold)."""
    n = len(ts)
    if n < 5:
        return ts, vs
    keep = []
    for j in range(n):
        neigh = []
        for i in range(j - 1, max(-1, j - 4), -1):
            neigh.append(vs[i])
        for i in range(j + 1, min(n, j + 4)):
            neigh.append(vs[i])
        if len(neigh) >= 3:
            m = med(neigh)
            if vs[j] < 0.30 * m:
                continue
        keep.append(j)
    return [ts[j] for j in keep], [vs[j] for j in keep]


def deglitch(ts, vs):
    """Drop an isolated reading >0.301 dex above/below both neighbours."""
    lv = [math.log10(v) for v in vs]
    n = len(lv)
    keep = []
    for j in range(n):
        before = med(lv[max(0, j - 2):j]) if j > 0 else None
        after = med(lv[j + 1:j + 3]) if j < n - 1 else None
        glitch = False
        if before is not None and after is not None:
            if lv[j] - before > 0.301 and lv[j] - after > 0.301:
                glitch = True
            if before - lv[j] > 0.301 and after - lv[j] > 0.301:
                glitch = True
        if not glitch:
            keep.append(j)
    return [ts[j] for j in keep], [vs[j] for j in keep]


def bimodal_rule_a(ts, vs):
    """Rule A via the largest gap in sorted log values: if the readings
    split into a low cluster and a small (<15) high cluster separated by
    >0.7 dex, the high cluster is the active set and it is too small."""
    if len(ts) < 10:
        return False
    lv = sorted(math.log10(v) for v in vs)
    best_gap = 0.0
    best_i = -1
    for i in range(len(lv) - 1):
        g = lv[i + 1] - lv[i]
        if g > best_gap:
            best_gap = g
            best_i = i
    if best_gap > 0.7 and best_i >= 0:
        upper = len(lv) - best_i - 1
        if upper < 15:
            return True
    return False


def candidates(ts, s, thr):
    """Indices j where the smoothed series departs: 3 consecutive values
    above thr, with a valid pre segment (>=6 readings spanning >=10d)."""
    n = len(ts)
    out = []
    j = 0
    while j < n - 2:
        if s[j] > thr and s[j + 1] > thr and s[j + 2] > thr:
            if j >= 6 and ts[j - 1] - ts[0] >= 10:
                out.append(j)
                j += 3
            else:
                j += 1
        else:
            j += 1
    return out


def _prefix(ts, ys):
    n = len(ts)
    pt = [0.0] * (n + 1)
    ptt = [0.0] * (n + 1)
    py = [0.0] * (n + 1)
    pyy = [0.0] * (n + 1)
    pty = [0.0] * (n + 1)
    for i in range(n):
        t = ts[i]
        y = ys[i]
        pt[i + 1] = pt[i] + t
        ptt[i + 1] = ptt[i] + t * t
        py[i + 1] = py[i] + y
        pyy[i + 1] = pyy[i] + y * y
        pty[i + 1] = pty[i] + t * y
    return pt, ptt, py, pyy, pty


def _seg_stats(P, a, b):
    pt, ptt, py, pyy, pty = P
    n = b - a
    st = pt[b] - pt[a]
    stt = ptt[b] - ptt[a]
    sy = py[b] - py[a]
    syy = pyy[b] - pyy[a]
    sty = pty[b] - pty[a]
    return n, st, stt, sy, syy, sty


def _const_sse(P, a, b):
    n, st, stt, sy, syy, sty = _seg_stats(P, a, b)
    if n <= 0:
        return 0.0
    return max(0.0, syy - sy * sy / n)


def _lin_sse(P, a, b):
    n, st, stt, sy, syy, sty = _seg_stats(P, a, b)
    if n < 3:
        return None, None
    sxx = stt - st * st / n
    if sxx <= 0:
        return None, None
    sxy = sty - st * sy / n
    syy_c = syy - sy * sy / n
    b_slope = sxy / sxx
    sse = syy_c - sxy * sxy / sxx
    return max(0.0, sse), b_slope


def changepoint(ts, vs, lv):
    """Whole-series two-segment fits, ALL evaluated in log space (the
    likelihood space for log-normal noise), so models are comparable:
      step: constant + constant (log)
      rise: constant + linear in value (residuals measured in log)
    Subsamples to <=600 points for the scan so the O(m^2) log-space
    evaluation stays fast even for n=30000. Returns (best_step,
    best_rise) as (sse, tau)."""
    n = len(ts)
    if n > 600:
        step = n / 600.0
        idx = [min(n - 1, int(i * step)) for i in range(600)]
        ts = [ts[i] for i in idx]
        vs = [vs[i] for i in idx]
        lv = [lv[i] for i in idx]
        n = len(ts)
    Pl = _prefix(ts, lv)
    Pv = _prefix(ts, vs)
    best_step = None
    best_rise = None
    for k in range(6, n - 6):
        tau = ts[k]
        if ts[k - 1] - ts[0] < 10 or ts[-1] - ts[k] < 14:
            continue
        pre_sse = _const_sse(Pl, 0, k)
        sse_step = pre_sse + _const_sse(Pl, k, n)
        if best_step is None or sse_step < best_step[0]:
            best_step = (sse_step, tau)
        fv = _lin_sse(Pv, k, n)
        if fv[0] is not None and fv[1] > 0:
            b = fv[1]
            a = (Pv[2][n] - Pv[2][k]) / (n - k) - b * (Pv[0][n] - Pv[0][k]) / (n - k)
            sse_post = 0.0
            ok = True
            for i in range(k, n):
                fit = a + b * ts[i]
                if fit <= 0:
                    ok = False
                    break
                d = lv[i] - math.log10(fit)
                sse_post += d * d
            if ok:
                sse = pre_sse + sse_post
                if best_rise is None or sse < best_rise[0]:
                    best_rise = (sse, tau)
    return best_step, best_rise


def tail_check(ts, lv, thr):
    """Rule C (fallback when no smoothed candidate): a clear upward
    departure only at the very end, 2-5 elevated active readings, last
    active - midpoint(last pre-departure, first elevated) < 7d."""
    n = len(ts)
    for k in range(n - 2, max(0, n - 8), -1):
        if lv[k] <= thr:
            continue
        run = [i for i in range(k, n) if lv[i] > thr]
        if len(run) < 2 or len(run) > 5:
            continue
        if run != list(range(k, k + len(run))):
            continue
        if k == 0 or lv[k - 1] > thr:
            continue
        pre_level = med(lv[:k])
        run_level = med([lv[i] for i in run])
        if run_level - pre_level < 0.15:
            continue
        mid = (ts[k - 1] + ts[k]) / 2.0
        if ts[-1] - mid < 7:
            return ("insufficient_data", None)
    return None


def classify(ts, vs):
    """Return (label, onset_time or None) for one series."""
    if bimodal_rule_a(ts, vs):
        return ("insufficient_data", None)
    ts, vs = clean(ts, vs)
    ts, vs = neighbor_clean(ts, vs)
    ts, vs = deglitch(ts, vs)
    n = len(ts)
    if n < 15:
        return ("insufficient_data", None)
    if ts[-1] - ts[0] < 14:
        return ("insufficient_data", None)
    lv = [math.log10(v) for v in vs]
    s = []
    for j in range(n):
        lo = max(0, j - 3)
        hi = min(n, j + 4)
        s.append(med(lv[lo:hi]))
    win = int(n * 0.25)
    first = s[:max(8, win)]
    L0 = pct(first, 0.25)
    delta = 0.06
    thr = L0 + delta
    cands = candidates(ts, s, thr)
    for j0 in cands:
        tau = ts[j0]
        pre = [lv[i] for i in range(n) if ts[i] < tau]
        post = [lv[i] for i in range(n) if ts[i] >= tau]
        post_t = [ts[i] for i in range(n) if ts[i] >= tau]
        if len(pre) < 6 or len(post) < 2:
            continue
        pre_level = med(pre)
        # robust SD via MAD (surviving floor/glitch outliers must not
        # inflate it and kill the peak test)
        pre_sd = 1.4826 * med([abs(x - pre_level) for x in pre])
        post_level = med(post)
        shift = post_level - pre_level
        se = pre_sd * (1.0 / len(pre) + 1.0 / len(post)) ** 0.5
        tstat = shift / se if se > 0 else 0.0
        level_sig = shift > 0.05 and tstat > 5
        # LOCAL peak: max rolling-5-median within 20d of the candidate
        local_idx = [i for i in range(len(post)) if post_t[i] <= tau + 20]
        if not local_idx:
            local_idx = list(range(len(post)))
        peak = pre_level
        peak_i = -1
        for i in local_idx:
            lo = max(0, i - 2)
            hi = min(len(post), i + 3)
            m = med(post[lo:hi])
            if m > peak:
                peak = m
                peak_i = i
        peak_shift = peak - pre_level
        near = [i for i in range(n) if tau <= ts[i] <= tau + 14]
        n_sm_above = sum(1 for i in near if s[i] > thr)
        n_raw_above = sum(1 for i in near if lv[i] > thr)
        peak_sig = peak_shift > max(0.10, 3 * pre_sd) and (n_sm_above >= 4 or n_raw_above >= 6)
        if not (level_sig or peak_sig):
            continue
        # generalized rule C: the elevation (from the first elevated
        # reading at/after the candidate) is only 2-5 readings at the
        # very end
        first_elev = None
        for i in range(j0, n):
            if lv[i] > thr:
                first_elev = i
                break
        if first_elev is not None:
            elev = [i for i in range(first_elev, n) if lv[i] > thr]
            if 2 <= len(elev) <= 5 and first_elev > 0:
                mid = (ts[first_elev - 1] + ts[first_elev]) / 2.0
                if ts[-1] - mid < 7:
                    return ("insufficient_data", None)
        # rule C (candidate itself is the tail)
        if len(post) <= 5:
            pre_t = [ts[i] for i in range(n) if ts[i] < tau]
            mid = (pre_t[-1] + post_t[0]) / 2.0
            if ts[-1] - mid < 7:
                return ("insufficient_data", None)
        post_span = post_t[-1] - post_t[0]
        if len(post) < 7 or post_span < 14:
            if len(post) <= 5:
                return ("insufficient_data", None)
            if shift < 0.10 and not peak_sig:
                return ("insufficient_data", None)
        # shape: spike test first. Recovery level = median of post
        # readings after the peak (gaps after a spike can be long).
        peak_t = post_t[peak_i] if peak_i >= 0 else tau
        rec_idx = [i for i in range(len(post)) if post_t[i] > peak_t + 5]
        if len(rec_idx) >= 3:
            late_post = med([post[i] for i in rec_idx])
        else:
            q = max(3, len(post) // 4)
            late_post = med(post[-q:])
        # spike peak for the recovery test: median of the top-3 raw post
        # readings in the local window (rolling-5-median dilutes a sharp
        # spike and understates the recovery fraction)
        local_vals = sorted([post[i] for i in local_idx], reverse=True)[:3]
        peak_spike = med(local_vals) if local_vals else peak
        peak = max(peak, peak_spike)
        peak_lin = 10 ** peak
        late_lin = 10 ** late_post
        pre_lin = 10 ** pre_level
        if peak - pre_level > 0.05:
            recovered = (peak_lin - late_lin) / (peak_lin - pre_lin) if peak_lin > pre_lin else 0.0
            if recovered >= 0.70 and late_lin - pre_lin < 0.35 * (peak_lin - pre_lin):
                # onset = start of the above-threshold run containing the
                # peak (walk back from the peak while clearly elevated)
                ipk = min(range(n), key=lambda i: abs(ts[i] - peak_t))
                j = ipk
                while j > 0 and s[j - 1] > thr + 0.03:
                    j -= 1
                return ("spike_recovery", ts[j])
        # change-point fit decides rise vs step and refines onset
        best_step, best_rise = changepoint(ts, vs, lv)
        if best_rise is not None and best_step is not None:
            if best_rise[0] < 0.85 * best_step[0]:
                return ("sustained_rise", best_rise[1])
        if best_step is not None:
            return ("step_stable", best_step[1])
        return ("step_stable", tau)
    res = tail_check(ts, lv, thr)
    if res is not None:
        return res
    return ("no_change", None)


def solve_case(data):
    """Classify one parsed input dict; always return a valid answer."""
    try:
        ts = [float(x) for x in data["timestamps"]]
        vs = [float(x) for x in data["values"]]
    except Exception:
        return {"label": "insufficient_data", "onset_time": None}
    if len(ts) != len(vs) or len(ts) < 4:
        return {"label": "insufficient_data", "onset_time": None}
    if any(not math.isfinite(x) for x in ts + vs):
        return {"label": "insufficient_data", "onset_time": None}
    if any(v <= 0 for v in vs):
        return {"label": "insufficient_data", "onset_time": None}
    label, onset = classify(ts, vs)
    if onset is None:
        return {"label": label, "onset_time": None}
    # onset must lie within the inclusive input time range
    onset = min(max(onset, ts[0]), ts[-1])
    return {"label": label, "onset_time": onset}


def main():
    # One file per case: every *.in in the input dir gets a matching
    # *.out (same stem) in the output dir.
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    try:
        names = sorted(os.listdir(in_dir))
    except OSError:
        names = []
    for name in names:
        if not name.endswith(".in"):
            continue
        in_path = os.path.join(in_dir, name)
        stem = name[:-3]
        out_path = os.path.join(out_dir, stem + ".out")
        try:
            with open(in_path, "r", encoding="utf-8") as f:
                line = f.readline()
            data = json.loads(line)
            ans = solve_case(data)
        except Exception:
            ans = {"label": "insufficient_data", "onset_time": None}
        with open(out_path, "w", encoding="utf-8") as f:
            f.write(json.dumps(ans) + "\n")


if __name__ == "__main__":
    main()
