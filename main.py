import json
import math
import os
import shutil
from bisect import insort


def med(a):
    s = sorted(a)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def mad_sigma(a, c):
    if not a:
        return 0.02
    d = [abs(x - c) for x in a]
    return max(0.01, 1.4826 * med(d))


def classify(ts, vs):
    n = len(ts)
    if n == 0:
        return "insufficient_data", None
    sv = sorted(vs)
    upper = sv[n // 2:]
    uthr = 0.45 * med(upper)
    act_t = []
    act_v = []
    for t, v in zip(ts, vs):
        if v < 0.15 and v < uthr:
            continue
        act_t.append(t)
        act_v.append(v)
    m = len(act_t)
    if m < 15:
        return "insufficient_data", None
    if act_t[-1] - act_t[0] < 14.0:
        return "insufficient_data", None
    lg = [math.log10(v) for v in act_v]
    # rolling median window 7 over active log values
    sm = []
    for i in range(m):
        lo = i - 3
        if lo < 0:
            lo = 0
        hi = i + 4
        if hi > m:
            hi = m
        sm.append(med(lg[lo:hi]))
    # bin into at most 400 equal-count bins
    nb = m if m < 400 else 400
    per = (m + nb - 1) // nb
    nb = (m + per - 1) // per
    bt = []
    bv = []
    bstart = []
    for b in range(nb):
        a = b * per
        z = a + per
        if z > m:
            z = m
        bstart.append(a)
        bt.append(med(act_t[a:z]))
        bv.append(med(sm[a:z]))
    bstart.append(m)
    # segment SAD cost matrix via incremental sorted insertion
    cost = [[0.0] * (nb + 1) for _ in range(nb)]
    for i in range(nb):
        srt = []
        tot = 0.0
        for j in range(i, nb):
            x = bv[j]
            insort(srt, x)
            tot += x
            k = len(srt)
            mid = srt[k // 2] if k % 2 else 0.5 * (srt[k // 2 - 1] + srt[k // 2])
            # SAD around median from sorted list
            c = 0.0
            for y in srt:
                c += abs(y - mid)
            cost[i][j + 1] = c
    c0 = cost[0][nb]
    pen = max(0.6, 0.018 * nb)
    best1 = None
    best1c = c0
    for k in range(3, nb - 2):
        c = cost[0][k] + cost[k][nb]
        if c < best1c:
            best1c = c
            best1 = k
    best2 = None
    best2c = best1c
    for k1 in range(3, nb - 5):
        for k2 in range(k1 + 3, nb - 2):
            c = cost[0][k1] + cost[k1][k2] + cost[k2][nb]
            if c < best2c:
                best2c = c
                best2 = (k1, k2)
    # robust noise scale from residuals around segment medians of best model
    def seg_levels(cuts):
        pts = [0] + list(cuts) + [nb]
        lv = []
        for s in range(len(pts) - 1):
            lv.append(med(bv[pts[s]:pts[s + 1]]))
        return lv

    def resid_sigma(cuts):
        pts = [0] + list(cuts) + [nb]
        res = []
        for s in range(len(pts) - 1):
            lv = med(bv[pts[s]:pts[s + 1]])
            res.extend(x - lv for x in bv[pts[s]:pts[s + 1]])
        return mad_sigma(res, med(res))

    def significant(lv_a, lv_b, na, nb_, sig):
        diff = lv_b - lv_a
        if diff < 0.07:
            return False
        se = 1.2533 * sig * math.sqrt(1.0 / max(1, na) + 1.0 / max(1, nb_))
        return diff >= 4.0 * max(se, 0.005)

    def seg_counts(cuts):
        pts = [0] + list(cuts) + [nb]
        return [bstart[pts[s + 1]] - bstart[pts[s]] for s in range(len(pts) - 1)]

    label = None
    onset = None
    cuts = None
    use2 = False
    if best2 is not None and best2c < best1c - pen:
        lv = seg_levels(best2)
        cnt = seg_counts(best2)
        sig2 = resid_sigma(best2)
        if (significant(lv[0], lv[1], cnt[0], cnt[1], sig2)
                and significant(lv[2], lv[1], cnt[2], cnt[1], sig2)):
            # spike: middle above both ends, end returned toward start
            if lv[2] - lv[0] <= 0.5 * (lv[1] - lv[0]):
                label = "spike_recovery"
                cuts = best2
                use2 = True
            elif lv[1] > lv[0] + 0.07 and lv[2] > lv[1] + 0.05:
                label = "sustained_rise"
                cuts = best2
                use2 = True
            elif lv[1] > lv[0] + 0.07 and abs(lv[2] - lv[1]) < 0.07:
                label = "step_stable"
                cuts = best2
                use2 = True
    if label is None and best1 is not None and best1c < c0 - pen:
        lv = seg_levels([best1])
        cnt = seg_counts([best1])
        if significant(lv[0], lv[1], cnt[0], cnt[1], resid_sigma([best1])):
            # post-segment slope: rising through the end?
            a = bstart[best1]
            post = sm[a:]
            h = len(post) // 2
            if h >= 3:
                rise = med(post[h:]) - med(post[:h])
            else:
                rise = 0.0
            if rise > 0.07:
                label = "sustained_rise"
            else:
                label = "step_stable"
            cuts = [best1]
    if label is not None:
        k = cuts[0]
        idx = bstart[k]
        if idx <= 0:
            idx = 1
        if idx >= m:
            idx = m - 1
        onset = 0.5 * (act_t[idx - 1] + act_t[idx])
        if label == "sustained_rise":
            # crossing above a local pre-split baseline: the baseline
            # is taken from the readings just before the split, so
            # recurring operating levels do not drag it down
            idx = bstart[cuts[0]]
            wlo = max(0, idx - 30)
            whi = max(wlo + 5, idx - 15)
            win = sorted(sm[wlo:whi])
            base = win[int(0.75 * (len(win) - 1))]
            thr = 0.05
            for i in range(1, m):
                if sm[i] > base + thr and (i + 1 >= m or sm[i + 1] > base + thr):
                    ref = 0.5 * (act_t[i - 1] + act_t[i])
                    if ref <= onset:
                        onset = ref
                    break
        else:
            # refine: earliest local median jump near the split
            for i in range(10, m - 5):
                pre = med(sm[max(0, i - 10):i])
                post = med(sm[i:i + 6])
                if (post - pre >= 0.07 and sm[i] > pre + 0.04
                        and sm[i + 1] > pre + 0.04):
                    ref = 0.5 * (act_t[i - 1] + act_t[i])
                    if ref <= onset and onset - ref <= 0.4 * onset:
                        onset = ref
                        break
                    if ref > onset:
                        break
        # clamp inside input range
        if onset < ts[0]:
            onset = ts[0]
        if onset > ts[-1]:
            onset = ts[-1]
        # confirmation: >=6 before spanning >=10d, >=7 at/after spanning >=14d
        before = [t for t in act_t if t < onset]
        after = [t for t in act_t if t >= onset]
        ok = (len(before) >= 6 and len(after) >= 7
              and (before[-1] - before[0] >= 10.0 if len(before) >= 2 else False)
              and (after[-1] - after[0] >= 14.0 if len(after) >= 2 else False))
        if not ok:
            return "insufficient_data", None
        return label, onset
    # Rule C: clear upward departure only at the very end, 2-5 readings
    base = med(sm[:max(1, m - 5)])
    for tail_n in (5, 4, 3, 2):
        tail = sm[m - tail_n:]
        pre = sm[:m - tail_n]
        if not pre:
            continue
        bmed = med(pre)
        if med(tail) - bmed < 0.10:
            continue
        if min(tail) < bmed + 0.07:
            continue
        # return to an earlier high regime does not trigger C
        early = med(sm[:max(1, (m - tail_n) // 2)])
        if abs(med(tail) - early) < 0.07 and early > bmed + 0.07:
            continue
        mid = 0.5 * (act_t[m - tail_n - 1] + act_t[m - tail_n])
        if act_t[-1] - mid < 7.0:
            return "insufficient_data", None
    return "no_change", None


def main():
    ind = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outd = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(outd, exist_ok=True)
    for name in os.listdir(outd):
        p = os.path.join(outd, name)
        if os.path.isdir(p) and not os.path.islink(p):
            shutil.rmtree(p)
        else:
            os.remove(p)
    for name in sorted(os.listdir(ind)):
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        with open(os.path.join(ind, name), "r", encoding="utf-8") as f:
            data = json.loads(f.read())
        label, onset = classify(data["timestamps"], data["values"])
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(outd, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
