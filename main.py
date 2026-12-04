"""Vibration trend classification and onset estimation.

Reads one JSON line {timestamps, values} from MAKEFUN_INPUT_DIR (default
/input), writes one JSON line {label, onset_time} to MAKEFUN_OUTPUT_DIR
(default /output), same stem. Python 3.13 stdlib only.

Method (all in log10 amplitude):
  * floor: runs >=5 readings >1 dex below the median of the upper half with
    tight range are inactive (device off) and excluded from the active set.
  * glitch: isolated values far from their neighbourhood are excluded.
  * A rolling 75th-percentile trace (window 7) tracks the upper operating
    level, which kills two-level switching variance.
  * Change search on the trace: two-constant (step), constant+line (rise),
    line+line, and a 3-segment (spike) model. Label by shape gates.
  * Rules A/B/C for insufficient_data. Rule C: tail-only departure.
  * Onsets: step = max-jump raw split near the trace transition; rise =
    ensemble of raw 2-line intersection and trace midline crossing;
    spike = first raw reading above the pre-spike upper level.
"""
import json, math, os, sys


def med(a):
    a = sorted(a)
    n = len(a)
    return a[n // 2] if n % 2 else (a[n // 2 - 1] + a[n // 2]) / 2


def mean(a):
    return sum(a) / len(a)


def l1(a, c):
    return sum(abs(x - c) for x in a)


def q75(a):
    a = sorted(a)
    return a[int(0.75 * (len(a) - 1))]


def linfit(xs, ys):
    mx = mean(xs)
    my = mean(ys)
    den = sum((x - mx) ** 2 for x in xs)
    if den == 0:
        return 0.0, my
    s = sum((xs[i] - mx) * (ys[i] - my) for i in range(len(xs))) / den
    return s, my - s * mx


def l1line(xs, ys, s, b):
    return sum(abs(ys[i] - (s * xs[i] + b)) for i in range(len(xs)))


def rule_c(ft, fy):
    """Tail-only upward departure: 2-5 elevated readings, tail < 7 days."""
    n = len(ft)
    if n < 10:
        return False
    cut = int(n * 0.7)
    base = med(fy[:cut])
    hist = base
    for i in range(0, cut - 4):
        hist = max(hist, med(fy[i:i + 5]))
    tail = []
    for i in range(n - 1, -1, -1):
        if fy[i] > base + 0.2:
            tail.append(i)
        else:
            break
    tail = tail[::-1]
    if not (2 <= len(tail) <= 5):
        return False
    if med([fy[i] for i in tail]) < hist + 0.15:
        return False
    first = tail[0]
    if first == 0:
        return False
    return ft[-1] - (ft[first - 1] + ft[first]) / 2 < 7


def cusum_onset(ft, fy):
    """Rolling-median/MAD CUSUM with backward trace-back (Gemini's idea)."""
    N = len(ft)
    W = 15
    z = []
    for i in range(N):
        lo = max(0, i - W // 2)
        hi = min(N, i + W // 2 + 1)
        w = fy[lo:hi]
        m = med(w)
        mad = med([abs(x - m) for x in w])
        z.append((fy[i] - m) / (mad + 0.05))
    mu0 = med(z[:max(4, N // 4)])
    S = [0.0] * N
    s = 0.0
    for i in range(N):
        s = max(0.0, s + (z[i] - mu0 - 0.5))
        S[i] = s
    peak = max(S)
    if peak < 2.0:
        return None
    ip = S.index(peak)
    io = ip
    while io > 0 and S[io] > 0.10 * peak:
        io -= 1
    if io == 0:
        return None
    return (ft[io - 1] + ft[io]) / 2


def mad_spike(ft, fy):
    """Local MAD-residual spike detector (Gemini's idea)."""
    N = len(ft)
    r = []
    for i in range(N):
        lo = max(0, i - 3)
        hi = min(N, i + 4)
        w = sorted(fy[lo:hi])
        if len(w) >= 3:
            w = w[1:-1]
        r.append(fy[i] - med(w))
    cand = []
    for i in range(N):
        lo = max(0, i - 5)
        hi = min(N, i + 6)
        rw = r[lo:hi]
        mad = med([abs(x - med(rw)) for x in rw])
        if r[i] > max(3.0 * mad, 0.18):
            cand.append(i)
    if not cand:
        return None
    clusters = []
    cur = [cand[0]]
    for i in cand[1:]:
        if i - cur[-1] <= 4:
            cur.append(i)
        else:
            clusters.append(cur)
            cur = [i]
    clusters.append(cur)
    for cl in clusters:
        if len(cl) < 3:
            continue
        first, last = cl[0], cl[-1]
        if ft[last] - ft[first] > 0.25 * (ft[-1] - ft[0]):
            continue
        if first < 6:
            continue
        pre_w = fy[max(0, first - 10):first]
        post_w = fy[last + 1:last + 11] if last + 1 < N else []
        if len(pre_w) < 6 or len(post_w) < 6:
            continue
        pre_q75, post_q75 = q75(pre_w), q75(post_w)
        cl_med = med([fy[i] for i in cl])
        if (cl_med > pre_q75 + 0.15 and cl_med > post_q75 + 0.15
                and abs(post_q75 - pre_q75) < 0.2):
            return (ft[first - 1] + ft[first]) / 2 if first > 0 else ft[first]
    return None


def midline_from_trace(qt, qy, ft):
    """Trace midpoint line crossing the pre-rise baseline level."""
    M = len(qt)
    if M < 12:
        return None
    B = med(qy[:max(4, M // 4)])
    E = med(qy[3 * M // 4:])
    if E - B < 0.15:
        return None
    mid = (B + E) / 2
    sm = []
    for i in range(M):
        lo = max(0, i - 2)
        hi = min(M, i + 3)
        sm.append(med(qy[lo:hi]))
    im = None
    for i in range(M):
        if sm[i] > mid:
            im = i
            break
    if im is None:
        return None
    Tmid = qt[im]
    xs = [qt[i] for i in range(M) if abs(qt[i] - Tmid) <= 12]
    ys = [qy[i] for i in range(M) if abs(qt[i] - Tmid) <= 12]
    if len(xs) < 5:
        return None
    s, b = linfit(xs, ys)
    if s < 0.004:
        return None
    cross = (B - b) / s
    for j in range(1, len(ft)):
        if ft[j] >= cross:
            return (ft[j - 1] + ft[j]) / 2
    return ft[-1]


def analyze(t, v):
    y = [math.log10(x) for x in v]
    n = len(t)
    ys = sorted(y)
    C = med(ys[n // 2:])
    floor = [False] * n
    i = 0
    while i < n:
        if y[i] < C - 1.0:
            j = i
            while j < n and y[j] < C - 1.0:
                j += 1
            if j - i >= 5 and max(y[i:j]) - min(y[i:j]) < 0.4:
                for k in range(i, j):
                    floor[k] = True
            i = j
        else:
            i += 1
    at = [t[k] for k in range(n) if not floor[k]]
    ay = [y[k] for k in range(n) if not floor[k]]
    if len(at) < 15:
        return 'insufficient_data', None
    if at[-1] - at[0] < 14:
        return 'insufficient_data', None
    m = len(at)
    gl = [False] * m
    for i in range(m):
        lo = max(0, i - 10)
        hi = min(m, i + 11)
        cnt = sum(1 for j in range(lo, hi) if abs(ay[j] - ay[i]) < 0.25)
        if cnt < 3 and abs(ay[i] - med(ay[lo:hi])) > 0.5:
            gl[i] = True
    ft = [at[i] for i in range(m) if not gl[i]]
    fy = [ay[i] for i in range(m) if not gl[i]]
    N = len(ft)

    def snap(tt):
        for j in range(1, N):
            if ft[j] >= tt:
                return (ft[j - 1] + ft[j]) / 2
        return ft[-1]

    # windowed upper-level trace
    W = 7
    step = max(1, (N - W + 1) // 150)
    qt, qy = [], []
    for i in range(0, N - W + 1, step):
        qt.append(med(ft[i:i + W]))
        qy.append(q75(fy[i:i + W]))
    M = len(qt)
    base = med(qy)
    sse0 = l1(qy, base)
    best_step = best_rise = best_2l = best_spike = None
    for k in range(6, M - 6):
        if qt[k - 1] - qt[0] < 10:
            continue
        if qt[-1] - qt[k] < 14:
            continue
        pre, post = qy[:k], qy[k:]
        ls = l1(pre, med(pre)) + l1(post, med(post))
        if best_step is None or ls < best_step[0]:
            best_step = (ls, k)
        s, b = linfit(qt[k:], post)
        lr = l1(pre, med(pre)) + l1line(qt[k:], post, s, b)
        if best_rise is None or lr < best_rise[0]:
            best_rise = (lr, k, s, b)
        s1, b1 = linfit(qt[:k], pre)
        s2, b2 = linfit(qt[k:], post)
        l2 = l1line(qt[:k], pre, s1, b1) + l1line(qt[k:], post, s2, b2)
        if best_2l is None or l2 < best_2l[0]:
            best_2l = (l2, k, s1, b1, s2, b2)
    if M >= 20:
        ps, ps2 = [0.0], [0.0]
        for z in qy:
            ps.append(ps[-1] + z)
            ps2.append(ps2[-1] + z * z)

        def l2(a, b):
            if b <= a:
                return 0.0
            s = ps[b] - ps[a]
            q = ps2[b] - ps2[a]
            nn = b - a
            return q - s * s / nn

        for k1 in range(6, M - 12):
            if qt[k1 - 1] - qt[0] < 10:
                continue
            for k2 in range(k1 + 3, M - 6):
                if qt[-1] - qt[k2] < 14:
                    continue
                if qt[k2] - qt[k1] < 2:
                    continue
                a, mid, c = qy[:k1], qy[k1:k2], qy[k2:]
                if med(mid) < med(a) + 0.15:
                    continue
                if abs(med(c) - med(a)) > 0.15:
                    continue
                ls = l2(0, k1) + l2(k1, k2) + l2(k2, M)
                if best_spike is None or ls < best_spike[0]:
                    best_spike = (ls, k1, k2)
    # spike: MAD detector first, then 3-segment trace model
    ms = mad_spike(ft, fy)
    if ms is not None:
        return 'spike_recovery', ms
    if best_spike:
        ls, k1, k2 = best_spike
        pre_q75 = sorted(qy[:k1])[int(0.75 * len(qy[:k1]))]
        mid_med = med(qy[k1:k2])
        mid_max = max(qy[k1:k2])
        if mid_med > pre_q75 + 0.12 and mid_max > pre_q75 + 0.2:
            pre_up = pre_q75
            on = None
            for j in range(N):
                if ft[j] >= qt[k1] - 3 and fy[j] > pre_up + 0.15:
                    on = (ft[j - 1] + ft[j]) / 2 if j > 0 else ft[j]
                    break
            if on is None:
                on = snap(qt[k1])
            return 'spike_recovery', on
    # label-first decision
    loss_s = best_step[0] if best_step else 1e18
    loss_r = min(best_rise[0] if best_rise else 1e18,
                 best_2l[0] if best_2l else 1e18)
    if min(loss_s, loss_r) > 0.72 * sse0:
        if rule_c(ft, fy):
            return 'insufficient_data', None
        return 'no_change', None
    # rise evidence
    rise_ok = False
    rise_on = None
    Tstar = None
    kr = best_2l[1] if best_2l else (best_rise[1] if best_rise else None)
    if kr is not None:
        Tstar = qt[kr]
        pre_r, post_r = qy[:kr], qy[kr:]
        pre_med_r = med(pre_r)
        npr = len(post_r)
        p1r = med(post_r[:max(1, npr // 3)])
        p2r = med(post_r[npr // 3:2 * npr // 3])
        p3r = med(post_r[2 * npr // 3:])
        end_lv = p3r
        t25 = t75 = None
        if end_lv > pre_med_r + 0.1:
            for i in range(M):
                if t25 is None and qy[i] > pre_med_r + 0.25 * (end_lv - pre_med_r):
                    t25 = qt[i]
                if t75 is None and qy[i] > pre_med_r + 0.75 * (end_lv - pre_med_r):
                    t75 = qt[i]
        trans = None if (t25 is None or t75 is None) else t75 - t25
        s_post = best_rise[2] if best_rise else None
        gradual = (trans is not None and trans > 10 and end_lv > pre_med_r + 0.2)
        rising_end = (p3r > p2r + 0.08 and p3r > pre_med_r + 0.2
                      and (s_post is None or s_post > 0.003))
        if gradual or rising_end:
            rise_ok = True
            on = None
            pre_lv = med(qy[:max(4, M // 4)])
            co = cusum_onset(ft, fy)
            if co is not None and abs(co - Tstar) < 30:
                on = co
            ss = max(1, N // 200)
            rx, ry = ft[::ss], fy[::ss]
            RN = len(rx)
            best2 = None
            for k in range(6, RN - 6):
                if rx[k - 1] - rx[0] < 10:
                    continue
                if rx[-1] - rx[k] < 14:
                    continue
                s1, b1 = linfit(rx[:k], ry[:k])
                s2, b2 = linfit(rx[k:], ry[k:])
                if abs(s1) > 0.01:
                    continue
                if s2 - s1 < 0.004:
                    continue
                l2 = (l1line(rx[:k], ry[:k], s1, b1)
                      + l1line(rx[k:], ry[k:], s2, b2))
                if best2 is None or l2 < best2[0]:
                    best2 = (l2, k, s1, b1, s2, b2)
            if on is None and best2:
                s1, b1, s2, b2 = best2[2], best2[3], best2[4], best2[5]
                cross = (b1 - b2) / (s2 - s1)
                if ft[0] <= cross <= ft[-1] and abs(cross - Tstar) < 30:
                    on = snap(cross)
            if on is None:
                thr = pre_lv + 0.10 * (end_lv - pre_lv)
                for i in range(M):
                    if qy[i] > thr:
                        on = snap(qt[i])
                        break
            if on is None:
                on = snap(Tstar)
            ml = midline_from_trace(qt, qy, ft)
            pre_spread = None
            if N >= 20:
                pw = sorted(fy[:max(4, N // 4)])
                pre_spread = pw[int(0.9 * (len(pw) - 1))] - pw[int(0.1 * (len(pw) - 1))]
            if ml is not None and pre_spread is not None and pre_spread > 0.4:
                on = ml
            elif ml is not None and on is not None and abs(ml - on) < 20:
                on = snap((ml + on) / 2)
            rise_on = on
    # step evidence: max-jump raw split near trace step transition
    step_ok = False
    step_on = None
    if best_step:
        ks = best_step[1]
        pre_s, post_s = qy[:ks], qy[ks:]
        pre_med_s, post_med_s = med(pre_s), med(post_s)
        nps = len(post_s)
        p1s = med(post_s[:max(1, nps // 3)])
        p3s = med(post_s[2 * nps // 3:])
        jj = None
        for j in range(N):
            if ft[j] >= qt[ks]:
                jj = j
                break
        jump = None
        best_j = None
        if jj is not None:
            lo, hi = max(3, jj - 8), min(N - 3, jj + 8)
            bj = None
            for j in range(lo, hi + 1):
                jp = med(fy[j:j + 3]) - med(fy[j - 3:j])
                if bj is None or jp > bj[0]:
                    bj = (jp, j)
            if bj is not None:
                jump, best_j = bj
        flat = abs(p3s - p1s) < 0.12
        if (jump is not None and jump > 0.05
                and post_med_s > pre_med_s + 0.05 and flat):
            step_ok = True
            step_on = (ft[best_j - 1] + ft[best_j]) / 2
    if rise_ok and step_ok:
        if loss_r <= loss_s:
            return 'sustained_rise', rise_on
        return 'step_stable', step_on
    if rise_ok:
        return 'sustained_rise', rise_on
    if step_ok:
        return 'step_stable', step_on
    if rule_c(ft, fy):
        return 'insufficient_data', None
    return 'no_change', None


def main():
    inp = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    outp = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    files = [f for f in os.listdir(inp) if f.endswith('.in') or f.endswith('.json')]
    if not files:
        return
    name = files[0]
    with open(os.path.join(inp, name)) as f:
        data = json.load(f)
    label, onset = analyze(data['timestamps'], data['values'])
    os.makedirs(outp, exist_ok=True)
    stem = name[:-3] if name.endswith('.in') else name
    with open(os.path.join(outp, stem + '.out'), 'w') as f:
        json.dump({'label': label, 'onset_time': onset}, f)
        f.write('\n')


if __name__ == '__main__':
    main()
