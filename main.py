import json, math, os

I = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
O = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
f = os.listdir(I)[0]
d = json.load(open(I + '/' + f))
t, v = d['timestamps'], d['values']
x = [math.log(y) for y in v]

# deglitch first: a point far from its 3-median is replaced by that median
for i in range(1, len(x) - 1):
    m = sorted((x[i - 1], x[i], x[i + 1]))[1]
    if abs(x[i] - m) > 0.7:
        x[i] = m

# split off low floor readings at the biggest log gap
s = sorted(x)
g = [s[i + 1] - s[i] for i in range(len(s) - 1)]
j = g.index(max(g))
if max(g) > 1:
    p = [(a, b) for a, b in zip(t, x) if b > s[j]]
    t = [a for a, b in p]
    x = [b for a, b in p]

n = len(x)
lab, on = 'insufficient_data', None
if n >= 15 and t[-1] - t[0] >= 14:
    # best single-step split by SSE (prefix sums)
    S = [0.0]
    Q = [0.0]
    for z in x:
        S.append(S[-1] + z)
        Q.append(Q[-1] + z * z)
    bk, bs = 6, 1e18
    for k in range(6, n - 1):
        e = Q[k] - S[k] ** 2 / k + Q[n] - Q[k] - (S[n] - S[k]) ** 2 / (n - k)
        if e < bs:
            bs, bk = e, k
    k = bk
    dm = (S[n] - S[k]) / (n - k) - S[k] / k
    if dm > 0.15:
        b = sorted(x[:k])[k // 2]  # median (refinement) + high mode u (walk/shape)
        u = sorted(x[:k])[3 * k // 4]
        # walk back from k while the 7-window median stays above baseline
        i = min(k - 1, n - 7)
        while i > 0 and sorted(x[i:i + 7])[3] > u + 0.12:
            i -= 1
        o = i + 3
        # k sits in baseline (spike undershoot): scan forward for the rise
        if sorted(x[k - 2:k + 3])[2] <= b + 0.12:
            o = k
            while o < n - 4 and sorted(x[o:o + 5])[2] <= b + 0.15:
                o += 1
        # refine: first 3-window median above baseline
        while o < n - 2 and sorted(x[o:o + 3])[1] <= b + 0.15:
            o += 1
        o = min(o, n - 1)
        on = (t[o - 1] + t[o]) / 2 if o else t[0]
        # shape: peak vs late-post vs high baseline
        post = x[k:]
        pk = sorted(post)[9 * len(post) // 10]
        h = len(post) // 2
        early = sorted(post[:h])[h // 2]
        late = sorted(post[h:])[(len(post) - h) // 2]
        if late < (u + pk) / 2 and pk - u > 0.4:
            lab = 'spike_recovery'
        elif late - early > 0.12:
            lab = 'sustained_rise'
        else:
            lab = 'step_stable'
        # confirmation: enough post-onset readings spanning enough time
        if n - o < 7 or t[-1] - t[o] < 14:
            ec = sum(1 for z in x[o:] if z > b + 0.15)
            if 2 <= ec <= 5 and t[-1] - on < 7 and max(x[-2:]) > b + 0.3:
                lab = 'insufficient_data'
            else:
                lab = 'no_change'
            on = None
    else:
        # short spike the single split misses: a bump above baseline, recovered by the end
        a = sorted(x)[n // 2]
        w, wi = 0, 0
        for i in range(n - 4):
            m = sorted(x[i:i + 5])[2]
            if m > w:
                w, wi = m, i
        e = sorted(x[-10:])[5]
        if w - a > 0.45 and e - a < 0.2:
            up = [j for j in range(max(0, wi - 8), min(n, wi + 13)) if x[j] > a + 0.3]
            if len(up) >= 3 and t[up[-1]] - t[up[0]] >= 2.5:
                lab = 'spike_recovery'
                on = (t[wi - 1] + t[wi]) / 2 if wi else t[0]
            else:
                lab = 'no_change'
        else:
            lab = 'no_change'

open(O + '/' + f[:-3] + '.out', 'w').write(json.dumps({'label': lab, 'onset_time': on}))
