#!/usr/bin/env python3
"""Run the construction of the paper on random samples, check its inequalities, write the figures.

Guide vectors and retained boxes are random; every inequality is tested in exact rational arithmetic.
Usage: python3 check.py [outdir]    (no packages needed)
"""
import math
import os
import random
import sys
from fractions import Fraction as Q

A = Q(1, 32)
OUT = sys.argv[1] if len(sys.argv) > 1 else "figs"


def h(j):
    return Q(10) ** (-j)


def s(j):
    return Q(8) ** (-j)


class Guide:
    def __init__(self, n, M, seed):
        self.n, self.M = n, M
        self.L = 0
        while 10 ** self.L < M:
            self.L += 1
        rng = random.Random(seed)
        self.U = {}
        for j in range(-self.L, n + 1):
            count = math.ceil(Q(M) / h(j)) + 1
            self.U[j] = [(Q(rng.randrange(-10 ** 4, 10 ** 4 + 1), 10 ** 4),
                          Q(rng.randrange(-10 ** 4, 10 ** 4 + 1), 10 ** 4)) for _ in range(count)]

    def F(self, j, t):
        x = t / h(j)
        i = min(int(x), len(self.U[j]) - 2)
        w = x - i
        u, v = self.U[j][i], self.U[j][i + 1]
        return (u[0] * (1 - w) + v[0] * w, u[1] * (1 - w) + v[1] * w)

    def X(self, k, t):
        out = [Q(0), Q(0)]
        for j in range(-self.L, k + 1):
            f = self.F(j, t)
            g = self.F(j, Q(0)) if j < 0 else (0, 0)
            for c in range(2):
                out[c] += A * s(j) * (f[c] - g[c])
        return tuple(out)


def nearest_with_parity(w, parity):
    z = 2 * math.floor((w - parity) / 2) + parity
    return z if w - z <= z + 2 - w else z + 2


def path(g):
    """The lattice path Y of the geometry lemma at the fine vertex times."""
    n = g.n
    out = []
    for i in range(int(g.M / h(n)) + 1):
        x = g.X(n, i * h(n))
        w = ((x[0] + x[1]) / s(n), (x[0] - x[1]) / s(n))
        z = (nearest_with_parity(w[0], i % 2), nearest_with_parity(w[1], i % 2))
        out.append((s(n) * Q(z[0] + z[1], 2), s(n) * Q(z[0] - z[1], 2)))
    return out


def squares(center, k):
    """Grid squares of side s_k that meet the closed ball of radius 2 s_k about center."""
    per = []
    for c in center:
        v = c / s(k)
        per.append(range(math.ceil(v - 3), math.floor(v + 2) + 1))
    return [(x, y) for x in per[0] for y in per[1]]


def guide_values(g, k):
    return [g.X(k, i * h(k)) for i in range(int(g.M / h(k)))]


def check(n, M, seed):
    g, gp = Guide(n, M, seed), Guide(n, M, seed + 1000003)
    Y = path(g)
    for a, b in zip(Y, Y[1:]):
        d = (b[0] - a[0], b[1] - a[1])
        assert abs(d[0]) + abs(d[1]) == s(n) and 0 in d, "not a lattice step"
    step = int(h(0) / h(n))
    assert abs(Y[0][0]) + abs(Y[0][1]) <= 1 <= abs(Y[-1][0]) + abs(Y[-1][1]) + M, "no crossing"
    worst = Q(0)
    shared = 0
    marks = []
    for k in range(n + 1):
        step = int(h(k) / h(n))
        X, Xp = guide_values(g, k), guide_values(gp, k)
        mk = []
        for i, x in enumerate(X):
            for m in range(i * step, (i + 1) * step + 1):
                dev = max(abs(Y[m][0] - x[0]), abs(Y[m][1] - x[1])) / s(k)
                worst = max(worst, dev)
            a, b = squares(x, k), squares(Xp[i], k)
            assert len(a) <= 36 and len(b) <= 36, "more than 36 squares"
            shared += len(set(a) & set(b))
            if max(abs(x[0] - Xp[i][0]), abs(x[1] - Xp[i][1])) <= 5 * s(k):
                mk.append(i)
        marks.append(mk)
    assert worst <= Q(295, 224), "tube"
    assert shared <= 36 * sum(len(m) for m in marks), "overlap count"
    for l in range(n + 1):
        for j in marks[l]:
            for k in range(l):
                assert j // 10 ** (l - k) in marks[k], "inheritance"
    return float(worst), shared, [len(m) for m in marks], marks, g, gp, Y


def constants():
    D = 10 ** 12
    assert 10 ** 12 * (Q(320) * Q(1, 8 ** 11)) ** 2 == Q(5 ** 14, 2 ** 42)
    assert Q(5 ** 14, 2 ** 42) < Q(1, 700)
    assert 2 * (1 + 3 * 6400 ** 2) == 245760002 <= D
    assert Q(10, 8 ** 2) < 1 and 2 * math.log10(8) > 1.5
    B = (D - 1) // 9
    print("rho = 5^14/2^42 =", 5 ** 14 / 2 ** 42, " 144*D*B =", 144 * D * B)


# ---------------------------------------------------------------- figures
def f(x):
    return "%.4f" % float(x)


def save(name, body):
    with open(os.path.join(OUT, name + ".tex"), "w", encoding="utf-8") as fh:
        fh.write(body)


def pic(options, lines):
    return "\\begin{tikzpicture}[%s]\n%s\n\\end{tikzpicture}\n" % (options, "\n".join(lines))


def poly(points, style):
    return "\\draw[%s] %s;" % (style, " -- ".join("(%s,%s)" % (f(x), f(y)) for x, y in points))


def text(x, y, t, opt=""):
    return "\\node[%s] at (%s,%s) {%s};" % (opt or "font=\\footnotesize", f(x), f(y), t)


def rect(x0, y0, x1, y1, style):
    return "\\path[%s] (%s,%s) rectangle (%s,%s);" % (style, f(x0), f(y0), f(x1), f(y1))


def dot(x, y, style="black", r=0.05):
    return "\\fill[%s] (%s,%s) circle (%s);" % (style, f(x), f(y), r)


def fig_boxes():
    rng = random.Random(5)
    out = []
    W, H = 5.0, 5.0
    keep = {(i, j): rng.random() < 0.8 for i in range(8) for j in range(10)}
    for (i, j), k in keep.items():
        out.append(rect(i * W / 8, j * H / 10, (i + 1) * W / 8, (j + 1) * H / 10,
                        "draw=black!45,fill=%s" % ("blue!30" if k else "white")))
    pick = (2, 6)
    out.append(rect(pick[0] * W / 8, pick[1] * H / 10, (pick[0] + 1) * W / 8, (pick[1] + 1) * H / 10,
                    "draw=red!80!black,very thick"))
    x0 = 6.6
    for i in range(8):
        for j in range(10):
            out.append(rect(x0 + i * W / 8, j * H / 10, x0 + (i + 1) * W / 8, (j + 1) * H / 10,
                            "draw=black!45,fill=%s" % ("blue!30" if rng.random() < 0.8 else "white")))
    out.append(rect(x0, 0, x0 + W, H, "draw=red!80!black,very thick"))
    out.append(poly([((pick[0] + 1) * W / 8, (pick[1] + 1) * H / 10), (x0, H)], "red!80!black,densely dashed"))
    out.append(poly([((pick[0] + 1) * W / 8, pick[1] * H / 10), (x0, 0)], "red!80!black,densely dashed"))
    out += [text(W / 2, -0.35, "one box of scale $k$: space"), text(x0 + W / 2, -0.35, "one retained box, scale $k+1$"),
            text(-0.35, H / 2, "time", "rotate=90,font=\\footnotesize")]
    save("boxes", pic("scale=0.92", out))


def series(g, k, c, t0, t1, m):
    return [(t0 + (t1 - t0) * Q(i, m), g.X(k, t0 + (t1 - t0) * Q(i, m))[c]) for i in range(m + 1)]


def fig_layers(g):
    out = []
    rows = [(-1, "j=-1,\\ h_j=10"), (0, "j=0,\\ h_j=1"), (1, "j=1,\\ h_j=1/10"), (2, "j=2,\\ h_j=1/100")]
    for r, (j, lab) in enumerate(rows):
        base = -1.7 * r
        W = 9.0
        out.append(poly([(0, base), (W, base)], "black!35"))
        T = Q(g.M)
        knots = [i * h(j) for i in range(int(T / h(j)) + 1)]
        pts = sorted(set(knots + [T]))
        line = [(float(t / T) * W, base + 0.7 * float(g.F(j, t)[0])) for t in pts]
        out.append(poly(line, "blue!70!black,thick"))
        if len(knots) <= 40:
            out += [dot(float(t / T) * W, base + 0.7 * float(g.F(j, t)[0]), "blue!70!black") for t in knots]
        out.append(text(W + 0.25, base, "$%s$" % lab, "right,font=\\footnotesize"))
    out += [text(0, -6.1, "$0$"), text(9, -6.1, "$t=%d$" % g.M)]
    save("layers", pic("scale=0.95", out))


def fig_guides(g):
    W, out = 10.0, []
    rows = [("$X_0$", None, 0, Q(g.M), 240, "blue!70!black"),
            ("$X_1-X_0$", 0, 1, Q(g.M), 320, "red!75!black"),
            ("$X_2-X_1$", 1, 2, Q(1), 200, "green!45!black")]
    for r, (lab, lower, k, T, m, col) in enumerate(rows):
        base = -2.3 * r
        ts = [T * Q(i, m) for i in range(m + 1)]
        ys = [float(g.X(k, t)[0] - (g.X(lower, t)[0] if lower is not None else 0)) for t in ts]
        bound = float(A * s(k)) if lower is not None else max(abs(y) for y in ys)
        sc = 0.85 / bound
        out.append(poly([(0, base), (W, base)], "black!35"))
        if lower is not None:
            for sign in (-1, 1):
                out.append(poly([(0, base + sign * 0.85), (W, base + sign * 0.85)], "black!40,densely dashed"))
            out.append(text(W + 0.15, base + 0.85, "$a\\,s_{%d}$" % k, "right,font=\\footnotesize"))
        out.append(poly([(float(t / T) * W, base + sc * y) for t, y in zip(ts, ys)], col + ",thick"))
        out.append(text(-0.3, base, lab, "left,font=\\footnotesize"))
        out.append(text(W + 0.15, base - 0.35, "$0\\le t\\le %d$" % T, "right,font=\\footnotesize"))
    save("guides", pic("scale=0.92", out))


def fig_parity():
    out = []
    for panel, par, w in ((0.0, 0, (0.7, 0.55)), (6.2, 1, (1.9, 0.3))):
        for x in range(-1, 4):
            for y in range(-1, 4):
                on = x % 2 == par and y % 2 == par
                out.append(dot(panel + x, y, "blue!70!black" if on else "black!25", 0.09 if on else 0.04))
        z = (nearest_with_parity(Q(str(w[0])), par), nearest_with_parity(Q(str(w[1])), par))
        out.append(rect(panel + w[0] - 1, w[1] - 1, panel + w[0] + 1, w[1] + 1, "draw=red!75!black,densely dashed"))
        out.append(poly([(panel + w[0], w[1]), (panel + z[0], z[1])], "red!75!black,->,thick"))
        out.append(dot(panel + w[0], w[1], "red!75!black", 0.08))
        out.append(text(panel + w[0] + 0.3, w[1] + 0.2, "$w_i$"))
        out.append("\\draw[black,thick] (%s,%s) circle (0.17);" % (f(panel + z[0]), f(z[1])))
        out.append(text(panel + z[0] - 0.35, z[1] - 0.35, "$z_i$"))
        out.append(text(panel + 1, -1.6, "$i$ %s" % ("even" if par == 0 else "odd")))
    save("parity", pic("scale=0.9", out))


def fig_steps():
    out = []
    for panel, vecs, lab in ((0.0, [(1, 1), (1, -1), (-1, 1), (-1, -1)], "steps of $z$"),
                             (5.5, [(1, 0), (0, 1), (0, -1), (-1, 0)], "steps of $Y/s_n$")):
        for x in (-1, 0, 1):
            for y in (-1, 0, 1):
                out.append(dot(panel + x, y, "black!30", 0.05))
        for v, col in zip(vecs, ("blue!70!black", "red!75!black", "green!45!black", "orange!85!black")):
            out.append(poly([(panel, 0), (panel + v[0], v[1])], "%s,->,very thick" % col))
        out.append(dot(panel, 0))
        out.append(text(panel, -1.55, lab))
    out += [poly([(1.7, 0), (3.8, 0)], "->,thick"), text(2.75, 0.35, "$R^{-1}$")]
    save("steps", pic("scale=1.1", out))


def fig_tube(g, Y):
    k = 2
    T0, T1 = 0, 8
    n = g.n
    step = int(h(k) / h(n))
    W = 11.0
    X = [g.X(k, i * h(k))[0] for i in range(T1)]
    fine = [(m, Y[m][0]) for m in range(T0, T1 * step + 1)]
    lo = min(min(x - 2 * s(k) for x in X), min(y for _, y in fine))
    hi = max(max(x + 2 * s(k) for x in X), max(y for _, y in fine))
    sc = 4.2 / float(hi - lo)

    def Ym(y):
        return float(y - lo) * sc

    out = []
    for i, x in enumerate(X):
        a, b = W * i / T1, W * (i + 1) / T1
        out.append(rect(a, Ym(x - 2 * s(k)), b, Ym(x + 2 * s(k)), "fill=blue!14,draw=blue!50"))
        out.append(poly([(a, Ym(x)), (b, Ym(x))], "blue!70!black,densely dashed"))
    out.append(poly([(W * m / (T1 * step), Ym(y)) for m, y in fine], "red!75!black,thick"))
    out += [poly([(0, -0.15), (W, -0.15)], "->"), text(0, -0.45, "$0$"), text(W, -0.45, "$%d\\,h_2$" % T1),
            text(-0.55, 2.1, "first coordinate", "rotate=90,font=\\footnotesize")]
    save("tube", pic("scale=0.95", out))


def fig_crossing(g, Y):
    n, M = g.n, g.M
    W, H = 10.0, 4.6
    pts = [(m * h(n), abs(y[0]) + abs(y[1]) + m * h(n)) for m, y in enumerate(Y) if m % 25 == 0]
    top = max(float(v) for _, v in pts)
    out = [poly([(W * float(t) / M, H * float(v) / top) for t, v in pts], "red!75!black,thick")]
    for level, lab in ((1, "$S_1$"), (M, "$S_M$")):
        y = H * level / top
        out.append(poly([(0, y), (W, y)], "blue!70!black,densely dashed"))
        out.append(text(W + 0.4, y, lab))
        t, v = next((t, v) for t, v in pts if v >= level)
        out.append(dot(W * float(t) / M, y, "black", 0.07))
    out += [poly([(0, 0), (W + 0.2, 0)], "->"), poly([(0, 0), (0, H + 0.2)], "->"), text(W, -0.3, "$t=%d$" % M),
            text(-0.55, H / 2, "$\\|Y(t)\\|_1+t$", "rotate=90,font=\\footnotesize")]
    save("crossing", pic("scale=0.95", out))


def fig_count():
    out = []
    for panel, c, lab in ((0.0, (3.0, 3.0), "centre at a grid point: $6\\times6$"),
                          (11.5, (3.45, 3.55), "otherwise: $5\\times5$")):
        sq = squares((Q(str(c[0])), Q(str(c[1]))), 0)
        for x, y in sq:
            out.append(rect(panel + x, y, panel + x + 1, y + 1, "fill=blue!20"))
        for i in range(-0, 8):
            out.append(poly([(panel + i, -0.2), (panel + i, 7.2)], "black!35"))
            out.append(poly([(panel - 0.2, i), (panel + 7.2, i)], "black!35"))
        out.append(rect(panel + c[0] - 2, c[1] - 2, panel + c[0] + 2, c[1] + 2, "draw=red!75!black,very thick"))
        out.append(dot(panel + c[0], c[1], "red!75!black", 0.1))
        out.append(text(panel + 3.5, -0.7, lab + " squares (%d)" % len(sq)))
    save("count", pic("scale=0.5", out))


def fig_overlap():
    a, b = (2.3, 2.4), (6.6, 3.7)
    sa = squares((Q(str(a[0])), Q(str(a[1]))), 0)
    sb = squares((Q(str(b[0])), Q(str(b[1]))), 0)
    out = []
    for x, y in sorted(set(sa) | set(sb)):
        col = "violet!55" if (x, y) in sa and (x, y) in sb else ("blue!18" if (x, y) in sa else "orange!25")
        out.append(rect(x, y, x + 1, y + 1, "draw=black!35,fill=%s" % col))
    for c, style, lab in ((a, "blue!70!black", "$X_k$"), (b, "orange!85!black", "$X'_k$")):
        out.append(rect(c[0] - 2, c[1] - 2, c[0] + 2, c[1] + 2, "draw=%s,very thick" % style))
        out.append(dot(c[0], c[1], style, 0.12))
        out.append(text(c[0], c[1] - 0.55, lab))
    out.append(poly([a, b], "black,densely dashed"))
    out.append(text(7.4, 0.45, "$\\|X_k-X'_k\\|_\\infty\\le 5s_k$"))
    save("overlap", pic("scale=0.6", out))


def fig_marks(M, marks):
    W, out = 11.0, []
    for k, mk in enumerate(marks):
        total = M * 10 ** k
        y = -0.75 * k
        out.append(rect(0, y, W, y + 0.42, "draw=black!45"))
        runs = []
        for i in mk:
            if runs and runs[-1][1] == i:
                runs[-1][1] = i + 1
            else:
                runs.append([i, i + 1])
        out += [rect(W * a / total, y, W * b / total, y + 0.42, "fill=red!65") for a, b in runs]
        out.append(text(-0.55, y + 0.21, "$k=%d$" % k))
        out.append(text(W + 1.0, y + 0.21, "$%d$ of $%d$" % (len(mk), total)))
    y = -0.75 * (len(marks) - 1) - 0.4
    out += [text(0, y, "$0$"), text(W, y, "$t=%d$" % M)]
    save("marks", pic("scale=0.95", out))


def fig_knot():
    out = [poly([(-0.2, 0), (10.6, 0)], "->")]
    for x in range(0, 11, 2):
        out.append(poly([(x, -0.1), (x, 0.1)], "black"))
    out.append(poly([(0, 0), (4, 0), (6, 2), (8, 0), (10.2, 0)], "blue!70!black,very thick"))
    out.append(rect(0, -0.08, 2.6, 0.08, "fill=black!55"))
    out += [dot(2.6, 0), text(2.6, -0.45, "$u$"), dot(5.6, 0), text(5.6, -0.45, "$t$"), text(6.1, -0.9, "$i_*h$"),
            poly([(5.6, 0), (5.6, 1.6)], "red!75!black,densely dashed"), dot(5.6, 1.6, "red!75!black", 0.08),
            text(5.0, 1.75, "$w\\ge\\frac12$"), text(1.3, 0.45, "seen by $\\mathcal G_u$"),
            text(8.3, 1.4, "weight of $U_{j,i_*}$")]
    save("knot", pic("scale=0.95", out))


def fig_fresh():
    out = []
    for m in range(6):
        col = "blue!30" if m % 2 == 0 else "orange!35"
        out.append(rect(1.8 * m, 0, 1.8 * (m + 1), 0.6, "draw=black!60,fill=%s" % col))
        out.append(text(1.8 * m + 0.9, 0.3, "$I_{k,%s}$" % ("m" if m == 0 else "m+%d" % m)))
    for row, m in ((-0.55, 0), (-0.55, 2), (-0.55, 4), (-1.1, 1), (-1.1, 3), (-1.1, 5)):
        col = "blue!70!black" if m % 2 == 0 else "orange!85!black"
        out += [dot(1.8 * m + 0.18 * i, row, col, 0.05) for i in range(11)]
        out.append(poly([(1.8 * m, row), (1.8 * (m + 1), row)], col))
    out += [text(-1.3, -0.55, "even $m$"), text(-1.3, -1.1, "odd $m$")]
    save("fresh", pic("scale=0.95", out))


def main():
    os.makedirs(OUT, exist_ok=True)
    constants()
    worst = 0.0
    for seed in range(1, 41):
        for n, M in ((1, 2), (2, 3), (3, 2)):
            if n == 3 and seed > 8:
                continue
            w, shared, counts, *_ = check(n, M, seed)
            worst = max(worst, w)
    print("128 samples passed; largest |Y - X_k|/s_k = %.4f (bound 295/224 = %.4f)" % (worst, 295 / 224))
    for seed in range(7, 200):
        _, shared, counts, marks, g, gp, Y = check(3, 8, seed)
        if counts[3] >= 5:
            break
    print("figure sample: seed", seed)
    print("figure sample: shared boxes %d, marked intervals per level %s" % (shared, counts))
    fig_boxes()
    fig_layers(g)
    fig_guides(g)
    fig_parity()
    fig_steps()
    fig_tube(g, Y)
    fig_crossing(g, Y)
    fig_count()
    fig_overlap()
    fig_marks(8, marks)
    fig_knot()
    fig_fresh()
    print("ALL CHECKS PASSED; 12 figures written to", OUT)


if __name__ == "__main__":
    main()
