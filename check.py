#!/usr/bin/env python3
"""Combinatorial and series checks for 201-avoiding ascent sequences (Python standard library only).

Companion to symbolic.py. It checks, by exact integer/rational arithmetic:
 1. brute force (n <= NB): appending x to a 201-avoiding ascent sequence keeps it 201-avoiding iff x is
    'active' (outside every open interval (x_j, x_i), i < j, x_i > x_j); the last letter is the maximum or
    the largest active label below it; and the multiset of states (k, flag, s) equals the transfer
    rules 1-3 of He's Section 2 (k = active labels below the maximum m, s = ascents - m);
 2. the rules satisfy He's functional equation (4) coefficientwise in z as polynomials in u, v (n <= NF);
 3. J'(1) = 0, i.e. z - (1-2z) G(1) + z G'(1) = 0, to order NF;
 4. He's scalar equation (10): P(v) (J0(v) - M - z P(v)) = c(z) does not depend on v
    (evaluated at several rational v, to the order the truncation allows), and c = z^-2 (1 + O(z));
 5. the branch Y(0) = 1 of Guttmann-Kotesovec's cubic (3.1) gives F = y1 + Y/(12 z^3) with
    integer coefficients equal to the transfer-rule counts for n <= NMAX, and to the OEIS A202062
    data field; the printed form y2/(12x^3) - y1 would need y2(0) = -1, which is not a root;
 6. Guttmann-Kotesovec's order-5 recurrence holds for n <= NMAX.
"""
from fractions import Fraction as Fr
from collections import defaultdict

NB, NF, NMAX = 10, 22, 300

# OEIS A202062 data field (n = 0..27), fetched 2026-12-08
A202062 = [1, 1, 2, 5, 15, 52, 201, 843, 3764, 17659, 86245, 435492, 2261769, 12033165, 65369590,
           361661809, 2033429427, 11597912588, 67004252081, 391599609911, 2312726369640,
           13789161819383, 82932744795049, 502777950712812, 3070529443569777, 18879637374473465,
           116815588935673706, 727011479685559453]

out = []
def say(s=""):
    out.append(s)

# ---------------------------------------------------------------- 1. brute force
def has201(w):
    n = len(w)
    for i in range(n):
        for j in range(i + 1, n):
            if w[j] < w[i]:
                for k in range(j + 1, n):
                    if w[j] < w[k] < w[i]:
                        return True
    return False

def asc(w):
    return sum(1 for i in range(len(w) - 1) if w[i] < w[i + 1])

def active_set(w, top):
    forb = set()
    for i in range(len(w)):
        for j in range(i + 1, len(w)):
            if w[i] > w[j]:
                forb.update(range(w[j] + 1, w[i]))
    return [x for x in range(top + 1) if x not in forb]

def state(w):
    m = max(w)
    act = active_set(w, m)
    k = sum(1 for x in act if x < m)
    s = asc(w) - m
    flag = 1 if w[-1] == m else 0
    below = [x for x in act if x < m]
    assert s >= 0 and 0 in act and m in act
    assert flag == 1 or w[-1] == max(below), w      # last letter = max or largest active label below it
    return (k, flag, s)

def transfer_levels(N):
    cur = {(0, 1, 0): 1}
    levels = [cur]
    for _ in range(2, N + 1):
        nxt = defaultdict(int)
        for (k, f, s), c in cur.items():
            for kp in range(1, k + 1):          # rule 1: active label of rank kp below the maximum
                nxt[(kp, 0, s)] += c
            if f == 1:                           # rule 2: repeat the maximum, no new ascent
                nxt[(k, 1, s)] += c
            else:                                # rule 2: return to the maximum, new ascent
                nxt[(k, 1, s + 1)] += c
            for r in range(1, s + 2):            # rule 3: new record m + r
                nxt[(k + r, 1, s + 1 - r)] += c
        cur = dict(nxt)
        levels.append(cur)
    return levels

levels = transfer_levels(max(NB, NF + 1))
say("# check.py output\n")
say("## 1. Brute force against the transfer rules\n")
words = [(0,)]
n_ext = 0
for n in range(1, NB + 1):
    st = defaultdict(int)
    for w in words:
        st[state(w)] += 1
    assert dict(st) == levels[n - 1], n
    say(f"n = {n:2d}: {len(words):6d} avoiders, {len(st):4d} states, state multiset = transfer rules")
    if n == NB:
        break
    nxt = []
    for w in words:
        top = asc(w) + 1
        act = set(active_set(w, top))
        for x in range(top + 1):
            ok = not has201(w + (x,))
            assert ok == (x in act), (w, x)
            n_ext += 1
            if ok:
                nxt.append(w + (x,))
    words = nxt
say(f"\nlegal extension <=> active label: checked on all {n_ext} one-letter extensions of avoiders of length < {NB}")

# ---------------------------------------------------------------- 2. functional equation (4)
say("\n## 2. He's functional equation (4), coefficientwise\n")
# polynomials in (u, v) as dicts {(i, j): coeff}; series in z as lists of such dicts
def padd(p, q, c=1):
    r = dict(p)
    for key, val in q.items():
        r[key] = r.get(key, 0) + c * val
    return {key: val for key, val in r.items() if val}
def pmul(p, q):
    r = defaultdict(int)
    for (i1, j1), c1 in p.items():
        for (i2, j2), c2 in q.items():
            r[(i1 + i2, j1 + j2)] += c1 * c2
    return {key: val for key, val in r.items() if val}
Tz = [dict()] + [defaultdict(int) for _ in range(NF + 1)]
for n in range(1, NF + 2):
    for (k, f, s), c in levels[n - 1].items():
        Tz[n][(s, k)] += c                      # u^s v^k
Tz = [dict(t) for t in Tz]
Hz, Gz = [], []
for t in Tz:
    hh, gg = defaultdict(int), defaultdict(int)
    for (i, j), c in t.items():
        hh[(i, 0)] += c                          # H(u) = T(u, 1)
        gg[(0, i + j)] += c                      # G(v) = T(v, v)
    Hz.append(dict(hh)); Gz.append(dict(gg))
one = {(0, 0): 1}
u_ = {(1, 0): 1}; v_ = {(0, 1): 1}
umv = padd(u_, v_, -1)                           # u - v
omv = padd(one, v_, -1)                          # 1 - v
# K = a(1-v)(u-v) + z v (u-v)(a + z u) - z u v (1-v), a = 1 - z: collect by powers of z
K0 = pmul(omv, umv)
K1 = padd(padd({}, pmul(omv, umv), -1), padd(pmul(v_, umv), pmul(pmul(u_, v_), omv), -1))
K2 = padd(pmul(pmul(v_, umv), u_), pmul(v_, umv), -1)
Kz = [K0, K1, K2]
# RHS = z(1-v)(u-v) + z v (u-v)(a + z u) H - z v^2 (1-v) G
c1 = pmul(v_, umv)                               # v(u-v), multiplies (1 - z + z u) H
for n in range(0, NF + 1):
    lhs = {}
    for j, Kj in enumerate(Kz):
        if n - j >= 0:
            lhs = padd(lhs, pmul(Kj, Tz[n - j]))
    rhs = pmul(omv, umv) if n == 1 else {}
    if n - 1 >= 0:
        rhs = padd(rhs, pmul(c1, Hz[n - 1]))
        rhs = padd(rhs, pmul(pmul(pmul(v_, v_), omv), Gz[n - 1]), -1)
    if n - 2 >= 0:
        rhs = padd(rhs, pmul(c1, Hz[n - 2]), -1)
        rhs = padd(rhs, pmul(pmul(c1, u_), Hz[n - 2]))
    assert padd(lhs, rhs, -1) == {}, n
say(f"K T = z(1-v)(u-v) + z v(u-v)(a+zu) H(u) - z v^2 (1-v) G(v) holds for the coefficients of z^0..z^{NF}")

# ---------------------------------------------------------------- 3. J'(1) = 0
say("\n## 3. J'(1) = 0\n")
G1 = [sum(t.values()) for t in Tz]                       # G(1) = T(1,1), coefficient of z^n
G1p = [sum((i + j) * c for (i, j), c in t.items()) for t in Tz]   # G'(1)
for n in range(0, NF + 1):
    val = (1 if n == 1 else 0) - G1[n] + (2 * G1[n - 1] if n >= 1 else 0) + (G1p[n - 1] if n >= 1 else 0)
    assert val == 0, n
say(f"z - (1-2z) G(1) + z G'(1) = 0 through z^{NF}")

# ---------------------------------------------------------------- 4. scalar equation (10)
say("\n## 4. He's scalar equation (10) at rational v\n")
L = NF          # Laurent series stored as {exponent: Fraction}, truncated at exponent > L
def lad(*xs):
    r = defaultdict(Fr)
    for sgn, x in xs:
        for e, c in x.items():
            r[e] += sgn * c
    return {e: c for e, c in r.items() if c and e <= L}
def lmul(x, y):
    r = defaultdict(Fr)
    for e1, c1 in x.items():
        for e2, c2 in y.items():
            if e1 + e2 <= L:
                r[e1 + e2] += c1 * c2
    return {e: c for e, c in r.items() if c}
def linv(x):   # inverse of a series with nonzero constant term and no negative exponents
    assert min(x) == 0
    r = {0: 1 / Fr(x[0])}
    for n in range(1, L + 1):
        s = sum(x.get(i, 0) * r.get(n - i, 0) for i in range(1, n + 1))
        r[n] = -s / Fr(x[0])
    return {e: c for e, c in r.items() if c}
def const(c, e=0):
    return {e: Fr(c)} if c else {}
Z = {1: Fr(1)}
a_ = {0: Fr(1), 1: Fr(-1)}
inv_a = linv(a_)
h_ = {0: Fr(1), 1: Fr(-1), 2: Fr(1)}
d_ = {0: Fr(1), 1: Fr(-3), 2: Fr(1)}
zinv = {-1: Fr(1)}
zinv2 = {-2: Fr(1)}
T11 = {n: Fr(G1[n]) for n in range(len(G1)) if G1[n]}
J1 = lad((1, const(2, -1)), (1, Z), (1, const(-2)), (1, lmul(Z, T11)))
M = lad((1, lmul(Z, J1)), (1, a_))
cs = {}
VALUES = [Fr(2), Fr(3), Fr(-1), Fr(1, 2), Fr(5, 3)]
for v0 in VALUES:
    Gv = {n: Fr(sum(c * v0 ** (i + j) for (i, j), c in Tz[n].items())) for n in range(len(Tz))}
    Gv = {e: c for e, c in Gv.items() if c}
    av1 = lad((1, lmul(a_, const(v0))), (-1, const(1)))          # a v0 - 1
    inv_av1 = linv(av1)
    g = lad((-1, lmul(lmul(a_, zinv2), const(1 / v0 ** 2))), (1, lmul(lmul(h_, zinv2), const(1 / v0))),
            (1, inv_av1), (-1, lmul(a_, zinv)))
    J = lad((1, const(1)), (-1, lmul(a_, const(v0))), (-1, g), (-1, lmul(lmul(const(v0), av1), Gv)))
    J0 = lad((1, lmul(lmul(Z, a_), const(v0 ** 2))), (1, lmul({2: Fr(1), 1: Fr(-1)}, const(v0))),
             (-1, const(v0)), (1, lmul(lmul(a_, zinv), const(1 / v0 ** 2))), (-1, lmul(lmul(h_, zinv), const(1 / v0))),
             (1, lmul(lmul(Z, inv_a), const(1 / (v0 - 1) ** 2))), (-1, lmul(lmul(d_, inv_a), const(1 / (v0 - 1)))),
             (-1, lmul(Z, inv_av1)), (1, const(1)))
    # J0 above: z a v^2 + (z^2 - z - 1) v + a/(z v^2) - h/(z v) + z/(a(v-1)^2) - d/(a(v-1)) - z/(av-1) + 1
    Pv = lad((1, J), (-1, J1))
    X = lmul(Pv, lad((1, J0), (-1, M), (-1, lmul(Z, Pv))))
    cs[v0] = X
ref = cs[VALUES[0]]
top = L - 3      # P is known to z^L and starts at z^-2, so X is reliable through z^(L-3)
for v0 in VALUES[1:]:
    for e in range(-6, top + 1):
        assert cs[v0].get(e, 0) == ref.get(e, 0), (v0, e)
assert min(e for e in ref if ref[e]) == -2 and ref[-2] == 1
say("P(v) (J0(v) - M - z P(v)) at v = " + ", ".join(str(x) for x in VALUES) + f": the same Laurent series through z^{top}")
say("c(z) = " + " + ".join(f"({ref[e]}) z^{e}" for e in range(-2, 4) if ref.get(e)) + " + ...   (leading term z^-2, as claimed)")

# ---------------------------------------------------------------- 5. the cubic
say("\n## 5. Guttmann-Kotesovec cubic (3.1), branch Y(0) = 1\n")
def pm(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            r[i + j] += x * y
    return r
zm1 = [-1, 1]
hP = [1, -1, 1]
Qp = [1, 229, 270, -1695, 1430, -235, 1]
Wp = [1, -522, -8955, 37950, -70998, 131562, -253239, 316290, -218058, 80090, -14631, 510, 1]
c3 = [4 * x for x in pm(pm(zm1, zm1), zm1)]             # 4 (z-1)^3
c1 = [-3 * x for x in pm(pm(zm1, hP), Qp)]              # -3 (z-1) h Q
NY = NMAX + 4
Y, Y2, Y3 = [], [], []
for n in range(NY + 1):
    # coefficient of z^n in c3 Y^3 + c1 Y + W, with Y_n unknown: equals R + Y_n * dE, dE = -9 at Y_0 = 1
    if n == 0:
        Y.append(1); Y2.append(1); Y3.append(1)
        assert 4 * (-1) + (-3) * (-1) * 1 + 1 == 0
        continue
    y2r = sum(Y[i] * Y[n - i] for i in range(1, n))               # [z^n] Y^2 without Y_n terms
    y3r = sum(Y2[i] * Y[n - i] for i in range(1, n)) + y2r * Y[0]  # [z^n] Y^3 without Y_n terms
    R = sum(c3[j] * (y3r if j == 0 else Y3[n - j]) for j in range(len(c3)) if n - j >= 0)
    R += sum(c1[j] * Y[n - j] for j in range(1, len(c1)) if n - j >= 0)
    R += Wp[n] if n < len(Wp) else 0
    dE = c3[0] * 3 + c1[0]                                        # d/dY at z = 0, Y = 1
    assert dE == -9 and R % 9 == 0
    yn = R // 9
    Y.append(yn)
    Y2.append(y2r + 2 * Y[0] * yn)
    Y3.append(y3r + 3 * Y[0] ** 2 * yn)
# 12 z^3 y1 = (z^4 + 26 z^3 - 45 z^2 + 18 z + 1)/(z - 1) = -(numerator) * sum z^i
num = [1, 18, -45, 26, 1]
R12 = [-sum(num[: min(i, 4) + 1]) for i in range(NY + 1)]
tot = [Y[i] + R12[i] for i in range(NY + 1)]                   # = 12 z^3 F
assert tot[0] == tot[1] == tot[2] == 0, tot[:3]
assert all(x % 12 == 0 for x in tot)
Fseries = [tot[n + 3] // 12 for n in range(NMAX + 1)]
counts = [1] + [sum(lv.values()) for lv in transfer_levels(NMAX)]
assert Fseries[:len(A202062)] == A202062
assert counts[:len(A202062)] == A202062
assert Fseries == counts[:NMAX + 1]
say(f"Y has integer coefficients; 12 z^3 (y1 + Y/(12 z^3)) has zero z^0, z^1, z^2 terms; all coefficients divisible by 12")
say(f"F = y1 + Y/(12 z^3) equals the transfer-rule counts for n = 0..{NMAX}, and OEIS A202062 (n = 0..{len(A202062) - 1})")
say(f"a({NMAX}) = {counts[NMAX]}")
say("printed form y2/(12x^3) - y1: the z^-3 pole cancels only if y2(0) = -1, but PGK(0, -1) = "
    f"{4 * (-1) ** 3 * (-1) ** 3 - 3 * (-1) * 1 * 1 * (-1) + 1} != 0, so the rational term must be added")

# ---------------------------------------------------------------- 6. GK recurrence
say("\n## 6. Guttmann-Kotesovec recurrence\n")
u = counts
for n in range(0, NMAX - 4):
    val = ((2 * n * n + n) * u[n] + (6 * n * n + 45 * n + 60) * u[n + 1] + (-34 * n * n - 263 * n - 480) * u[n + 2]
           + (44 * n * n + 421 * n + 984) * u[n + 3] + (-20 * n * n - 235 * n - 684) * u[n + 4]
           + (2 * n * n + 31 * n + 120) * u[n + 5])
    assert val == 0, n
say(f"(2n^2+n)u(n) + ... + (2n^2+31n+120)u(n+5) = 0 for n = 0..{NMAX - 5}")
say("\nAll checks passed.")
print("\n".join(out))
