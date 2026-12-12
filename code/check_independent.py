#!/usr/bin/env python3
"""Independent check of 'Finite Private Implementation Is Undecidable'.

Written from the formulas in compiler.tex, halting.tex and example.tex, with a
different code path from construction.py:
  * branches rebuilt from the paper text and h evaluated as a product of sums
    of squares; coefficients of h extracted by evaluation on an integer grid
    and tensor Lagrange interpolation (construction.py instead multiplies
    truncated coefficient dictionaries);
  * the inverse Vandermonde matrix computed by Gauss-Jordan elimination
    (construction.py uses Lagrange basis polynomials);
  * the orbit simulated on integer counters (construction.py iterates the
    affine branch images).
construction.py is imported ONLY in the final comparison section, from the
directory given as the first argument.

Usage (from the folder that holds this file, construction.py and
program_fixture.json):
    python3 -I -B check_independent.py [<folder with construction.py> [<fixture.json>]]
Both arguments default to the folder of this file and its program_fixture.json.
Standard library only, exact rationals only, reads two files, writes nothing.
"""
import json
import sys
import time
from fractions import Fraction as F
from itertools import product
from math import prod

T0 = time.time()
from pathlib import Path
HERE = Path(__file__).resolve().parent
RUN_DIR = sys.argv[1] if len(sys.argv) > 1 else str(HERE)
FIXTURE = sys.argv[2] if len(sys.argv) > 2 else str(HERE / "program_fixture.json")
with open(FIXTURE, encoding="utf-8") as fh:
    FIX = json.load(fh)
INSTR = [tuple(r) for r in FIX["instructions"]]
N = len(INSTR)
OK = []


def check(cond, label):
    if not cond:
        raise AssertionError(label)
    OK.append(label)


# ---------------------------------------------------------------- paper text
Q, A, Bc, T, U = range(5)                      # coordinates (q, a, b, t, u)
BOX = (F(1, 4), F(1), F(1), F(1), F(1, 4))     # reserve box D_box
# The paper only says "distinct rational codes in [3/4,1]"; the fixture
# comparison needs the same codes as the generator, so use its rule.
CODE = [F(3, 4) + F(j, 4 * max(1, N - 1)) for j in range(N)]
check(len(set(CODE)) == N and all(F(3, 4) <= c <= 1 for c in CODE),
      "codes distinct in [3/4,1]")


def mk(guards, outs):
    """guards: list of (coord, value); outs: 5 functions x -> y_i."""
    return (tuple(guards), tuple(outs))


BR = []          # list of (kind, guards, outs)
for j, ins in enumerate(INSTR):
    q = CODE[j]
    if ins[0] == "halt":
        BR.append(("halt", [(Q, q)],
                   [lambda x, q=q: q, lambda x: x[A], lambda x: x[Bc],
                    lambda x: F(0), lambda x: F(0)]))
    elif ins[0] == "inc":
        _, k, d = ins
        outs = [lambda x, d=d: CODE[d], lambda x: x[A], lambda x: x[Bc],
                lambda x: x[T] / 2, lambda x: F(0)]
        outs[k] = (lambda x, k=k: x[k] / 2)
        BR.append(("inc", [(Q, q)], outs))
    elif ins[0] == "dec":
        _, k, z, p = ins
        outz = [lambda x, z=z: CODE[z], lambda x: x[A], lambda x: x[Bc],
                lambda x: x[T] / 2, lambda x: F(0)]
        BR.append(("dec-zero", [(Q, q), (k, F(1))], outz))
        outp = [lambda x, p=p: CODE[p], lambda x: x[A], lambda x: x[Bc],
                lambda x: x[T] / 2, lambda x: F(0)]
        outp[k] = (lambda x, k=k: 2 * x[k])
        BR.append(("dec-pos", [(Q, q)], outp))
for s in product((0, 1), repeat=4):
    outs = [(lambda x, v=v, s=s: 2 * x[v] - BOX[v] * s[v]) for v in range(4)]
    outs.append(lambda x: F(0))
    BR.append(("reserve", [], outs))
NF = len(BR)


def factor(br, x, y):
    _, g, o = br
    return sum((x[v] - c) ** 2 for v, c in g) + sum(
        (y[i] - o[i](x)) ** 2 for i in range(5))


def h(x, y):
    return prod(factor(b, x, y) for b in BR)


def successors(x):
    """Zero set of h in the cube for fixed x (a sum of squares vanishes iff
    every square vanishes)."""
    out = set()
    for _, g, o in BR:
        if all(x[v] == c for v, c in g):
            y = tuple(f(x) for f in o)
            if all(0 <= v <= 1 for v in y):
                out.add(y)
    return out


# --------------------------------------------- orbit on integer counters
def run_machine(n1, n2, steps):
    """Direct counter-machine run, mapped to (q, 2^-n1, 2^-n2, clock, u)."""
    pc, c = FIX.get("initial", 0), [None, n1, n2]
    pts = [(CODE[pc], F(1, 2 ** n1), F(1, 2 ** n2), F(1), F(1))]
    clock = F(1)
    for _ in range(steps):
        if clock == 0:
            break
        ins = INSTR[pc]
        if ins[0] == "halt":
            clock = F(0)
        elif ins[0] == "inc":
            c[ins[1]] += 1
            pc = ins[2]
            clock /= 2
        else:
            _, k, z, p = ins
            if c[k] == 0:
                pc = z
            else:
                c[k] -= 1
                pc = p
            clock /= 2
        pts.append((CODE[pc], F(1, 2 ** c[1]), F(1, 2 ** c[2]), clock, F(0)))
    return pts


for name, (n1, n2) in FIX["cases"].items():
    pts = run_machine(n1, n2, 15)
    for x, y in zip(pts, pts[1:]):
        check(successors(x) == {y}, f"unique legal successor ({name})")
        check(h(x, y) == 0, f"h vanishes on the step ({name})")
    if name == "halts":
        check(pts[-1][T] == 0 and len(pts) == 3, "halting case reaches clock 0")
    else:
        check(len(set(pts)) == 16 and pts[-1][T] == F(1, 2 ** 15),
              "continuing case: 16 distinct points, clock 2^-15")

# ---------------------------------------------------------- degree, grid
# Every factor contains (y_i - ...)^2 for each i, so deg_{y_i} h = 2*NF
# exactly; deg in any x-variable is at most 2*NF.  R must be >= 2.
R = max(2, 2 * NF)
S = 1
while S < R:
    S *= 2                                      # 2^J >= R, minimal J
NODES = [[BOX[k] * F(j, S) for j in range(S + 1)] for k in range(5)]
W_PT = F(1, (S + 1) ** 5)


def moment(alpha):
    """Uniform law on D: product of normalised integer power sums."""
    out = F(1)
    for k, a in enumerate(alpha):
        out *= BOX[k] ** a * F(sum(j ** a for j in range(S + 1)), S ** a * (S + 1))
    return out


def inv(M):
    n = len(M)
    a = [list(r) + [F(int(i == j)) for j in range(n)] for i, r in enumerate(M)]
    for c in range(n):
        p = next(r for r in range(c, n) if a[r][c] != 0)
        a[c], a[p] = a[p], a[c]
        pv = a[c][c]
        a[c] = [v / pv for v in a[c]]
        for r in range(n):
            if r != c and a[r][c] != 0:
                f = a[r][c]
                a[r] = [u - f * v for u, v in zip(a[r], a[c])]
    return [r[n:] for r in a]


t = time.time()
VINV = {}
for box in set(BOX):
    zs = [box * F(j, S) for j in range(R + 1)]          # D_*: first R+1 nodes
    V = [[z ** a for z in zs] for a in range(R + 1)]      # V[a][j] = z_j^a
    Vi = inv(V)                                           # Vi[j][a]
    check(all(sum(V[a][j] * Vi[j][b] for j in range(R + 1)) == int(a == b)
              for a in range(R + 1) for b in range(R + 1)), "V V^-1 = I")
    VINV[box] = (zs, Vi)
C = max(F(1), prod(max(sum(abs(v) for v in row) for row in VINV[b][1])
                   for b in BOX))
A0 = min(F(1, 8), W_PT / (16 * C))
RHO = min(W_PT / 8, W_PT / (32 * C))
T_INV = time.time() - t


def delta(idx, pts, ms):
    """Delta_z = -(V^{-1} E)_z, tensor form, z given by 5 indices."""
    tot = F(0)
    for x, m in zip(pts, ms):
        term = m
        for k, j in enumerate(idx):
            row = VINV[BOX[k]][1][j]
            term *= sum(row[a] * x[k] ** a for a in range(R + 1))
        tot += term
    return -tot


x0 = {name: run_machine(*v, 0)[0] for name, v in FIX["cases"].items()}


def target(xa, alpha, beta):
    p = A0 * prod(v ** e for v, e in zip(xa, alpha)) / moment(alpha)
    q = A0 * prod(v ** e for v, e in zip(xa, beta)) / moment(beta)
    return tuple((p if i else 1 - p) * (q if j else 1 - q)
                 for i, j in product((0, 1), repeat=2))


# orbit weights, funding and correction bounds
for name, v in FIX["cases"].items():
    pts = run_machine(*v, 15)
    ms = [A0] + [RHO * F(2) ** (1 - l) for l in range(1, len(pts))]
    check(sum(ms) <= A0 + 2 * RHO and C * sum(ms) <= W_PT / 8,
          "added mass bound, |Delta| <= w/8")
    check(all(ms[l + 1] >= RHO * pts[l][T] for l in range(len(pts) - 1)),
          "successor mass >= rho*t on the orbit")
    # moment repair, per axis: sum_j z_j^a (V^-1 e(x))_j = x^a
    for k in range(5):
        zs, Vi = VINV[BOX[k]]
        for x in pts:
            col = [sum(Vi[j][a] * x[k] ** a for a in range(R + 1)) for j in range(R + 1)]
            check(all(sum(zs[j] ** a * col[j] for j in range(R + 1)) == x[k] ** a
                      for a in range(R + 1)), "per-axis exact moment repair")
check(7 * W_PT / 8 >= RHO, "reserve successor mass 7w/8 >= rho")
# reserve closure on the whole 1-D grids
for k in range(4):
    g = set(NODES[k])
    check(all((2 * z if 2 * z <= BOX[k] else 2 * z - BOX[k]) in g for z in g),
          "reserve grid closed under the doubling branch")
# reserve branches never serve a genuine point (q >= 3/4)
check(all(2 * c - s >= F(5, 4) for c in CODE for s in (0, F(1, 4))),
      "reserve q' >= 5/4 at machine codes")

# targets: pins and range
for name, xa in x0.items():
    tot = sum(target(xa, (0,) * 5, (0,) * 5)[2:])
    check(tot == A0, "marked reference mass A0 at the origin state")
    for k in range(5):
        e = tuple(int(i == k) for i in range(5))
        e2 = tuple(2 * v for v in e)
        m1 = moment(e) * sum(target(xa, e, (0,) * 5)[2:]) / tot
        m2 = moment(e2) * sum(target(xa, e2, (0,) * 5)[2:]) / tot
        check(m1 == xa[k] and m2 == m1 ** 2, "zero conditional variance pin")
    for al in [(R, 0, 0, 0, 0), (R,) * 5, (0, R, R, R, R), (R, 0, 0, R, R)]:
        p = target(xa, al, al)
        check(all(0 <= v <= 1 for v in p) and sum(p) == 1, "target cell in [0,1]")

# ----------------------------------- coefficients of h by interpolation
NODE_INT = list(range(R + 1))


def lagrange_coeff_table():
    """c[p][e] = coefficient of s^e in the Lagrange basis poly at node p."""
    tab = []
    for p in NODE_INT:
        poly = [F(1)]
        for r in NODE_INT:
            if r == p:
                continue
            new = [F(0)] * (len(poly) + 1)
            for i, c in enumerate(poly):
                new[i] += c * F(-r, p - r)
                new[i + 1] += c * F(1, p - r)
            poly = new
        tab.append(poly)
    return tab


LC = lagrange_coeff_table()


def h_coeff(alpha, beta):
    ex = list(alpha) + list(beta)
    var = [i for i, e in enumerate(ex) if e]
    tot = F(0)
    for pt in product(NODE_INT, repeat=len(var)):
        z = [F(0)] * 10
        for i, v in zip(var, pt):
            z[i] = F(v)
        w = prod(LC[v][ex[i]] for i, v in zip(var, pt))
        if w:
            tot += w * h(z[:5], z[5:])
    return tot


def e5(k, n=1):
    return tuple(n * int(i == k) for i in range(5))


Z = (0,) * 5
SAMPLE = [(Z, Z), (e5(T), Z), (e5(Q), e5(Q)), (e5(Q, 2), Z), (e5(A), e5(A)),
          (Z, e5(T, 2)), (e5(T), e5(T)), (e5(Q, R), Z), (Z, e5(Q, R)),
          (Z, e5(A, 3)), (e5(Bc), e5(Bc)), (e5(Q), e5(T))]
t = time.time()
HC = {s: h_coeff(*s) for s in SAMPLE}
T_COEF = time.time() - t
check(HC[(e5(Q, R), Z)] == 4 ** 16, "leading x_q coefficient 4^16")
check(HC[(Z, e5(Q, R))] == 1, "leading y_q coefficient 1")


def test_gains(alpha, beta, b):
    hc = HC[(alpha, beta)]
    w = F(int(alpha == Z and beta == Z)) + max(F(0), -hc)
    mm = moment(alpha) * moment(beta)
    cost = RHO * moment(e5(T)) if (alpha, beta) == (e5(T), Z) else F(0)
    return (mm * w * b - cost, mm * (w + hc) * b - cost)


# ------------------------------------------------------------ game size
IDX = (R + 1) ** 5
STATES = IDX ** 2
TIE_LEVELS = 1 + IDX * (IDX - 1)
CAL_LEVELS = 1 + 3 * R * (R + 1) ** 4
ACTIONS = 3 * TIE_LEVELS * CAL_LEVELS ** 5 * 2 * 2 ** 6
GRID = (S + 1) ** 5

# ------------------------------------------------- six-state illustration
def six_state():
    st = [(0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (2, 0)]
    M = [F(1), F(2, 3), F(4, 7)]
    # moments of the atom law x_l = 2^-l, mass 2^-(l+1): closed form and
    # partial sums with tail bound
    for r in range(3):
        cf = F(1, 2) / (1 - F(1, 2 ** (r + 1)))
        ps = sum(F(1, 2 ** (l + 1)) * F(1, 2 ** (l * r)) for l in range(200))
        check(cf == M[r] and 0 <= M[r] - ps <= F(1, 2 ** 200), "example moments")
    Wc = {(0, 0): F(1), (1, 1): M[1] ** 2}
    Hc = {(0, 2): M[2], (2, 0): M[2] / 4, (1, 1): -M[1] ** 2}
    # scaled polynomials sum_theta coef * x^r y^s/(M_r M_s), as coefficient dicts
    Wp = {k: v / (M[k[0]] * M[k[1]]) for k, v in Wc.items()}
    Hp = {k: v / (M[k[0]] * M[k[1]]) for k, v in Hc.items()}
    check(Wp == {(0, 0): 1, (1, 1): 1}, "example W = 1 + xy")
    check(Hp == {(0, 2): 1, (2, 0): F(1, 4), (1, 1): -1}, "example H = (y-x/2)^2")
    check((M[1] / 8) / M[1] / M[1] * M[1] == F(1, 8), "example cost x/8")
    # sufficiency on the countable law, first 60 atoms
    for l in range(60):
        x = F(1, 2 ** l)
        nxt = F(1, 2 ** (l + 2))
        check(nxt == x / 4, "next atom mass x/4")
        tau = (x / 8) / (nxt * (1 + x * x / 2))
        G1 = (1 + x * (x / 2)) * tau * nxt - x / 8
        G2 = G1 + (x / 2 - x / 2) ** 2 * tau * nxt
        check(0 < tau <= 1 and G1 == 0 and G2 == 0, "example T=1 funded")
        Gb1 = 1 + x * M[1] - x / 8
        Gb2 = Gb1 + (M[2] - x * M[1] + x * x / 4)
        check(Gb2 >= Gb1 > 0, "example T=2 supported by b=1")
        # calibration with constant z forecast x: gains proportional to
        # (x^r/M_r) M_r x - M_{r+1} x^{r+1}/M_{r+1}
        check(all(x ** r * x - x ** (r + 1) == 0 for r in range(2)),
              "example calibration indifferent")
    # hidden bit: explicit joint law
    law = {}
    for (r, s) in st:
        match = (r, s) in ((0, 0), (1, 1))
        for b1 in (0, 1):
            b2 = b1 if match else 1 - b1
            law[((r, s), b1, b2)] = F(1, 12)
    check(sum(law.values()) == 1, "hidden-bit law sums to one")
    for pl in (0, 1):
        for own in (0, 1):
            post = {}
            for (th, b1, b2), p in law.items():
                if (b1, b2)[pl] == own:
                    post[(th, (b1, b2)[1 - pl])] = p
            z = sum(post.values())
            post = {k: v / z for k, v in post.items()}
            pth = {}
            for (th, _), p in post.items():
                pth[th] = pth.get(th, 0) + p
            check(all(v == F(1, 6) for v in pth.values()) and len(pth) == 6,
                  "hidden-bit posterior uniform")

            def own_state(th):           # (own index, rival index)
                return th if pl == 0 else (th[1], th[0])

            # conjecture depends only on the rival's label (its bit),
            # through whether it matches the own bit
            ez = {k: (F(2, 3) if k[1] == own else F(6, 7)) for k in post}
            eb = {k: (F(1, 12) if k[1] == own else F(0)) for k in post}
            # calibration Q gains L_0, L_1 on the own strip (r,0)
            for r in range(2):
                g = sum(p * (M[r] * ez[k] * (own_state(k[0]) == (r, 0))
                             - M[r + 1] * (own_state(k[0]) == (r + 1, 0)))
                        for k, p in post.items())
                check(g == 0, "hidden-bit calibration gain zero")
            Wo = {th: Wc.get(own_state(th), 0) for th in st}
            Ho = {th: Hc.get(own_state(th), 0) for th in st}
            co = {th: (M[1] / 8 if own_state(th) == (1, 1) else 0) for th in st}
            g1 = sum(p * (Wo[k[0]] * eb[k] - co[k[0]]) for k, p in post.items())
            g2 = sum(p * ((Wo[k[0]] + Ho[k[0]]) * eb[k] - co[k[0]])
                     for k, p in post.items())
            check(g1 > 0 and g2 == 0, "hidden-bit test level 1 supported")
            # tie (E) gains: own (0,0) vs (0,1), (0,2), (1,0) vs (1,1)
            for a, b in (((0, 1), (0, 0)), ((0, 2), (0, 0)), ((1, 1), (1, 0))):
                g = sum(p * ((own_state(k[0]) == a) - (own_state(k[0]) == b))
                        for k, p in post.items())
                check(g == 0, "hidden-bit tie gain zero")


t = time.time()
six_state()
T_SIX = time.time() - t

# ----------------------------------------------- comparison with the code
sys.path.insert(0, RUN_DIR)
import construction as cs  # noqa: E402

prog = cs.Program(FIX["instructions"], FIX.get("initial", 0))
game = cs.Game(prog)
check(list(prog.codes) == CODE, "codes agree")
check(game.R == R and game.S == S and game.point_weight == W_PT, "R, S, w agree")
check(game.C == C and game.anchor_mass == A0 and game.rho == RHO,
      "C, A0, rho agree (Gauss-Jordan vs Lagrange)")
for name, v in FIX["cases"].items():
    check(list(prog.orbit_prefix(prog.anchor(*v), 15)) == run_machine(*v, 15),
          "orbit agrees with direct counter run")
for al in [Z, e5(Q), (1, 2, 3, 4, 5), (R,) * 5, (0, R, 0, R, 1)]:
    check(game.moment(al) == moment(al), "moment agrees")
import random  # noqa: E402
rng = random.Random(20261212)
for _ in range(40):
    x = tuple(F(rng.randint(0, 64), 64) for _ in range(5))
    y = tuple(F(rng.randint(0, 64), 64) for _ in range(5))
    check(prog.square_product(x, y) == h(x, y), "h agrees at random points")
for name, xa in x0.items():
    for al, be in [(Z, Z), (e5(T), Z), ((1, 2, 3, 4, 5), (5, 4, 3, 2, 1)),
                   ((R,) * 5, Z), ((0, R, R, R, R), (R, 0, 0, 0, 0))]:
        check(game.target(xa, al, be) == target(xa, al, be), "target cell agrees")
    pts = run_machine(*FIX["cases"][name], 15)
    ms = [A0] + [RHO * F(2) ** (1 - l) for l in range(1, len(pts))]
    check(list(game.orbit_weights(tuple(pts))) == ms, "orbit weights agree")
    for idx in [(0,) * 5, (R,) * 5, (1, 2, 3, 4, 5), (7, 0, 40, 13, 2)]:
        check(game.correction(idx, tuple(pts), tuple(ms)) == delta(idx, pts, ms),
              "correction cell agrees")
t = time.time()
for (al, be) in SAMPLE:
    for b in (0, 1):
        check(game.test_payoffs(al, be, b) == test_gains(al, be, b),
              "test payoff cell agrees")
T_CODE_COEF = time.time() - t
for al, be in [(Z, e5(A)), (e5(Q), e5(T)), (e5(Q), Z)]:
    for sa, sb in [(al, be), (Z, be), (al, Z)]:
        mine = int((al, be) == (sa, sb)) - int((al, be) == (sa, Z))
        check(cs.Game.tie_payoff(al, be, sa, sb) == mine, "tie cell agrees")
for al, be in [(Z, Z), (e5(Q), Z), (e5(U), Z), (e5(Q), e5(Q))]:
    for ex in [Z, e5(Q), (1, 1, 1, 1, 1)]:
        for k in range(5):
            for rb in (0, 1):
                suc = tuple(a + int(i == k) for i, a in enumerate(ex))
                mine = (moment(ex) * rb * int((al, be) == (ex, Z))
                        - moment(suc) * int((al, be) == (suc, Z)))
                check(game.calibration_payoff(al, be, ex, k, rb) == mine,
                      "calibration cell agrees")
    mine = moment(e5(U)) * int((al, be) == (e5(U), Z)) - F(1, 2) * int((al, be) == (Z, Z))
    check(game.marker_payoff(al, be) == mine, "marker cell agrees")

# ------------------------------------------------------------------ output
print(f"factors (machine + 16 reserve): {NF}; R = {R}; S = 2^J = {S}")
print(f"physical states (R+1)^10 = {STATES}")
print(f"reserve grid |D| = (S+1)^5 = {GRID}; D_* = (R+1)^5 = {IDX}")
print(f"tie-chain levels = {TIE_LEVELS}")
print(f"calibration-chain levels (each of 5) = {CAL_LEVELS}")
print(f"actions per player = {ACTIONS} (about 10^{len(str(ACTIONS)) - 1})")
print(f"C = ||V^-1||_inf has {len(str(C.numerator))} digits; "
      f"A0 = w/(16C) denominator has {len(str(A0.denominator))} digits")
print("sample h coefficients:")
for s in SAMPLE:
    v = HC[s]
    txt = str(v) if len(str(v)) < 60 else f"<{len(str(v))} chars>"
    print(f"  x^{s[0]} y^{s[1]}: {txt}")
print(f"checks passed: {len(OK)} ({len(set(OK))} kinds)")
print(f"time: inverse {T_INV:.1f}s, coefficients {T_COEF:.1f}s, "
      f"six-state {T_SIX:.1f}s, code coefficients {T_CODE_COEF:.1f}s, "
      f"total {time.time() - T0:.1f}s")
print("ALL INDEPENDENT CHECKS PASSED")
