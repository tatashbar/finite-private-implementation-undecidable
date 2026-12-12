#!/usr/bin/env python3
"""Exact checks of the construction on one small program, and of the six-state example.

Run from this folder:  python3 -I -B check_construction.py
The program reads program_fixture.json from its own folder and uses construction.py
from the same folder. All arithmetic is exact (fractions and integers). An assertion
failure ends the program with a nonzero exit status.

What is checked: for one small program with a halting and a continuing input, the
successor relation and its uniqueness along both orbits; reserve successors at five grid
points; the weight and correction bounds; the per-axis interpolation identity behind the
tensor correction and the resulting moments of the corrected reference law at four
exponents; the first and second moment pins of the target; monotonicity in the rival bit
at three test-coordinate cells; and the identities of the six-state example.
What is not checked: payoff coefficients against an independent computation (see
check_independent.py), and rationalizable sets, which no program here computes. These are
finite checks of the construction; they do not test the theorem.
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from construction import B, DIM, F, Game, POLY0, Program, exp_unit, monomial, poly_value  # noqa: E402


def six_state():
    M = (F(1), F(2, 3), F(4, 7))
    assert M == tuple(F(1, 2) / (1 - F(1, 2) ** (r + 1)) for r in range(3))
    state = ((0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (2, 0))
    c, w, h = {}, {}, {}
    for alpha in state:
        c[alpha] = F(1, 12) * (alpha == (1, 1))
        w[alpha] = F(alpha == (0, 0)) + M[1] ** 2 * (alpha == (1, 1))
        h[alpha] = M[2] * (alpha == (0, 2)) + M[2] / 4 * (alpha == (2, 0)) - M[1] ** 2 * (alpha == (1, 1))
        assert w[alpha] >= 0 and w[alpha] + h[alpha] >= 0
    for n in (0, 1, 5, 24, 80):
        x = F(1, 2 ** n)
        for y in (x, x / 2, F(1), F(0)):
            terms = {a: x ** a[0] * y ** a[1] / (M[a[0]] * M[a[1]]) for a in state}
            assert sum(w[a] * z for a, z in terms.items()) == 1 + x * y
            assert sum(h[a] * z for a, z in terms.items()) == (y - x / 2) ** 2
        next_mass = x / 4
        tau = (x / 8) / (next_mass * (1 + x * x / 2))
        assert 0 < tau <= 1 and (1 + x * x / 2) * tau * next_mass == x / 8
    z_match, z_other = F(2, 3), F(6, 7)
    assert z_match == M[1] and M[1] * z_other == M[2]
    b = {a: F(1, 12) * (a in ((0, 0), (1, 1))) for a in state}
    assert sum((w[a] + h[a]) * b[a] - c[a] for a in state) == 0
    assert sum(w[a] * b[a] - c[a] for a in state) > 0
    print("PASS six-state example: closed-form moments, the identities W = 1 + xy and "
          "h = (y - x/2)^2, successor funding, and the two test gains of the two-label hidden-bit design")


def main():
    # One program and prior, two different rational targets.
    # Test counter 1: zero halts, positive decrements and enters an increment loop.
    fixture = json.loads((HERE / "program_fixture.json").read_text(encoding="utf-8"))
    program = Program(fixture["instructions"], fixture["initial"])
    game = Game(program)
    A = program.anchor(*fixture["cases"]["halts"])
    B0 = program.anchor(*fixture["cases"]["continues"])
    yes = program.orbit_prefix(A, 15)
    no = program.orbit_prefix(B0, 15)
    assert len(yes) == 3 and yes[-1][3] == 0
    assert len(no) == 16 and no[-1][3] == F(1, 2 ** 15) and len(set(no)) == len(no)
    assert all(x[0] >= F(3, 4) for x in yes + no)
    for seq in (yes, no):
        for x, z in zip(seq, seq[1:]):
            assert program.successors(x) == (z,)
            assert program.square_product(x, z) == 0
            bad = (F(0),) + z[1:]
            assert program.square_product(x, bad) > 0
    print("PASS successor relation on one small program: unique encoded successor along a halting orbit "
          "(zero clock after 2 steps) and a continuing orbit (16 distinct points); h vanishes on each step")

    for ind in ((0,) * DIM, (game.S,) * DIM, (1, 2, 3, 4, 5),
                (game.S // 2,) * DIM, (game.S, 0, game.S, 0, game.S)):
        x = tuple(ns[i] for ns, i in zip(game.nodes, ind))
        z = game.reserve_successor(x)
        assert all(v in ns for v, ns in zip(z, game.nodes))
        assert program.square_product(x, z) == 0
        assert all(F(0) <= z[k] <= B[k] for k in range(DIM))
    for prefix in (yes, no):
        w = game.orbit_weights(prefix)
        assert sum(w) <= game.anchor_mass + 2 * game.rho
        assert game.C * sum(w) <= game.point_weight / 8
        assert all(q >= game.rho * x[3] for q, x in zip(w[1:], prefix))
        assert game.rho <= game.point_weight / 8
        for ind in ((0,) * DIM, (game.R,) * DIM, (1, 2, 3, 4, 5)):
            shift = game.correction(ind, prefix, w)
            assert abs(shift) <= game.point_weight / 8
        for alpha in (POLY0, exp_unit(0), (2, 3, 4, 5, 1), (game.R,) * DIM):
            # Moment of the correction measure on D_*, by separable contraction of the
            # (R+1)^5 tensor of correction cells (no dense expansion):
            # sum_z Delta_z z^alpha = -sum_l m_l prod_k sum_j node_{k,j}^{alpha_k} L_{k,j}(x_{l,k}).
            correction_moment = F(0)
            for x, mass in zip(prefix, w):
                factor = F(1)
                for k, a in enumerate(alpha):
                    ns = game.nodes[k][:game.R + 1]
                    val = sum(z ** a * poly_value(poly, x[k]) for z, poly in zip(ns, game.basis[k]))
                    assert val == x[k] ** a
                    factor *= val
                correction_moment -= mass * factor
            added_moment = sum(m * monomial(x, alpha) for x, m in zip(prefix, w))
            # Corrected reference law = uniform law on D + correction on D_* + added orbit masses.
            assert game.moment(alpha) + correction_moment + added_moment == game.moment(alpha)
        anchor = prefix[0]
        p00 = game.target(anchor, POLY0, POLY0)
        total = p00[2] + p00[3]
        assert total == game.anchor_mass
        for k in range(DIM):
            e = exp_unit(k)
            e2 = tuple(2 * a for a in e)

            def raw(alpha):
                p = game.target(anchor, alpha, POLY0)
                assert all(0 <= v <= 1 for v in p) and sum(p) == 1
                return game.moment(alpha) * (p[2] + p[3])
            first, second = raw(e), raw(e2)
            assert first / total == anchor[k] and second / total == (first / total) ** 2
    print("PASS reserve successors at five grid points, weight and correction bounds, per-axis interpolation "
          "identity, moments of the corrected reference law at four exponents, and the target moment pins")

    # Three test-coordinate cells: the adjacent gains do not decrease when the rival bit rises.
    for alpha, beta in ((POLY0, POLY0), (exp_unit(3), POLY0), (exp_unit(0), exp_unit(0))):
        d = game.test_payoffs(alpha, beta, 1)
        off = game.test_payoffs(alpha, beta, 0)
        assert d[0] >= off[0] and d[1] >= off[1]
    assert game.tie_payoff(POLY0, exp_unit(0), POLY0, exp_unit(0)) == 1
    assert game.calibration_payoff(POLY0, POLY0, POLY0, 0, 1) == 1
    assert game.marker_payoff(POLY0, POLY0) == -F(1, 2)
    print("PASS monotonicity in the rival bit at three test-coordinate cells and three fixed payoff values")
    six_state()
    print("All checks passed. These are finite checks of the construction; "
          "they do not compute rationalizable sets and do not test the theorem.")


if __name__ == "__main__":
    main()
