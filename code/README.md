# Code

One module and three self-contained Python 3 programs, with the program table they use. They use only the standard library and exact rational arithmetic (`fractions.Fraction` and Python integers; no floating point in any checked quantity). No program uses the network or writes a file; each only prints. The saved output of each program is in `outputs/`, under the name of the program.

The statements of the paper are established by its proofs; no program can test the theorem. The programs check finite instances of the construction on one small program table, `program_fixture.json`: test counter 1, go to the halt if it is zero, otherwise decrement it and go to an increment of counter 1 that loops on itself. Input `(0,0)` halts; input `(1,0)` continues forever (an increment loop with an unbounded counter, not a periodic cycle). This program is not universal. No program builds the game: none enumerates actions or chain orders, evaluates the payoff of an action profile, or computes rationalizable sets. No program tests undecidability, completeness, the universality fact, the necessity half of Lemma 3 for arbitrary experiments, the public-disclosure result, the finite search, the approximation rate or the final statement of Theorem 1.

Run every command from this folder. Each program adds its own folder to the module path, so `python3 -I -B` works. Run times were measured with Python 3.11 on a Windows 11 machine. On Windows the printed lines end with CRLF; compare with `diff --strip-trailing-cr`.

## construction.py

A module, not a program. For any program table of the stated form (rows `["inc", k, next]`, `["dec", k, zero, nonzero]`, `["halt"]`, exactly one halt) it computes the parameters of the reduction: codes, guards and branch maps, the 16 reserve branches, the coefficients of h, R = 2 x (number of factors), the grid D, the moments M_alpha, the constants C, A_0 and rho, target cells, orbit prefixes and weights, single correction cells and single adjacent-gain cells (tie, calibration, test, marker). Coefficient queries (`Game.test_payoffs`) are practical only for low exponents: for the fixture a cell with exponent 1 in nine coordinates takes a fraction of a second, while exponent 2 in nine coordinates did not finish within 300 seconds in a test run. It is the module of the source with an added docstring; its code is unchanged.

## check_construction.py

Command: `python3 -I -B check_construction.py` (about 20 seconds).

What it checks, on the fixture: the successor relation and its uniqueness along the halting orbit (3 points, zero clock after 2 steps) and the continuing orbit (16 distinct points, clock 2^-15 after 15 steps), with h vanishing on each step and positive at one altered point; reserve successors on the grid at five grid points; the weight bounds sum <= A_0 + 2 rho and C x sum <= w/8, the funding inequality (mass >= rho t) and |correction| <= w/8 at three correction cells; the per-axis interpolation identity behind the tensor correction, and, through it, that the corrected reference law has the moments M_alpha at four exponents (the moment of the correction measure is computed through the interpolation basis and compared with the moment of the orbit masses); the first and second moment pins of the target; that the two test gains do not decrease when the rival bit rises, at three cells, and three fixed payoff values; and the identities of the six-state example (closed-form moments, W = 1 + xy and h = (y - x/2)^2 at sample points, successor funding, the calibration forecasts 2/3 and 6/7, and the two test gains of the hidden-bit design from unnormalized sums).

What it does not check: the moments of the countable law of the six-state example (only their closed form); payoff coefficients against an independent computation (see `check_independent.py`); positivity of corrected weights beyond the bound at sampled cells; rationalizable sets.

Relation to the source: this is the source's check program, renamed, with the printed lines reworded to say what is checked, and with one assertion that held by construction (it added and subtracted the same sum) replaced by the comparison of the correction moment, computed through the interpolation basis, with the moment of the orbit masses. Its first four lines therefore differ in wording from the source's recorded output; the checks that remain are the same and all pass.

Last line of output: `All checks passed. These are finite checks of the construction; they do not compute rationalizable sets and do not test the theorem.`

## check_query.py

Commands:
- `python3 -I -B check_query.py program_fixture.json 0 0 --steps 4` (about 5 seconds)
- `python3 -I -B check_query.py program_fixture.json 1 0 --steps 4` (about 5 seconds)

Options `--alpha` and `--beta` take five exponents each (at most R) and select the state cell.

What it prints: the number of factors (20), R = 40, the number of payoff states 41^10 = 13,422,659,310,152,401, the number of actions per player (about 2.3 x 10^61), the size of the reserve grid 65^5 = 1,160,290,625, the four marker probabilities of the target in the selected state, and a bounded orbit prefix. For input (0,0) the prefix is (3/4,1,1,1,1), (7/8,1,1,1/2,0), (7/8,1,1,0,0) and a zero clock is observed; for input (1,0) it has 5 points with clocks 1, 1/2, ..., 1/16 and is inconclusive, as the program says.

What it does not do: it does not decide halting; a bounded run without a zero clock is inconclusive.

Relation to the source: this is the source's query program, renamed, with two added output keys (`factor_count`, `actions_per_player`); every other line of its output is identical to the output of the source program on the same inputs.

## check_independent.py

Command: `python3 -I -B check_independent.py` (about 40 seconds). Optional arguments: the folder holding `construction.py` and the fixture file; both default to this folder.

What it checks: it is written from the formulas of the paper, by a different code path, and imports `construction.py` only for a final comparison. It rebuilds the branches and evaluates h as a product of sums of squares; extracts coefficients of h by evaluation on an integer grid and tensor Lagrange interpolation; inverts the Vandermonde matrix by Gauss-Jordan elimination and checks V V^-1 = I; runs the counter machine on integers; and computes M_alpha from integer power sums. It then compares with the module: R, S, w, C, A_0, rho, the codes and both orbits, target cells at five states for both inputs (all in [0,1], summing to 1, including the extreme exponents), correction cells at four indices, h at 40 random rational points, 12 coefficients of h, 24 test-payoff cells, 9 tie cells, 120 calibration cells and 4 marker cells. It also checks uniqueness of the successor on both orbits, reserve closure on the whole one-dimensional grids, q' >= 5/4 for reserve branches at machine codes, the funding inequality, the per-axis moment repair at every orbit coordinate and exponent, the zero-variance pin, and the six-state example with the hidden-bit law built explicitly (6 states x 2 bits). It prints the sizes of the game, sample coefficients, and the number of checks (668 of 45 kinds).

What it does not check: rationalizable sets; anything about a universal program; the theorem.

Its output equals the recorded output of the same check made before publication, except for the line of timings.

Last line of output: `ALL INDEPENDENT CHECKS PASSED`.
