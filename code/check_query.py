#!/usr/bin/env python3
"""Inspect one state cell of a target and a bounded orbit prefix, in exact fractions.

Run from this folder, for example:
    python3 -I -B check_query.py program_fixture.json 0 0 --steps 4
The program table is read from the file named on the command line; construction.py is
taken from the folder of this file. --alpha and --beta take five nonnegative exponents
each (at most R). A bounded run is not a halting decision: if no zero clock is observed,
the run is inconclusive.
"""
import json
import sys
from argparse import ArgumentParser
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from construction import Game, Program  # noqa: E402


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("program")
    p.add_argument("counter1", type=int)
    p.add_argument("counter2", type=int)
    p.add_argument("--alpha", type=int, nargs=5, default=(0, 0, 0, 0, 0))
    p.add_argument("--beta", type=int, nargs=5, default=(0, 0, 0, 0, 0))
    p.add_argument("--steps", type=int, default=5)
    a = p.parse_args()
    with open(a.program, encoding="utf-8") as f:
        data = json.load(f)
    m = Program(data["instructions"], data.get("initial", 0))
    g = Game(m)
    x = m.anchor(a.counter1, a.counter2)
    alpha, beta = tuple(a.alpha), tuple(a.beta)
    prefix = m.orbit_prefix(x, a.steps)
    R = g.R
    actions = 3 * (1 + (R + 1) ** 5 * ((R + 1) ** 5 - 1)) * (1 + 3 * R * (R + 1) ** 4) ** 5 * 2 * 2 ** 6
    o = {
        "factor_count": len(g.factors),
        "per_coordinate_exponent_bound": R,
        "physical_state_count": (R + 1) ** 10,
        "physical_state_probability": f"1/{(R + 1) ** 10}",
        "actions_per_player": actions,
        "reserve_grid_count": (g.S + 1) ** 5,
        "selected_state": {"alpha": alpha, "beta": beta},
        "target_marker_probabilities_00_01_10_11": [str(z) for z in g.target(x, alpha, beta)],
        "bounded_orbit_prefix": [[str(z) for z in y] for y in prefix],
        "zero_clock_observed": prefix[-1][3] == 0,
        "not_a_halting_decision": "If no zero clock was observed, the bounded run is inconclusive.",
    }
    print(json.dumps(o, indent=2))


if __name__ == "__main__":
    main()
