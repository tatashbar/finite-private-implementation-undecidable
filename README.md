# Finite Private Implementation Is Undecidable: A Fixed-Game Result for Partially Correlated Rationalizability

Tohid Atashbar. Version v1.0, 12 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25110340 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25110341 .

## What this is

A paper (`paper/finite_private_implementation_undecidable.pdf`, with its LaTeX source
`paper/finite_private_implementation_undecidable.tex`) and the programs that check its construction on a small
instance, with their saved outputs.

- `paper/`: the paper and its source.
- `code/`: the module `construction.py`, three Python programs, the program table they use, and `README.md`,
  which describes every program.
- `code/outputs/`: the saved output of each program.

## The question

Two players play a fixed finite game. A designer who sees the payoff state sends each player a private signal,
independent of the other player's signal given the state. The outcome is the joint law of the state and the two
sets of actions that survive interim partially correlated rationalizability (IPCR): a type's conjecture may depend
on the rival's signal but not, beyond that, on the state. The question is whether a prescribed outcome can be
implemented exactly with finitely many signal values, and whether this can be decided.

## What is in the paper

1. Theorem 1. One fixed rational two-player supermodular game with a uniform prior and a computable, decidable
   family of rational targets (only the target varies) such that: every target has an exact countable
   conditionally independent implementation with computable probabilities; a target has a finite one exactly when
   a fixed universal two-counter program halts on the input encoded in the target, so the set of targets with a
   finite implementation is complete for the recursively enumerable sets under many-one reductions, and
   undecidable; free public disclosure does not change the answer; and every target has effectively computable
   finite approximations with |D| + O(log(1/eps)) labels per player at total variation eps, where |D| is a
   constant of the game. No total computable function of the target bounds the alphabets of finite
   implementations.
2. The mechanism (Lemmas 2 and 3). Elimination ends after one stage. Payoff-independent comparisons force each
   signal's posterior to be a monomial tilt of a reference law with fixed moments, and an interior test action
   survives only if the rival's law puts mass on the zero set of a polynomial at the own posterior vector. The
   polynomial encodes the successor relation of the counter program, with a halving clock that excludes cycles.
3. The target pins an atom at the initial point; a grid of reserve types absorbs moment corrections, so the game
   and prior do not depend on the input (Section 4).
4. Public disclosure, a decision procedure for each bound on the alphabets, and the approximation (Section 5).
5. A six-state example in which independent exact implementation needs infinitely many signal values, while one
   hidden common bit gives two (Section 6).

## What is known and is used as such

The one external fact used is the existence of a fixed universal two-counter program whose set of halting inputs
(n,0) is complete for the recursively enumerable sets under many-one reductions. It is quoted, not proved: it goes
back to Minsky (1961, 1967); an explicit program is in the PhD thesis of S. Ivanov (Universite Paris-Est, 2014,
Section 5.2), built from a weakly universal register machine of Korec (1996); Daviaud, Guillon and Merlet (MFCS
2017, extended version arXiv:1612.02647, Section 5) state the property for inputs (n,0). The paper also quotes the
decidability of the first-order theory of the real field (Renegar 1992) and proper separation of convex sets
(Rockafellar 1970). IPCR is due to Ely and Peski (2006) and Tang (2015). The companion text Finite Recoding of
Private Signals (Atashbar, 2026, Zenodo) shows that terminal interim correlated rationalizable sets survive finite
recoding and gives an experiment that cannot be recoded finitely under IPCR; this paper shows that under IPCR even
a redesign of the whole experiment cannot always be finite, which answers its open question for conditionally
independent signals. Undecidable finite-versus-limit questions are known for quantum correlations (Slofstra 2019;
Fu, Miller and Slofstra 2025) and probabilistic automata (Rote 2024); simulations of machines by piecewise affine maps
go back to Koiran, Cosnard and Garzon (1994).

## Limits

- Exact implementation under IPCR with two players and conditionally independent signals only. Nothing is shown
  for Nash equilibrium, for ordinary interim correlated rationalizability (where finite and countable designs
  implement the same targets, by the companion's recoding theorem) or for unrestricted correlated signals, where
  one hidden bit can replace an infinite alphabet in the paper's small example.
- The completeness and undecidability statements rest on the quoted universality fact.
- The fixed game is very large and specified by rules, not by a printed table: for the universal program of
  Ivanov's thesis about 1.3 x 10^29 payoff states and about 10^107 actions per player. The reduction is effective,
  not polynomial, and the approximation constants are enormous.
- No program can test the theorem. The programs compute the parameters of the reduction for any program table and
  check them on a three-instruction program that is not universal; they do not build the game and do not compute
  rationalizable sets.
- The checks share the limits of AI-assisted checking. The results have not yet been peer reviewed.

## How to check

The programs need Python 3 and use only the standard library and exact rational arithmetic. Run every command
from the folder `code/`:

- `python3 -I -B check_construction.py` (about 20 seconds): successor relation, reserve successors, weight and
  correction bounds, moments of the corrected reference law, target pins, three payoff cells and the six-state
  example, on the program in `program_fixture.json`.
- `python3 -I -B check_query.py program_fixture.json 0 0 --steps 4` and the same with `1 0` (about 5 seconds
  each): sizes of the game, one target cell and a bounded orbit prefix; a bounded run is not a halting decision.
- `python3 -I -B check_independent.py` (about 40 seconds): a separately written recomputation of the constants,
  orbits, target and correction cells, coefficients of h and payoff cells, compared with `construction.py`.

`code/README.md` says what each program checks and what it does not check. The saved outputs are in
`code/outputs/`.

To build the paper, run `pdflatex finite_private_implementation_undecidable.tex` three times in `paper/`. The
reference list is written out in the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.2 (OpenAI)
and Claude Fable 5.2 (Anthropic), inside his own AI modeling tool, Economic Modeling Studio ("The Studio"),
https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance;
the results, their proofs and the first version of the text were obtained mainly with Astra 6.2; Claude Fable 5.2
was used for checks, for the corrections that came out of them and, under the same direction, to work
out in full the arguments that the first version only outlined, including two lemmas added at that stage. See the section of that name in the paper. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments separately and corrected them where needed. The author is responsible for the content and for any
errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Finite Private Implementation Is Undecidable: A Fixed-Game Result for Partially Correlated Rationalizability.* Version 1.0, 12 December 2026. https://doi.org/10.5281/zenodo.25110340 (all versions); https://github.com/tatashbar/finite-private-implementation-undecidable.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
