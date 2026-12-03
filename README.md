# ggg-extremal-prices

A parity game solver for [Game Graph Gym (ggg)][GGG]: N. Fijalkow's polynomial-time
construction ([ParityGamesInPtime][Fijalkow]) on top of the extremal price search,
Theorem 2 of OpenAI's [*Strongly polynomial linear programming*][OAI-LP] (Nov 24, 2026, Sec. 6),
in exact arithmetic. Its purpose is empirical evidence of the algorithm's efficiency in practice, not a competitive
solver: the [benchmark](#benchmark) shows that the approach is not competitive with a classical algorithm. The
approach has no official name; this one is that of the paper's Theorem 2, *Extremal prices*, which [Oink][Oink]'s EP
solvers also use.

| Tool | Variant |
|---|---|
| `ggg_parity_solver_extremal_prices` | **original**: the construction and the search as written, every search to the end |
| `ggg_parity_solver_extremal_prices_paper_opt` | **paper refinements**, implied by the two works: certificates that decide regions with strategies, early leaves, the first descent at 0, the root's majority stop, experts on one sign |
| `ggg_parity_solver_extremal_prices_extended` | **extended**: paper_opt with refinements from other work that keep the approach: searches on the undecided subgame's bottom components, certificates on traps, known moves before bisection; and in each search exact speed-ups (same queries): merged repeated slots and pivots (after Oink), `--threads` |

**No hybrids.** In every variant, each vertex is decided by a price search: by the sign of its price, by a certificate
met at one of its queries, or by the attractor of regions decided so (an attractor only spreads a decision already
made). No variant runs another parity game algorithm before, during or instead of the searches, and none falls back on
one when a search fails: an answer that fails the check, or a search that ends at price 0, stops the solver with an
error. The times therefore measure the price search itself.

[docs/variants.md](docs/variants.md) states every component with its source and justification, and the
mismatches between the two works (Fijalkow's Lean proof relies on an earlier OpenAI algorithm with 2^600 + 1 probes
per node; here the November 24 edition's Theorem 2 is used, and why that is sound).

- **Construction.** For a start vertex a, the game is read in min-parity and becomes a stopping game: stop
  probability t^(q+1) with t = 1/(8n), reward 1 on even priorities q. Its value is at least 3/4 where player 0 wins
  and at most 1/4 where player 1 wins. One price search with N = n and R = 4 (8n)^d + 1, labelled by the Bellman
  update at x_j = 1/2 + (p_j - p_a)/R, decides a by the sign of its price.
- **Regions and strategies.** Vertices in the attractor of a decided region are not searched. Strategies come from
  bisection of each winner-owned vertex's moves (one search per halving).
- **Checked answers.** Before output, the solver checks that both strategies win their regions. An answer that
  fails the check is an error (exit code 1), never printed.

## Limits

The paper's schedule (the defaults) guarantees the answer but needs about 10^29 probes for a single vertex (the
paper: O(N^60 log(NR + 1)) probes). Smaller schedules (`--depth`, `--probes`, `--root-factor`) give no guarantee.
On the test games in `tests/games/`, with `--depth 1 --probes 3 --root-factor 0` (Release build):

| Games | original | paper_opt | extended |
|---|---|---|---|
| `tiny/one_even.dot`, `tiny/one_odd.dot` (1 vertex) | right, < 1 s (3 probes) | right, < 1 s (a certificate at the first query) | right, < 1 s |
| `tiny/two_even.dot` (2 vertices) | right, 12 s (LP 0.2 s) | right, < 1 s (one certificate decides both vertices) | right, < 1 s |
| `tiny_paper_opt/two_mixed.dot` (2 vertices) | rejected by the check (52 s); with `--probes 5` a search ends at price 0 (208 s); right with `--probes 7` (469 s, LP 3.8 s) | right, 4.7 s (LP 1.2 s) | right, < 1 s (two 1-vertex components) |
| `tiny_paper_opt/two_cycle.dot` (2 vertices) | rejected by the check (41 s) | right, 5.4 s (LP 0.8 s) | right, 1.0 s (LP 0.8 s) |
| `rejected/three_odd.dot` (3 vertices) | not measured | rejected by the check (28 s) | rejected by the check (6 s) |

Times are approximate (a machine in other use), with the LP backend's time (`time_lp`) where it matters. The
backend's share is small in the original variant, where the full pool makes the market's objective dominate, and
grows as the refinements make that objective cheaper. For random games, see the [benchmark](#benchmark).

Each probe solves one market over the expert pool, whose size grows as R^4 and R = 4 (8n)^d is exponential in d.
In the original variant nearly all of a market's time (98% at n = 2) is spent evaluating its objective at the
cutting-plane iterates, part of `time_algorithm`.

## Benchmark

[benchmark/](benchmark) runs the three variants (original, paper_opt and extended, from the table at the top)
and ggg's recursive solver (Zielonka's algorithm, the classical baseline) on 120 random parity games, in 12 groups
of 10, one for each vertex count 2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 24 and 32, with the schedule above and 300 s per
game:

![Games solved within a time limit](benchmark/plots/solved_within_time.png)

![Time per game by vertex count](benchmark/plots/time_by_vertex_count.png)

The mean time by vertex count, over the solved games only (top; optimistic, as it ignores the games not solved) and
over all games with the unsolved ones counted at the time limit (bottom; a lower bound):

![Mean time by vertex count](benchmark/plots/mean_time_by_vertex_count.png)

**Summary: the approach is not competitive.** Zielonka's algorithm solves every game within 1.1 ms. Within 300 s per
game, the variants solve 7 (original), 23 (paper_opt) and 70 (extended) of the 120 games, the first two none with
more than 3 and 5 vertices. On the solved games that need linear programs, the median time is 7.5 s (extended), 12 s
(paper_opt) and 78 s (original), and still 3.3 s, 9.9 s and 77 s without the linear programs' time; extended's
solved games are those whose searches stay on components of a few vertices. The schedule that guarantees the answers
needs about 10^29 probes for a single vertex, and with the short schedule used here 18 answers fail the check and 4
searches decide nothing. The polynomial bound does not translate into practical performance.
[benchmark/README.md](benchmark/README.md) has the tables, one more plot and how to reproduce them.

## Build

Dependencies: CMake (>= 3.16), Boost (Graph, ProgramOptions, Multiprecision), Python 3 for the tests, and ggg
installed from commit `f45ccf3` (later versions may work):

```bash
git clone https://github.com/gamegraphgym/ggg && cd ggg && git checkout f45ccf3
cmake -S . -B build -DCMAKE_INSTALL_PREFIX=$HOME/ggg-install
cmake --build build -j$(nproc) && cmake --install build
```

Then, in this repository:

```bash
cmake -S . -B build -DCMAKE_PREFIX_PATH=$HOME/ggg-install -DBUILD_TESTING=ON
cmake --build build -j$(nproc)
(cd build && ctest --output-on-failure)
```

## Run

The tools have the interface of ggg's solvers (DOT or PGSolver input, max-parity, `-f json`, `--statistics-only`,
exit codes 2 for command-line and parse errors, 3 for invalid games, 1 otherwise):

```bash
build/bin/ggg_parity_solver_extremal_prices_paper_opt --depth 1 --probes 3 --root-factor 0 -f json tests/games/tiny/two_mixed.dot
```

| Option | Default (the paper's) | Meaning |
|---|---|---|
| `--depth` | 0 | leaf level D, odd, at most 255; 0 for the least odd D with (5/4)^D > 2n |
| `--probes` | 2^19 + 1 | probes at each internal node below the root, odd |
| `--root-factor` | 3072 | the root makes probes + root-factor ceil(log2(\|E\| + 1)) probes, even |
| `--threads` (extended only) | 1 | threads that evaluate the market's objective; same results |

Statistics of every variant: `searches` (price searches deciding a vertex), `attracted` (vertices decided by an
attractor instead), `strategy_searches` (price searches of the bisection), `probes` and `queries` (market proposals
and label vectors, over all searches). The paper_opt variant adds `certified` (searches ended by a certificate),
`certified_vertices` (vertices decided by certificates), `early_leaves` (search nodes returned early) and
`majority_stops` (searches whose root stopped at a majority before its last probe). The extended variant adds
`searched_vertices` (the sum of the searched games' sizes, over all searches).

**Time split.** The paper computes each market by the ellipsoid method, much slower in practice than the simplex
method; all variants use one backend instead, the simplex method on the duals of the markets' linear programs
([docs/variants.md](docs/variants.md)). Every variant reports `lp_solves` (the markets' linear programs),
`time_lp` (milliseconds in that backend) and `time_algorithm` (milliseconds in the rest of the solve), so that the
algorithm's own time is measured apart from the backend's; their sum is ggg's `time_solve` up to the wrapper.

**Half-integral prices** ([OAI] Sec. 6.6) are not exploited: most of the time goes to evaluating the market's
objective at the cutting-plane iterates and to the linear programs over the cuts, at arbitrary rational points; only
the final proposals are half-integral.

## Layout

- `include/ggg_extremal_prices/price_search.hpp`: the price search (namespace
  `ggg::extremal_prices::price_search`): expert pool in cells (difference-bound matrices) with exact lattice sums,
  the market by cutting planes over an exact simplex (lexicographically first optimum), the probe tree, and the
  optional refinements (`Refinements`).
- `include/ggg_extremal_prices/solver.hpp`, `src/solver.cpp`: the solvers (`ExtremalPricesSolver`,
  `ExtremalPricesPaperOptSolver`, `ExtremalPricesExtendedSolver`).
- `tools/`: the command-line tools, one per variant.
- `tests/`: for every variant, with `--depth 1 --probes 3 --root-factor 0`: regions against Zielonka's algorithm and
  winning strategies (`check_solvers.py`, `check_common.py`, `check_statistics.py`, copied from ggg's
  `tests/solver_checks` at `f45ccf3`, with `--solver-args`) on `games/tiny` (all variants solve these) and
  `games/tiny_paper_opt` (paper_opt and extended do), the statistics, wrong answers that the check must reject
  (`games/tiny_paper_opt` for the original variant, `games/rejected` for the others), and option errors.
- `docs/variants.md`: sources, mismatches and justifications; `docs/references.bib`: the `@cite` keys.
- `benchmark/`: the benchmark against Zielonka's algorithm (games, scripts, results, plots).

## Credits

The construction is N. Fijalkow's, the price search OpenAI's. Two of the paper refinements (early leaves and the
first descent at 0) also appear in [Oink][Oink]'s EP solvers (T. van Dijk); here they are derived from the paper,
without Oink's code. The extended variant adapts two of Oink's exact speed-ups (merged repeated slots and merged
equivalent pivots, Apache-2.0) to this engine, without its code; [docs/variants.md](docs/variants.md) credits each.

## Licence

Apache License 2.0 ([LICENSE](LICENSE)).

[GGG]: https://github.com/gamegraphgym/ggg
[Fijalkow]: https://github.com/nathanael-fijalkow/ParityGamesInPtime
[OAI-LP]: https://github.com/openai/math/tree/main/preprints/Strongly-polynomial-linear-programming-November-24-2026
[Oink]: https://github.com/trolando/oink
