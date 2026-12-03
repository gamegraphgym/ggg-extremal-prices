# Benchmark: extremal prices against Zielonka's algorithm

The three extremal-prices solvers against ggg's recursive solver (Zielonka's algorithm), on 120 random parity games
in 12 groups of 10, one for each vertex count 2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 24 and 32, with priorities at most 5
and out-degree at most 2 ([games/](games), from ggg's generator). This measures how the algorithm behaves in
practice; it is not a competition.

| Solver | What it is |
|---|---|
| recursive | Zielonka's recursive algorithm, ggg's `ggg_parity_solver_recursive`: the classical baseline |
| original | `ggg_parity_solver_extremal_prices`: N. Fijalkow's polynomial-time construction (each vertex decided by the sign of a price) on the extremal price search of Theorem 2 of OpenAI's *Strongly polynomial linear programming*, as written |
| paper_opt | `ggg_parity_solver_extremal_prices_paper_opt`: the same, with refinements that the two works imply: certificates that decide regions with strategies, early leaves, the first descent at 0, the root's majority stop, experts on one sign |
| extended | `ggg_parity_solver_extremal_prices_extended`: paper_opt with refinements from other work, classical ones and Oink's, that keep the approach: searches on the undecided subgame's bottom components, certificates on traps, known moves before bisection, exact speed-ups |

The [README](../README.md) describes the construction, and [docs/variants.md](../docs/variants.md) justifies every
refinement. None of the three is a hybrid: every vertex is decided by a price search.

- **Schedule.** The extremal-prices solvers run with `--depth 1 --probes 3 --root-factor 0`: the paper's schedule
  needs about 10^29 probes for a single vertex. This schedule gives no guarantee, so every answer is checked: by the
  solver itself, which rejects winning strategies that do not win (status `rejected`), and against the winning regions
  of the recursive solver (status `wrong`, never seen). A search can also end at price 0, deciding nothing; the solver
  then stops with an error (status `undecided`).
- **Limits.** 300 s per game, one thread per solver (extended with the default `--threads 1`), 4 runs at a time.
  Vertex counts are run in increasing order, and once a solver solves no game of a vertex count, its larger games are
  not run (status `skipped`).
- **Time.** The solve time that the tools report (`time_solve`, without parsing). The extremal-prices tools also
  report `time_lp`, the time in the linear-programming backend, which the summary gives as a share.

## Results

**Summary: the approach is not competitive.** Zielonka's algorithm solves all 120 games, each within 1.1 ms; the
extremal-prices variants solve 7 (original), 23 (paper_opt) and 70 (extended) of them within 300 s each, and take
seconds to minutes wherever a search needs linear programs.

Measured on 3 Dec 2026 on an Intel Core i5-8250U (4 cores, 8 threads, 16 GB; Ubuntu 20.04, GCC 10.5, Release
builds), with 4 runs at a time on a machine also in other use, so small differences in time are not significant.

![Games solved by vertex count](plots/solved_by_vertex_count.png)

![Games solved within a time limit](plots/solved_within_time.png)

The range of the times: every game's time to solve, or why it was not solved, one panel per solver.

![Time per game by vertex count](plots/time_by_vertex_count.png)

The mean time by vertex count, two ways. Over the solved games only (top), the mean is optimistic and jumps between
vertex counts, as it averages whichever few games were solved; over all games, with the unsolved ones counted at the
time limit (bottom), it is a lower bound on the mean that a longer limit would give.

![Mean time by vertex count](plots/mean_time_by_vertex_count.png)

Games solved of 10 per vertex count, with the median time to solve of the solved games; time limit 300 s.
A dash: not run, since no game of a smaller vertex count was solved.

| vertices | recursive (Zielonka) | original | paper_opt | extended |
|---:|---|---|---|---|
| 2 | 10 (28.5 µs) | 4 (32.9 s); 6 rejected | 10 (2.58 s) | 10 (530 µs) |
| 3 | 10 (29.5 µs) | 3 (293 s); 1 rejected | 8 (12 s); 2 rejected | 10 (1.22 ms) |
| 4 | 10 (43 µs) | 0 | 4 (84.5 s); 2 undecided | 8 (600 µs); 1 rejected, 1 undecided |
| 5 | 10 (42.5 µs) | - | 1 (184 s) | 10 (10.5 ms) |
| 6 | 10 (49 µs) | - | 0 | 6 (558 µs); 1 rejected, 1 undecided |
| 8 | 10 (53.5 µs) | - | - | 7 (923 µs) |
| 10 | 10 (66 µs) | - | - | 8 (1.99 ms) |
| 12 | 10 (77 µs) | - | - | 2 (3.15 ms); 2 rejected |
| 16 | 10 (94 µs) | - | - | 4 (554 ms); 2 rejected |
| 20 | 10 (94.5 µs) | - | - | 1 (701 µs); 3 rejected |
| 24 | 10 (144 µs) | - | - | 2 (62.6 s) |
| 32 | 10 (210 µs) | - | - | 2 (6.78 s) |

| solver | solved | timeout | rejected | undecided | wrong | failed | not run | solved without linear programs | linear programs' share of the solved games' time |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| recursive (Zielonka) | 120 | 0 | 0 | 0 | 0 | 0 | 0 | n/a | n/a |
| original | 7 | 16 | 7 | 0 | 0 | 0 | 90 | 0 | 2% |
| paper_opt | 23 | 23 | 2 | 2 | 0 | 0 | 70 | 2 | 25% |
| extended | 70 | 39 | 9 | 2 | 0 | 0 | 0 | 49 | 60% |

- Zielonka's algorithm solves all 120 games, each within 1.1 ms (11 ms in all). The extremal-prices variants solve
  7 (original), 23 (paper_opt) and 70 (extended) of them, the first two none with more than 3 and 5 vertices.
- Extended solves the games whose searches stay small: it searches only the bottom components of the undecided
  subgame, and the attractors of the decided regions take the rest (half of a solved game's vertices at the median).
  Averaged over a solved game's searches, a search covers 2 vertices at the median, 7 at most. 49 of its 70 solved
  games need no linear program: every search ends with a certificate at its first query. The other 21, up to 32
  vertices, take 7.5 s at the median; with linear programs, the median is 78 s for original (7 games) and 12 s for
  paper_opt (21 games).
- The time is the algorithm's, not the backend's: the linear programs take 2% (original), 25% (paper_opt) and 60%
  (extended) of the solved games' time, and the rest alone is still 3.3 s at the median for extended's 21 games with
  linear programs (77 s original, 9.9 s paper_opt).
- No wrong answer is printed. With the short schedule, 18 answers are rejected by the solvers' check and 4 searches
  end at price 0 (`undecided`); the paper's schedule would avoid both, at about 10^29 probes per vertex.

## Reproduce

Build ggg's parity tools at commit `f45ccf3`, and this repository as in the [README](../README.md#build):

```bash
git clone https://github.com/gamegraphgym/ggg && cd ggg && git checkout f45ccf3
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DTOOLS_PARITY=ON
cmake --build build -j$(nproc)
```

Then, from this repository's root (Python 3 with matplotlib):

```bash
python3 benchmark/run_benchmark.py --ggg-bin ../ggg/build/bin      # hours; --resume continues an interrupted run
python3 benchmark/plot_results.py                                  # plots/ and results/summary.md
```

`benchmark/generate_games.sh ../ggg/build/bin/ggg_parity_generate` regenerates the games (seed 2026); the generator's
random distributions depend on the C++ standard library, so the committed games are the reference.

## Files

- `games/`: the games, `n<vertices>_<k>.dot`.
- `results/results.json`: one record per run with the fields of ggg's `extra/scripts/benchmark.sh` (`solver`,
  `game`, `type`, `status`, `time` in seconds, `vertices`, `edges`, `timestamp`), so that ggg's plot scripts read it
  too, plus `wall_time`, the solver's `statistics` and, for failed runs, `error`.
- `results/summary.md`: the tables above.
- `plots/`: the plots above.
- `generate_games.sh`, `run_benchmark.py`, `plot_results.py`: the scripts.
