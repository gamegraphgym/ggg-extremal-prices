# Variants, sources and justifications

This repository implements one algorithm, in three variants with separate tools:

| Tool | Variant | What it adds |
|---|---|---|
| `ggg_parity_solver_extremal_prices` | original | N. Fijalkow's construction on the price search of the OpenAI paper, every search run to the end |
| `ggg_parity_solver_extremal_prices_paper_opt` | paper refinements | the refinements below, each a consequence of the two works |
| `ggg_parity_solver_extremal_prices_extended` | extended | paper_opt with refinements from other work that keep the approach |

All run the same construction and the same price search with the same schedule (`--depth`, `--probes`,
`--root-factor`), and all check their answer before printing it. The purpose is empirical evidence of the
algorithm's efficiency, so none is a hybrid: no variant adds anything that would decide a game by another algorithm,
and none falls back on one when a search fails.

References: **[F]** N. Fijalkow, *Parity games in polynomial time*, Lean development,
<https://github.com/nathanael-fijalkow/ParityGamesInPtime> (no licence: its code is not copied here, only the
construction is re-implemented). **[OAI]** OpenAI, *Strongly polynomial linear programming*, November 24, 2026 edition,
<https://github.com/openai/math/tree/main/preprints/Strongly-polynomial-linear-programming-November-24-2026>; section
and lemma numbers are those of its PDF.

## The construction ([F])

For a start vertex a of a parity game with n vertices and min-parity priorities q below d:

- **Stopping game** (`Discount.lean`): at a vertex of priority q the play stops with probability t^(q+1), t = 1/(8n),
  paying 1 if q is even. Its value v exists, and **dichotomy** (`Determinacy.lean`, `value_dichotomy`): at every
  vertex j, either v_j >= 3/4 and player 0 (Even) wins the parity game from j, or v_j <= 1/4 and player 1 wins.
- **Oracle** (`Sign.lean`): R = 4 (8n)^d (`bigR`); a price vector p gives the point x_j = 1/2 + (p_j - p_a)/R
  (`point`, so x_a = 1/2), and coordinate i is labelled +1 iff T_i(x) > x_i (`answer`), T the Bellman operator.
- **Consistency** (`answer_true`, `answer_false`): with hidden costs c_j = floor(R (1 - v_j)) if v_a >= 3/4
  (`costEven`), or floor(R v_j) if v_a <= 1/4 (`costOdd`), all in [0, R], the label is the winner's sign at every
  coordinate minimising c_j + h p_j (h = +1 for player 0, -1 for player 1).

## Mismatches between the two works, and the choices made

| Topic | [F] relies on | [OAI] November 24 | Here |
|---|---|---|---|
| Price search | `extremalSignRecovery` of OpenAI's Lean development, "Theorem 1.3" of an earlier manuscript (*A strongly polynomial algorithm for linear programming*): experts with 64-slot tuples, one representative per comparison cell, a market by binary-scaled transshipment, 2^600 + 1 probes per node, depth floor(log2 N) + 1, inputSize^300 rounds | Theorem 2 (Sec. 6): 4-slot experts over an implicit pool in cells, the market's lexicographically first optimum (ellipsoid method), 2^19 + 1 probes per node, the least odd depth D with (5/4)^D > 2N | **Theorem 2 of [OAI]**: the better constants, and the edition we follow |
| Its contract | a hidden sign, an active set containing the anchor, costs in [0, R]; truthful at every minimiser of cost +- price; outputs the sign | all hypotheses (S, a) with demands in [-R', R']; consistency only at slots of maximum, nonnegative surplus; outputs prices meeting all demands | demands a_j = R + 1 - c_j in [1, R + 1] on the slots (j, h), so R' = R + 1 (see below) |
| Queries | one bit: coordinate i at prices p | a label vector at prices p | the vector: all coordinates' bits at the same prices |
| Parity | min-parity | - | ggg's max-parity read as min-parity: q = top - p, with top the largest priority rounded up to even (parities kept); d = max q + 1, the least valid bound |
| Output | the winner from one start vertex | - | winning regions and positional strategies of both players, checked |

**Why Theorem 2 of [OAI] gives [F]'s contract.** Take the hypothesis S = {(j, h) : all j}, h the winner's sign, with
demands a_j = R + 1 - c_j. Its surplus at slot (j, h) is a_j - h p_j = R + 1 - (c_j + h p_j), so the slots of
maximum surplus are exactly the minimisers of c_j + h p_j, where [F]'s oracle is truthful: the hypothesis is consistent
with every answer (Theorem 2 asks this only when the maximum surplus is nonnegative, a weaker requirement). Theorem 2
then returns prices with h x_j >= a_j >= 1 for every j, in particular h x_a >= 1: the sign of the anchor's price is
the winner. [F]'s consistency theorems are about the oracle alone, so they hold whatever search issues the queries.

## The original variant

It runs the construction and Theorem 2 as written, every search to the end. Refinements that never change a result:

- **Engine**: exact arithmetic throughout; the market's lexicographically first optimum computed by cutting planes
  over an exact simplex instead of the ellipsoid method (the same point; see "The linear programming backend");
  experts that permute the same four options merged with their multiplicity (they behave identically forever); lattice
  sums in the binomial basis; cells split only until their maximizing options are common (Sec. 6.6 splits on every
  comparison; the parts are unions of those cells); the previous proposal as the first cut; sums cached.
- **Attractor skipping**: vertices are decided in order, and a vertex in the attractor of a decided region of player
  p is won by p, so its search is not run (with the paper's schedule it could only return p).
- **Strategies by bisection** ([F] has none): restricting a vertex v owned by its winner to a subset of its moves
  keeps that player's whole winning region iff it keeps v (play the old winning strategy until v, then the new one
  from v). Halving v's moves and searching from v in the restricted game picks a half that keeps v; at one move left,
  that move is v's strategy.
- **Check**: both strategies must win their regions (closed region, and no cycle of the opponent's parity in the
  graph of the strategy); otherwise the solver reports an error instead of an answer.

### The linear programming backend (all variants)

[OAI] computes each market by the ellipsoid method, which gives the polynomial bound but is far slower in practice
than the simplex method, so a literal implementation would measure the ellipsoid method rather than the algorithm.
All variants use one backend instead. The market's minimizer is found by cutting planes: [OAI]'s separation oracle
(Phi at a point and an affine minorant tight there, Sec. 6.6) is the algorithm; the linear programs over the cuts are
the backend. Each has N + 1 variables and a constraint per cut, and is solved by the simplex method (Bland's rule) on
its dual, which has a constraint per primal variable, hence a tableau of N + 2 rows however many cuts there are. A new
cut is a new dual column, and the next solve continues from the last optimal basis.

**Why it is exact.** The objectives are nonnegative, so the dual's origin is feasible; a new column keeps the basis
feasible; the primal optimum is the vector of reduced costs of the dual slacks. Which optimum a linear program
returns, when it has several, changes only which cuts are added: each phase of the market ends at a minimizer of Phi
optimal in its coordinate, and the market returns the lexicographically first minimizer of Phi, which is unique ([OAI]
Sec. 6.6, "Computing the market minimizer"). Checked: identical query traces against a dense primal simplex (8
configurations); at N = 2, R = 1025 (one search, 3 probes) the dense primal simplex took 91% of 16.3 s, while with
the dual one the whole search takes 3.4 s.

**Measured apart.** The statistics `time_lp` (the backend) and `time_algorithm` (the rest of the solve) split the
solve time, and `lp_solves` counts the linear programs; the number of oracle calls depends on the backend too.

## The paper_opt variant

The same, with five refinements (and a sixth considered and not adopted). Each keeps every answer that the original
variant guarantees.

### 1. Certificates decide regions, with strategies

**Rule.** At every queried point x (with T(x) computed for the labels anyway): if T(x) >= x everywhere, player 0 wins
from every vertex j with x_j > 1/4, playing at each of its vertices a move that attains T_i(x), and from every vertex
that those moves and all of player 1's moves reach from there; the search stops. Symmetrically if T(x) <= x, for
player 1 and x_j < 3/4. The anchor is always decided (x_a = 1/2).

**Why.** [OAI] Sec. 9.1: if x <= T(x), the player-0 policy sigma that attains the maximum at every state guarantees an
expected payoff of at least x_j from every j against every strategy of player 1 (the stopping probabilities make the
terminal term vanish). So in the game restricted to sigma, the value is at least x_j > 1/4 at those j, and [F]'s
dichotomy, applied to that restricted parity game, makes player 0 win there with sigma. A vertex reached from j under
sigma starts a suffix of a play from j, so sigma wins from it too (parity is prefix-independent).

**Combining strategies.** A vertex takes its move from the first certificate that decides it. Along a play, the index
of that certificate never increases (the moves of certificate k, and all of the opponent's moves, stay in its region),
so the play eventually follows a single certificate's strategy, which wins. Fixing these moves therefore keeps every
winning region, so the bisection of the remaining vertices stays valid.

### 2. Early leaves

**Rule.** A node at level l (0 < l < D) whose history y_0..y_(l-1) has, in every coordinate, at least k_l proposals
<= and at least k_l proposals >= its coordinatewise median c returns c at once, as a leaf would (wealth unchanged),
where k_l is the least k with 4^k 5^l > |S| 8^l, |S| = N the largest hypothesis the search needs (refinement 5;
2N without it).

**Why.** This is the counting of Lemma 6.1 (leaves) at level l. If some slot s = (i, h) of a consistent hypothesis had
surplus above the node's threshold at c, then every ancestor y with h y_i <= h c_i had at least that surplus, above
the threshold given to its child (thresholds never decrease along the path), so s was fully boosted (x4) there; every
level divides by 1 + 3 delta = 8/5, and s started with mass 1/|S|, the uniform distribution on S at the root. With k_l
such ancestors its mass would exceed 4^(k_l) / (|S| (8/5)^l) > 1. So the node succeeds, as a leaf does, and Lemmas
6.2-6.4 apply unchanged (a node that returns early is a leaf of a smaller tree). The same rule is in Oink (T. van
Dijk, `certifies_median` in `src/solvers/ep_search.cpp`); it is derived here from Lemma 6.1.

### 3. The first descent at 0

**Rule.** The first probe of the root, and of every node reached by first probes only, proposes y = 0 without solving
the market.

**Why.** There the wealth is still equal for every expert and every ancestor proposal is 0. Mapping each slot (i, h) to
(i, -h) maps the pool onto itself with the same wealth (a pivot's tau is unchanged, as the ancestors are 0), so
Phi(-y) = Phi(y), and 0 minimises the convex Phi. It is the only minimiser: for y != 0 the directional derivative of
Phi at 0 along u is the sum over mirror pairs of experts of max(-h u) + max(h u) >= 0, and the zero-threshold experts
that repeat one slot (i, +-1) with guess 0 ([OAI] Sec. 6.6; kept by refinement 5) contribute |u_i| > 0 for some i.
So 0 is also the
lexicographically first minimiser: the run is unchanged (checked: identical traces). Oink's search makes the same
observation (the comment at its first descent).

### 4. The root's majority stop

**Rule.** The root stops as soon as a strict majority of its r_0 children returned prices of the same sign at the
anchor, if probes remain, and returns the median of its children so far.

**Why.** The root returns the coordinatewise median of its children, and the solver reads only the sign of its
anchor coordinate ([F]). Once more than r_0 / 2 children are positive (negative) there, the median of all r_0 children
is positive (negative) whatever the rest return, and so is the median of the children so far. Only the anchor's
coordinate of the output is meaningful then.

### 5. Experts on one sign

**Rule.** The pool keeps only the experts whose four slots and pivot slot have the same sign (for both signs), guessing
demands in [0, R] instead of [-R, R], R the search's demand bound (4 (8n)^d + 1). The count |E| in the root's number
of probes r_0 is that of this pool, and early leaves count with |S| <= N (refinement 2).

**Why.** The solver needs Theorem 2 only for the hypotheses S = {(j, h)}, one sign h, with demands R - c_j in [1, R]
(see "Why Theorem 2 of [OAI] gives [F]'s contract"). For a fixed consistent hypothesis, the proof of Theorem 2 uses the
pool only through: the market inequality of Sec. 6.1, true for any pool; the experts weighted in Lemmas 6.2-6.4 (the
distributions nu and pi), which draw their four slots and their pivot slot from the distribution m on S and guess the
true demands, so they have sign h and guesses in [1, R], and belong to the smaller pool; and the bound on the root's
wealth, |E|, which r_0 takes from the smaller pool. A hypothesis on one sign has at most N slots, so Lemma 6.1 starts
each slot with mass 1/|S| >= 1/N. Guess 0 is kept, although the proof does not need it, so that refinement 3 keeps its
unique minimiser. The Lean development of OpenAI that [F] relies on uses experts of a single sign
(`Skeleton.positive` in `OAI/.../PriceGame`). At n = 2 the pool has 30 groups instead of 175 at depth 1.

### Not adopted: half-integral prices

[OAI] Sec. 6.6 shows that every proposal at an optimal vertex, hence every median and every price of the tree, is
half-integral. This is not exploited: the time goes to evaluating Phi at the cutting-plane iterates and to the
linear programs over the cuts, at arbitrary rational points; only the final proposals are half-integral.

## The extended variant

`ggg_parity_solver_extremal_prices_extended`: paper_opt with refinements from other work, chosen to keep the
approach. Every vertex is still decided by a price search, or by a certificate met at one of its queries, or by an
attractor of decided regions (as in the original variant); nothing decides a vertex by another algorithm. These
refinements are not stated in [F] or [OAI]; each is justified below.

### E1. Searching the undecided subgame

**Rule.** Each search runs on the subgame of the vertices not decided yet, with the moves inside it and its own
priorities compressed (order and parities kept), so with its own n, d, R = 4 (8n)^d and depth D.

**Why.** Decided regions are closed under attractors. A vertex v of player p outside both attractors has no move into
p's region (else p's attractor would hold it) and a move outside the opponent's region (else the opponent's would), so
every undecided vertex keeps a move: the subgame is a game. Its winners are those of the whole game: a player keeps
its winning strategy (the moves it gives up lead into the opponent's region, the opponent's lead into the player's).
Standard (Zielonka's algorithm, Oink's EP rebuilding its arena each round).

### E2. Bottom components first

**Rule.** The search runs on the bottom strongly connected component, among the undecided vertices, with the least
vertex, anchored at that vertex.

**Why.** A bottom component of the undecided subgame has no move to another undecided vertex, so its plays stay in it
and its winners are those of the subgame. Standard (Oink's `--scc` option).

### E3. Certificates on traps

**Rule.** At a queried point x, for each player p, let W be the largest set of vertices such that every vertex of p in
W has a move into W that improves x (its step is >= x_v for p = 0, <= x_v for p = 1) and every vertex of the opponent in
W has all its moves in W, each improving x. If the anchor is in W, p wins from W's vertices with x_j > 1/4 (p = 0) or
x_j < 3/4 (p = 1), and from what p's best moves in W and all of the opponent's moves reach from there, playing those
best moves; the search stops. W is computed by removing violating vertices until none is left.

**Why.** W is a trap for the opponent, and in the game restricted to W (p's moves into W, all of the opponent's) the
Bellman update improves x everywhere; refinement 1's argument applies in that game, whose plays are plays of the whole
game. With W the whole game this is refinement 1. Oink certifies dominions the same way (`supported_dominions`, on its
energy weights).

### E4. Strategies: known moves first, then bisection on regions

**Rule.** The moves of the certificates, the moves by which attractors took their vertices, and, for a vertex decided
by its own search, its best move at the search's last point, are checked first; if both strategies win their regions
the bisection is skipped. Otherwise the bisection runs with the certificates' and attractors' moves fixed, and each
halving searches the winner's region only, with the moves inside it.

**Why.** The answer is checked anyway, so trying moves costs nothing in soundness. Fixing an attractor's move keeps
the region (it leads into an earlier layer of the attractor). A region is a dominion of its winner: the opponent cannot
leave it and the winner never needs to, so searching it decides the same as searching the whole game. Oink checks its
greedy moves before its bisection in the same way.

### E5. Merged repeated slots (exact)

**Rule.** In a group whose sorted tuple repeats a slot, the options at that slot become one option that guesses the
largest of their guesses. A cell then stands, at each of its points b, for 4!/prod_s m_s! orderings of the slots times
prod_s ((b_s - lo + 1)^m_s - (b_s - lo)^m_s) guesses, for m_s repetitions of slot s and guesses in [lo, R].

**Why.** Options at one slot have utilities that differ only by their guesses, so only the largest can be maximal,
and options that tie there pay the same feedback: Phi and every gain depend on the largest guess per slot only. The
m-tuples of guesses in [lo, R] with maximum b number (b - lo + 1)^m - (b - lo)^m. The weighted sums over a cell stay
in the binomial basis of the unweighted ones, since (y + 1)^m - y^m = sum_k S(m, k) k! C(y, k - 1) (Stirling numbers
of the second kind), and a group with repeated slots needs fewer variables. Source: Oink (`Tuple` in
`ep_experts.cpp`). Checked: weighted sums against brute force (400 random cells), pool sizes against |E|, identical
query traces (8 configurations, with and without the paper_opt refinements).

### E6. Merged equivalent pivots (exact)

**Rule.** Threshold groups that differ only by their pivot slot, at the same level j, stand for each other while their
pivots have had equal prices at every proposal of level j so far: Phi evaluates the first of them, weighted by their
number. All of them are still refined, so they can separate later.

**Why.** A threshold expert depends on its pivot slot only through that slot's prices at level j (its threshold is
its pivot guess minus that price, and the pivot guess ranges over the same interval at every slot). By induction over
refinements and settlements, such groups have the same cells and the same wealth: every refinement compares the same
utilities. Source: Oink (`PivotClasses` and `pivot_terms` in `ep_experts.cpp`). Checked: identical query traces.

### E7. Phi in parallel (exact)

**Rule.** With `--threads k` (default 1), Phi and the refinement of the cells run over the groups on k threads.

**Why.** Groups are independent and the sums exact, so the order of the additions does not matter. The default is 1,
so that timings compare across variants. Checked: identical query traces.

## Credits

Early leaves and the first descent at 0 also appear in Oink's EP solvers (T. van Dijk,
<https://github.com/trolando/oink>, Apache-2.0); here they are derived from [OAI] and no Oink code is used. The
extended variant's refinements E1-E7 are classical, general, or come from Oink's EP solvers, as noted at each; E5
and E6 are Oink's ideas (Apache-2.0), implemented here on this engine's cells without its code.
