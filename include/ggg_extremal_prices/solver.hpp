#pragma once

#include "ggg_extremal_prices/price_search.hpp"
#include "libggg/parity/graph.hpp"
#include "libggg/solutions/statistics.hpp"
#include "libggg/solvers/solver.hpp"
#include <boost/program_options.hpp>
#include <string>

namespace ggg {
namespace extremal_prices {

/**
 * @brief Parity games by extremal prices on a stopping game (the original variant)
 *
 * The construction of @cite Fijalkow-ParityGamesInPtime-2026 on top of the extremal price search, Theorem 2 of
 * @cite OAI-LP-2026 (price_search.hpp). For a start vertex a, read the game in min-parity with priorities
 * below d and play a stopping game: at a vertex of priority q the play stops with probability t^(q+1), t = 1/(8n),
 * paying 1 if q is even. Player 0 wins from a exactly when the value at a is at least 3/4, and player 1 exactly when it
 * is at most 1/4. With R = 4 (8n)^d, a query at prices p looks at the point x_j = 1/2 + (p_j - p_a)/R and labels each
 * vertex i with +1 iff the Bellman operator raises it, T_i(x) > x_i. The search runs with demand bound R + 1, and the
 * sign of the anchor's returned price is the winner (positive: player 0).
 *
 * Fijalkow decides one start vertex. The solver decides the vertices in order, skipping any vertex already in the
 * attractor of a decided region of the same winner (its search could only confirm it). A positional strategy comes from
 * bisection: restricting a vertex owned by its winner to half of its moves keeps that player's whole winning region
 * exactly when it keeps that vertex (play the old strategy until the vertex, then the new one), so each halving takes
 * one search from that vertex. Every search runs to the end.
 *
 * The search's guarantee needs the paper's schedule, which no run completes (about 10^29 probes already for one
 * vertex); smaller schedules (--depth, --probes, --root-factor) give no guarantee. The solver therefore checks its
 * answer, that both strategies win their regions, and reports an error rather than an unchecked answer.
 *
 * Running time: one search per vertex not attracted, plus sum over the strategy vertices of ceil(log2(out-degree)),
 * each search a run of price_search::compute with N = n and R = 4 (8n)^d + 1, so O(n^5 D) expert groups per market
 * evaluation and a number of probes set by the schedule; the check is O(d (n + m)). Space: the search's cells.
 *
 * Statistics: `searches` (price searches deciding a vertex), `attracted` (vertices decided by an attractor instead),
 * `strategy_searches` (price searches for the bisection), `probes` and `queries` (market proposals and label vectors,
 * over all searches), `lp_solves` (the markets' linear programs, over all searches), `time_lp` (milliseconds in the
 * linear programming backend, which [OAI] leaves to the ellipsoid method) and `time_algorithm` (milliseconds in the
 * rest of the solve: the algorithm itself, including the markets' objective).
 */
class ExtremalPricesSolver
    : public solvers::Solver<parity::graph::Graph,
                             solutions::WithStatistics<solutions::RSSolution<parity::graph::Graph>>> {
  public:
    using Solution = solutions::WithStatistics<solutions::RSSolution<parity::graph::Graph>>;

    ExtremalPricesSolver() = default;

    /// Adds --depth, --probes and --root-factor, the schedule of the price search.
    static void add_options(boost::program_options::options_description &options);
    /// Reads the schedule, checked while parsing (add_options).
    void set_options(const boost::program_options::variables_map &values);

    /**
     * @brief Solve the parity game
     * @throws std::runtime_error if the answer does not check (possible with a schedule smaller than the paper's)
     */
    Solution solve(const parity::graph::Graph &graph) override;
    std::string get_name() const override { return "Extremal prices (Fijalkow's stopping game)"; }

  protected:
    /// The variants: as written, with the refinements of the two works, and with external refinements too.
    enum class Variant { Original,
                         PaperOpt,
                         Extended };
    explicit ExtremalPricesSolver(Variant variant) : variant_(variant) {}

    unsigned threads_ = 1; ///< threads of each price search (extended only)

  private:
    Variant variant_ = Variant::Original;
    price_search::Schedule schedule_;
};

/**
 * @brief The original variant with every refinement that follows from the two works (docs/variants.md)
 *
 * The same construction, schedule and answers' guarantee, with:
 * - certificates: if T(x) >= x everywhere at a queried point x, the value is at least x (@cite OAI-LP-2026,
 *   Sec. 9.1), and the 3/4-1/4 dichotomy (@cite Fijalkow-ParityGamesInPtime-2026) then makes player 0 win from every
 *   vertex j with x_j > 1/4, with the moves that maximise T(x) as a winning strategy, and from every vertex those moves
 *   and all of player 1's reach; symmetrically if T(x) <= x, for player 1 and x_j < 3/4. The search stops there;
 *   the strategy at a vertex comes from the first certificate that decides it;
 * - in the search (price_search::Refinements): early leaves, the first descent at 0, the root's majority stop
 *   (only the sign of the anchor's price is read), and experts on one sign (only hypotheses on one sign are needed).
 *
 * Running time: at most that of the original variant. Statistics: those of the original variant, plus `certified`
 * (searches ended by a certificate), `certified_vertices` (vertices decided by certificates in searches deciding a
 * vertex), `early_leaves` (search nodes returned early) and `majority_stops` (searches whose root stopped at a
 * majority before its last probe).
 */
class ExtremalPricesPaperOptSolver : public ExtremalPricesSolver {
  public:
    ExtremalPricesPaperOptSolver() : ExtremalPricesSolver(Variant::PaperOpt) {}
    std::string get_name() const override {
        return "Extremal prices, paper refinements (Fijalkow's stopping game)";
    }
};

/**
 * @brief The paper_opt variant with refinements from other work that keep the approach (docs/variants.md)
 *
 * Every vertex is still decided by a price search or a certificate met by one; nothing decides it by another
 * algorithm. On top of paper_opt:
 * - in each search, exact speed-ups that leave its queries and output unchanged (price_search::Refinements):
 *   merged repeated slots and merged equivalent pivots, after Oink's implementation (@cite Oink), and Phi over groups
 *   on `--threads` threads;
 * - each search runs on the subgame of the undecided vertices (a valid game with the same winners there), restricted
 *   to one of its bottom strongly connected components, with its own priorities compressed: smaller n, d and R;
 * - certificates on traps: the largest player-(1-p) trap W on which player p's Bellman update restricted to W
 *   improves x certifies p's win from W's vertices with x_j > 1/4 (player 0) or x_j < 3/4 (player 1);
 * - strategies: the certificates' moves, the attractors' moves and each search's greedy move at its final point are
 *   checked first; only if they fail does the bisection run, each halving on the winner's region only.
 *
 * Running time: at most that of paper_opt, up to the subgames' construction. Statistics: those of paper_opt, plus
 * `searched_vertices` (the sum of the searched games' sizes, over all searches).
 */
class ExtremalPricesExtendedSolver : public ExtremalPricesSolver {
  public:
    ExtremalPricesExtendedSolver() : ExtremalPricesSolver(Variant::Extended) {}

    /// The schedule's options and --threads, the threads of each price search (default 1).
    static void add_options(boost::program_options::options_description &options);
    /// Reads the schedule and the threads.
    void set_options(const boost::program_options::variables_map &values);
    std::string get_name() const override {
        return "Extremal prices, extended refinements (Fijalkow's stopping game)";
    }
};

} // namespace extremal_prices
} // namespace ggg
