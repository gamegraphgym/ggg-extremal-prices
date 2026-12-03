#include "ggg_extremal_prices/solver.hpp"
#include "libggg/arena/arena.hpp"
#include "libggg/arena/attractor.hpp"
#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/strong_components.hpp>
#include <algorithm>
#include <array>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace ggg {
namespace extremal_prices {

namespace {

namespace ep = price_search;
using ep::Integer;
using ep::Rational;
using Moves = std::vector<std::vector<int>>; // successors per vertex

/// A game on vertices 0..n-1: the whole game, or a subgame whose vertex i is vertex `global[i]` of the whole game.
struct Game {
    std::vector<int> owner, priority, global;
    Moves moves;
};

/// The stopping game of a min-parity game: stop probability t^(q+1), t = 1/(8n), reward 1 on even q.
struct StoppingGame {
    std::vector<int> owner;
    std::vector<Rational> stop_reward; ///< stop probability times reward
    std::vector<Rational> continue_;   ///< 1 - stop probability
    Integer R;                         ///< 4 (8n)^d
};

/// The solver's statistics.
struct Counters {
    std::uint64_t searches = 0;
    std::uint64_t attracted = 0;
    std::uint64_t strategy_searches = 0;
    std::uint64_t probes = 0;
    std::uint64_t queries = 0;
    std::uint64_t lp_solves = 0;
    std::uint64_t lp_nanoseconds = 0;
    // paper_opt and extended
    std::uint64_t certified = 0;
    std::uint64_t certified_vertices = 0;
    std::uint64_t early_leaves = 0;
    std::uint64_t majority_stops = 0;
    // extended
    std::uint64_t searched_vertices = 0;
};

/// The stopping game of a max-parity game, read in min-parity with the same parities and priorities below d.
StoppingGame stopping_game(const Game &game) {
    const int n = static_cast<int>(game.owner.size());
    const int top = *std::max_element(game.priority.begin(), game.priority.end());
    const int even_top = top + top % 2;
    const Rational t(1, 8 * n);
    StoppingGame stopping;
    int d = 0;
    for (int v = 0; v < n; ++v) {
        const int q = even_top - game.priority[v];
        d = std::max(d, q + 1);
        Rational stop = 1;
        for (int i = 0; i <= q; ++i) {
            stop *= t;
        }
        stopping.owner.push_back(game.owner[v]);
        stopping.stop_reward.push_back(q % 2 == 0 ? stop : Rational(0));
        stopping.continue_.push_back(1 - stop);
    }
    stopping.R = 4;
    for (int i = 0; i < d; ++i) {
        stopping.R *= 8 * n;
    }
    return stopping;
}

/**
 * The subgame of `whole` on `vertices` (sorted), with the moves inside it and its priorities compressed (order and
 * parities kept). The caller guarantees that every vertex keeps a move.
 */
Game subgame(const Game &whole, const std::vector<int> &vertices) {
    std::vector<int> local(whole.owner.size(), -1);
    for (std::size_t i = 0; i < vertices.size(); ++i) {
        local[vertices[i]] = static_cast<int>(i);
    }
    std::vector<int> distinct;
    for (const int v : vertices) {
        distinct.push_back(whole.priority[v]);
    }
    std::sort(distinct.begin(), distinct.end());
    distinct.erase(std::unique(distinct.begin(), distinct.end()), distinct.end());
    std::vector<int> compressed(distinct.size());
    for (std::size_t k = 0; k < distinct.size(); ++k) {
        compressed[k] = k == 0 ? distinct[0] % 2
                               : compressed[k - 1] + (distinct[k] % 2 == distinct[k - 1] % 2 ? 0 : 1);
    }
    Game game;
    game.global = vertices;
    for (const int v : vertices) {
        game.owner.push_back(whole.owner[v]);
        const auto k = std::lower_bound(distinct.begin(), distinct.end(), whole.priority[v]) - distinct.begin();
        game.priority.push_back(compressed[static_cast<std::size_t>(k)]);
        game.moves.emplace_back();
        for (const int u : whole.moves[v]) {
            if (local[u] >= 0) {
                game.moves.back().push_back(local[u]);
            }
        }
        if (game.moves.back().empty()) { // only after a wrong decision
            throw std::runtime_error("extremal prices: inconsistent decisions (possible with a schedule smaller than "
                                     "the paper's)");
        }
    }
    return game;
}

/**
 * A certificate met at a queried point x: `player` wins from every vertex of `region` (in the searched game), playing
 * `best` at its vertices there.
 */
struct Certificate {
    int player = 0;
    std::vector<int> region;
    std::vector<int> best; ///< per vertex, the player's move (a successor attaining its update)
};

/// The result of one search: the winner from the anchor, the certificate that ended it if any, and its last point.
struct Outcome {
    int winner = 0;
    std::optional<Certificate> certificate;
    std::vector<Rational> x; ///< the point of the returned prices (no certificate)
};

/// Adds to `region` every vertex reached from it by the player's `best` moves and all moves of the opponent.
void close_region(const StoppingGame &game, const Moves &succ, Certificate &certificate) {
    std::vector<bool> seen(game.owner.size(), false);
    for (const int v : certificate.region) {
        seen[v] = true;
    }
    for (std::size_t k = 0; k < certificate.region.size(); ++k) {
        const int v = certificate.region[k];
        const auto follow = [&](int u) {
            if (!seen[u]) {
                seen[u] = true;
                certificate.region.push_back(u);
            }
        };
        if (game.owner[v] == certificate.player) {
            follow(certificate.best[v]);
        } else {
            for (const int u : succ[v]) {
                follow(u);
            }
        }
    }
}

/// paper_opt: the certificate at the point x with Bellman update T(x), if T(x) >= x or T(x) <= x everywhere.
std::optional<Certificate> certify(const StoppingGame &game, const Moves &succ, const std::vector<Rational> &x,
                                   const std::vector<Rational> &update, const std::vector<int> &best) {
    const int n = static_cast<int>(x.size());
    bool raised = true, lowered = true;
    for (int i = 0; i < n; ++i) {
        raised = raised && update[i] >= x[i];
        lowered = lowered && update[i] <= x[i];
    }
    if (!raised && !lowered) {
        return std::nullopt;
    }
    // T(x) >= x: the greedy moves of player 0 guarantee at least x_j from every j (Sec. 9.1 of the paper), so the
    // value there exceeds 1/4 when x_j does, hence is at least 3/4 and player 0 wins, in the game restricted to those
    // moves too (Fijalkow's dichotomy); a play from a reached vertex continues one from j. Symmetrically for player 1.
    Certificate certificate;
    certificate.player = raised ? 0 : 1;
    certificate.best = best;
    for (int j = 0; j < n; ++j) {
        if (certificate.player == 0 ? x[j] > Rational(1, 4) : x[j] < Rational(3, 4)) {
            certificate.region.push_back(j);
        }
    }
    close_region(game, succ, certificate);
    return certificate;
}

/**
 * extended: a certificate on a trap at the point x, if one contains the anchor a. For player p, W is the largest set
 * such that every vertex of the opponent in W has all its moves in W, each improving x (step >= x_v for p = 0, <= x_v
 * for p = 1), and every vertex of p in W has such a move in W. W is a trap for the opponent, and in the game
 * restricted to W p's update improves x everywhere, so the paper_opt argument applies there and p wins from W's
 * vertices with x_j > 1/4 (p = 0) or x_j < 3/4 (p = 1), playing the best move in W; the opponent cannot leave W.
 * With W the whole game this is paper_opt's certificate.
 */
std::optional<Certificate> certify_trap(const StoppingGame &game, const Moves &succ, const std::vector<Rational> &x,
                                        int a) {
    const int n = static_cast<int>(x.size());
    for (int p = 0; p < 2; ++p) {
        const auto improves = [&](int v, int u) {
            const Rational step = game.stop_reward[v] + game.continue_[v] * x[u];
            return p == 0 ? step >= x[v] : step <= x[v];
        };
        std::vector<bool> in(n, true);
        for (bool changed = true; changed;) {
            changed = false;
            for (int v = 0; v < n; ++v) {
                if (!in[v]) {
                    continue;
                }
                bool keep = game.owner[v] != p;
                for (const int u : succ[v]) {
                    const bool good = in[u] && improves(v, u);
                    keep = game.owner[v] == p ? keep || good : keep && good;
                }
                if (!keep) {
                    in[v] = false;
                    changed = true;
                }
            }
        }
        if (!in[a]) {
            continue;
        }
        Certificate certificate;
        certificate.player = p;
        certificate.best.assign(n, -1);
        for (int v = 0; v < n; ++v) {
            if (!in[v]) {
                continue;
            }
            if (game.owner[v] == p) {
                std::optional<Rational> value;
                for (const int u : succ[v]) {
                    if (!in[u]) {
                        continue;
                    }
                    Rational step = game.stop_reward[v] + game.continue_[v] * x[u];
                    if (!value || (p == 0 ? step > *value : step < *value)) {
                        value = std::move(step);
                        certificate.best[v] = u;
                    }
                }
            }
            if (p == 0 ? x[v] > Rational(1, 4) : x[v] < Rational(3, 4)) {
                certificate.region.push_back(v);
            }
        }
        close_region(game, succ, certificate);
        return certificate;
    }
    return std::nullopt;
}

/// How the searches run: the schedule, the variant's refinements and, for the extended variant, the threads.
struct Setup {
    ep::Schedule schedule;
    bool refined = false;  ///< paper_opt and extended
    bool extended = false; ///< extended
    unsigned threads = 1;  ///< extended: threads of each search
};

/// One search from a in the game with moves `succ`, with the refinements of the variant.
Outcome anchored(const StoppingGame &game, const Moves &succ, int a, const Setup &setup, ep::SumsCache &cache,
                 Counters &counters) {
    const std::size_t n = game.owner.size();
    std::optional<Certificate> certificate;
    std::vector<Rational> x(n), update(n); // the point and its Bellman update T(x)
    std::vector<int> best(n);              // a successor attaining T_i(x)
    const auto point = [&](const std::vector<Rational> &p) {
        for (std::size_t j = 0; j < n; ++j) {
            x[j] = Rational(1, 2) + (p[j] - p[a]) / game.R;
        }
    };
    const auto labels = [&](const std::vector<Rational> &p) -> std::optional<std::vector<int>> {
        point(p);
        for (std::size_t i = 0; i < n; ++i) {
            std::optional<Rational> value;
            for (const int j : succ[i]) {
                Rational candidate = game.stop_reward[i] + game.continue_[i] * x[j];
                if (!value || (game.owner[i] == 0 ? candidate > *value : candidate < *value)) {
                    value = std::move(candidate);
                    best[i] = j;
                }
            }
            update[i] = *value;
        }
        if (setup.refined) {
            certificate = setup.extended ? certify_trap(game, succ, x, a) : certify(game, succ, x, update, best);
            if (certificate) {
                return std::nullopt;
            }
        }
        std::vector<int> z(n);
        for (std::size_t i = 0; i < n; ++i) {
            z[i] = update[i] > x[i] ? 1 : -1;
        }
        return z;
    };
    ep::Refinements refinements;
    if (setup.refined) {
        refinements.early_leaves = true;
        refinements.zero_start = true;
        refinements.sign_of = static_cast<std::size_t>(a);
        refinements.one_sign = true;
    }
    if (setup.extended) {
        refinements.merge_slots = true;
        refinements.merge_pivots = true;
        refinements.threads = setup.threads;
    }
    ep::Statistics stats;
    const auto prices = ep::compute(n, game.R + 1, setup.schedule, refinements, labels, stats, &cache);
    counters.probes += stats.probes;
    counters.queries += stats.queries;
    counters.lp_solves += stats.lps;
    counters.lp_nanoseconds += stats.lp_nanoseconds;
    counters.early_leaves += stats.early_leaves;
    counters.majority_stops += stats.majority_stop ? 1 : 0;
    counters.searched_vertices += n;
    if (!prices) {
        ++counters.certified;
        return {certificate->player, std::move(certificate), {}};
    }
    if ((*prices)[a] == 0) {
        throw std::runtime_error("extremal prices: the search returned price 0 at a start vertex");
    }
    point(*prices);
    return {(*prices)[a] > 0 ? 0 : 1, std::nullopt, x};
}

/// Empty if `player`'s strategy wins all of its region (max-parity), otherwise what fails.
std::string check_player(const arena::ExplicitArena &arena, const std::vector<int> &priority,
                         const std::vector<int> &winner, const std::vector<int> &strategy, int player) {
    const int n = static_cast<int>(arena.num_vertices());
    Moves edges(n); // the region's graph: the strategy's moves for `player`, all moves for the opponent
    for (int v = 0; v < n; ++v) {
        if (winner[v] != player) {
            continue;
        }
        const auto succ = arena.successors(v);
        if (arena.owner(v) == player) {
            if (strategy[v] < 0 || std::find(succ.begin(), succ.end(), strategy[v]) == succ.end() ||
                winner[strategy[v]] != player) {
                return "a vertex of player " + std::to_string(player) + " has no move inside its region";
            }
            edges[v] = {strategy[v]};
            continue;
        }
        for (const auto u : succ) {
            if (winner[u] != player) {
                return "player " + std::to_string(1 - player) + " can leave player " + std::to_string(player) +
                       "'s region";
            }
            edges[v].push_back(static_cast<int>(u));
        }
    }
    // A cycle whose top priority p has the opponent's parity: in the region's graph restricted to priorities <= p, a
    // vertex of priority p with a self-loop or in a strongly connected component of two or more vertices.
    std::vector<int> tops; // the opponent's priorities in the region
    for (int v = 0; v < n; ++v) {
        if (winner[v] == player && priority[v] % 2 != player) {
            tops.push_back(priority[v]);
        }
    }
    std::sort(tops.begin(), tops.end());
    tops.erase(std::unique(tops.begin(), tops.end()), tops.end());
    for (const int p : tops) {
        boost::adjacency_list<boost::vecS, boost::vecS, boost::directedS> graph(n);
        for (int u = 0; u < n; ++u) {
            for (const int w : edges[u]) {
                if (priority[u] <= p && priority[w] <= p) {
                    boost::add_edge(u, w, graph);
                }
            }
        }
        std::vector<int> component(n), size(n);
        boost::strong_components(graph, component.data());
        for (const int c : component) {
            ++size[c];
        }
        for (int v = 0; v < n; ++v) {
            if (winner[v] != player || priority[v] != p) {
                continue;
            }
            if (size[component[v]] > 1 || std::find(edges[v].begin(), edges[v].end(), v) != edges[v].end()) {
                return "player " + std::to_string(1 - player) + " wins a cycle of top priority " + std::to_string(p) +
                       " in player " + std::to_string(player) + "'s region";
            }
        }
    }
    return {};
}

/// Empty if both players' strategies win their regions, otherwise what fails.
std::string check(const arena::ExplicitArena &arena, const std::vector<int> &priority, const std::vector<int> &winner,
                  const std::vector<int> &strategy) {
    for (int player = 0; player < 2; ++player) {
        std::string problem = check_player(arena, priority, winner, strategy, player);
        if (!problem.empty()) {
            return problem;
        }
    }
    return {};
}

/**
 * A positional strategy for each vertex owned by its winner: halve its moves, keeping the half that still wins it.
 * Vertices whose `moves` are already a single move keep it. With `regions` (extended), each halving searches the
 * winner's region only, with the moves inside it.
 */
std::vector<int> bisect(const Game &whole, Moves moves, const std::vector<int> &winner, const Setup &setup,
                        ep::SumsCache &cache, Counters &counters) {
    const bool regions = setup.extended;
    const int n = static_cast<int>(moves.size());
    std::vector<int> strategy(n, -1);
    for (int v = 0; v < n; ++v) {
        if (whole.owner[v] != winner[v]) {
            continue;
        }
        if (regions) { // a move out of the region never wins
            std::erase_if(moves[v], [&](int u) { return winner[u] != winner[v]; });
        }
        while (moves[v].size() > 1) {
            const auto half = static_cast<std::ptrdiff_t>(moves[v].size() / 2);
            auto trial = moves;
            trial[v].assign(moves[v].begin(), moves[v].begin() + half);
            ++counters.strategy_searches;
            int found = 0;
            if (regions) {
                std::vector<int> region;
                for (int u = 0; u < n; ++u) {
                    if (winner[u] == winner[v]) {
                        region.push_back(u);
                    }
                }
                Game restricted = whole;
                restricted.moves = trial;
                const Game sub = subgame(restricted, region);
                const int local = static_cast<int>(std::lower_bound(region.begin(), region.end(), v) - region.begin());
                found = anchored(stopping_game(sub), sub.moves, local, setup, cache, counters).winner;
            } else {
                found = anchored(stopping_game(whole), trial, v, setup, cache, counters).winner;
            }
            if (found == winner[v]) {
                moves[v] = std::move(trial[v]);
            } else {
                moves[v].erase(moves[v].begin(), moves[v].begin() + half);
            }
        }
        strategy[v] = moves[v].front();
    }
    return strategy;
}

/// Records the counters as the solution's statistics (each variant's are those of the previous one, and more).
template <typename Solution>
void record(Solution &solution, const Counters &counters, int level, std::chrono::steady_clock::time_point begin) {
    const double total = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - begin).count();
    const double lp = static_cast<double>(counters.lp_nanoseconds) / 1e6;
    solution.set_statistic("searches", counters.searches);
    solution.set_statistic("attracted", counters.attracted);
    solution.set_statistic("strategy_searches", counters.strategy_searches);
    solution.set_statistic("probes", counters.probes);
    solution.set_statistic("queries", counters.queries);
    solution.set_statistic("lp_solves", counters.lp_solves);
    solution.set_statistic("time_lp", lp);
    solution.set_statistic("time_algorithm", total - lp);
    if (level >= 1) {
        solution.set_statistic("certified", counters.certified);
        solution.set_statistic("certified_vertices", counters.certified_vertices);
        solution.set_statistic("early_leaves", counters.early_leaves);
        solution.set_statistic("majority_stops", counters.majority_stops);
    }
    if (level >= 2) {
        solution.set_statistic("searched_vertices", counters.searched_vertices);
    }
}

/**
 * extended: the next game to search, among the undecided vertices (a subgame: a vertex of player p outside the
 * attractor of p's decided region has no move into it, and outside the opponent's attractor it has a move outside it),
 * the bottom strongly connected component with the least vertex; its plays stay in it, so its winners are those of
 * the whole game.
 */
std::vector<int> next_component(const Game &whole, const std::vector<int> &winner) {
    const int n = static_cast<int>(winner.size());
    boost::adjacency_list<boost::vecS, boost::vecS, boost::directedS> graph(n);
    for (int v = 0; v < n; ++v) {
        if (winner[v] < 0) {
            for (const int u : whole.moves[v]) {
                if (winner[u] < 0) {
                    boost::add_edge(v, u, graph);
                }
            }
        }
    }
    std::vector<int> component(n);
    boost::strong_components(graph, component.data());
    std::vector<bool> leaves(n, false); // components with an edge to another undecided component
    for (int v = 0; v < n; ++v) {
        if (winner[v] < 0) {
            for (const int u : whole.moves[v]) {
                if (winner[u] < 0 && component[u] != component[v]) {
                    leaves[component[v]] = true;
                }
            }
        }
    }
    std::vector<int> vertices;
    for (int v = 0; v < n; ++v) {
        if (winner[v] < 0 && !leaves[component[v]] && (vertices.empty() || component[v] == component[vertices[0]])) {
            vertices.push_back(v);
        }
    }
    return vertices;
}

} // namespace

void ExtremalPricesSolver::add_options(boost::program_options::options_description &options) {
    namespace po = boost::program_options;
    const ep::Schedule paper;
    // Checked while parsing, so that a bad value is a command-line error (exit code 2). Signed, so that a negative
    // value is reported rather than wrapped around.
    const auto check = [](const char *name, bool odd, bool zero, std::int64_t max) {
        return [=](std::int64_t value) {
            if (value < 0 || value > max || (value % 2 != (odd ? 1 : 0) && !(zero && value == 0))) {
                throw po::error(std::string("--") + name + " must be " + (odd ? "odd" : "even") +
                                (zero ? " or 0" : "") + ", from 0 to " + std::to_string(max) + ", not " +
                                std::to_string(value));
            }
        };
    };
    constexpr auto most = std::numeric_limits<std::int64_t>::max();
    const auto number = [](std::uint64_t value) {
        return po::value<std::int64_t>()->default_value(static_cast<std::int64_t>(value));
    };
    options.add_options()(
        "depth", number(paper.depth)->notifier(check("depth", true, true, ep::Schedule::max_depth)),
        "Price search: leaf level, odd, at most 255; 0 for the paper's, the least odd D with (5/4)^D > 2n");
    options.add_options()("probes", number(paper.probes)->notifier(check("probes", true, false, most)),
                          "Price search: probes at each internal node below the root, odd (paper: 2^19 + 1)");
    options.add_options()("root-factor", number(paper.root_factor)->notifier(check("root-factor", false, false, most)),
                          "Price search: the root makes probes + root-factor ceil(log2(|E| + 1)) probes, even "
                          "(paper: 3072)");
}

void ExtremalPricesSolver::set_options(const boost::program_options::variables_map &values) {
    schedule_.depth = static_cast<std::size_t>(values["depth"].as<std::int64_t>());
    schedule_.probes = static_cast<std::uint64_t>(values["probes"].as<std::int64_t>());
    schedule_.root_factor = static_cast<std::uint64_t>(values["root-factor"].as<std::int64_t>());
}

void ExtremalPricesExtendedSolver::add_options(boost::program_options::options_description &options) {
    namespace po = boost::program_options;
    ExtremalPricesSolver::add_options(options);
    options.add_options()("threads",
                          po::value<std::int64_t>()->default_value(1)->notifier([](std::int64_t value) {
                              if (value < 1 || value > 1024) {
                                  throw po::error("--threads must be from 1 to 1024, not " + std::to_string(value));
                              }
                          }),
                          "Price search: threads that evaluate the market's objective (same results; default 1)");
}

void ExtremalPricesExtendedSolver::set_options(const boost::program_options::variables_map &values) {
    ExtremalPricesSolver::set_options(values);
    threads_ = static_cast<unsigned>(values["threads"].as<std::int64_t>());
}

ExtremalPricesSolver::Solution ExtremalPricesSolver::solve(const parity::graph::Graph &graph) {
    const auto begin = std::chrono::steady_clock::now();
    Solution solution;
    const arena::ExplicitArena arena = arena::make_arena(graph);
    const int n = static_cast<int>(arena.num_vertices());
    const int level = variant_ == Variant::Original ? 0 : (variant_ == Variant::PaperOpt ? 1 : 2);
    const bool refined = level >= 1;
    const bool extended = level >= 2;
    Counters counters;
    if (n == 0) {
        record(solution, counters, level, begin);
        return solution;
    }
    Game whole;
    whole.priority = arena::vertex_labels(graph, [](const auto &props) { return props.priority; });
    whole.moves.resize(n);
    for (int v = 0; v < n; ++v) {
        whole.owner.push_back(arena.owner(v));
        whole.global.push_back(v);
        for (const auto u : arena.successors(v)) {
            whole.moves[v].push_back(static_cast<int>(u));
        }
    }
    const StoppingGame game = stopping_game(whole);
    ep::SumsCache cache; // shared by all the searches of this game
    const Setup setup{schedule_, refined, extended, threads_};

    std::array<arena::VertexSet, 2> won{arena.empty_set(), arena.empty_set()};
    std::vector<int> certified_move(n, -1); // refined: the winner's move from the first certificate deciding a vertex
    std::vector<bool> certified(n, false);  // refined: decided by a certificate
    std::vector<int> attractor_move(n, -1); // extended: the move by which an attractor took a vertex
    std::vector<int> greedy_move(n, -1);    // extended: a search's greedy move from its anchor, at its last point
    const auto decide = [&](int a, const Outcome &outcome, const Game &searched) {
        const int w = outcome.winner;
        if (outcome.certificate) {
            for (const int local : outcome.certificate->region) {
                const int v = searched.global[local];
                if (won[1 - w].contains(v)) {
                    throw std::runtime_error("extremal prices: a certificate contradicts an earlier decision (possible "
                                             "with a schedule smaller than the paper's)");
                }
                counters.certified_vertices += won[w].contains(v) ? 0 : 1;
                certified[v] = true;
                won[w].insert(v);
                if (whole.owner[v] == w && certified_move[v] < 0) {
                    certified_move[v] = searched.global[outcome.certificate->best[local]];
                }
            }
        } else if (extended && whole.owner[a] == w) { // the greedy move at the search's last point
            const int local = static_cast<int>(std::lower_bound(searched.global.begin(), searched.global.end(), a) -
                                               searched.global.begin());
            int best = -1;
            for (const int u : searched.moves[local]) {
                if (best < 0 || (w == 0 ? outcome.x[u] > outcome.x[best] : outcome.x[u] < outcome.x[best])) {
                    best = u;
                }
            }
            greedy_move[a] = searched.global[best];
        }
        won[w].insert(a);
        if (extended) {
            auto moves = arena.empty_edges();
            const auto before = won[w];
            won[w] = arena::compute_attractor(arena, won[w], w, arena.full_set(), &moves);
            moves.for_each([&](auto from, auto to) {
                if (!before.contains(from) && attractor_move[from] < 0) {
                    attractor_move[from] = static_cast<int>(to);
                }
            });
            for (int v = 0; v < n; ++v) {
                counters.attracted += won[w].contains(v) && !before.contains(v) ? 1 : 0;
            }
        } else {
            won[w] = arena::compute_attractor(arena, won[w], w, arena.full_set());
        }
    };
    const auto undecided = [&]() {
        std::vector<int> winner(n, -1);
        for (int v = 0; v < n; ++v) {
            winner[v] = won[0].contains(v) ? 0 : (won[1].contains(v) ? 1 : -1);
        }
        return winner;
    };

    if (extended) {
        // Search the undecided subgame, one bottom component at a time, from its least vertex.
        for (std::vector<int> vertices = next_component(whole, undecided()); !vertices.empty();
             vertices = next_component(whole, undecided())) {
            const Game searched = subgame(whole, vertices);
            ++counters.searches;
            decide(vertices.front(),
                   anchored(stopping_game(searched), searched.moves, 0, setup, cache, counters),
                   searched);
        }
    } else {
        // Decide the vertices in order; a vertex already attracted to a decided region of its winner needs no search.
        for (int a = 0; a < n; ++a) {
            if (won[0].contains(a) || won[1].contains(a)) {
                counters.attracted += certified[a] ? 0 : 1;
                continue;
            }
            ++counters.searches;
            decide(a, anchored(game, whole.moves, a, setup, cache, counters), whole);
        }
    }
    const std::vector<int> winner = undecided();

    // Certified moves, each from the first certificate deciding its vertex, win together from all certified vertices:
    // along a play the index of that certificate never increases, so the play ends as one of a single certificate.
    // Fixing them keeps every winning region, so the bisection of the other vertices stays valid; so does fixing an
    // attractor's move, into a vertex attracted earlier or the attractor's target.
    Moves moves = whole.moves;
    std::vector<int> strategy;
    const auto known = [&](int v) { return certified_move[v] >= 0 ? certified_move[v] : attractor_move[v]; };
    if (extended) { // first the moves known so far, with each search's greedy move from its anchor
        strategy.assign(n, -1);
        for (int v = 0; v < n; ++v) {
            if (whole.owner[v] == winner[v]) {
                strategy[v] = known(v) >= 0 ? known(v) : greedy_move[v];
            }
        }
        if (!check(arena, whole.priority, winner, strategy).empty()) {
            strategy.clear();
        }
    }
    if (strategy.empty()) {
        for (int v = 0; v < n; ++v) {
            if (winner[v] == whole.owner[v] && (certified_move[v] >= 0 || (extended && attractor_move[v] >= 0))) {
                moves[v] = {known(v)};
            }
        }
        strategy = bisect(whole, moves, winner, setup, cache, counters);
    }
    const std::string problem = check(arena, whole.priority, winner, strategy);
    if (!problem.empty()) {
        throw std::runtime_error("extremal prices: the answer does not check: " + problem);
    }

    for (int v = 0; v < n; ++v) {
        solution.set_winning_player(v, winner[v]);
        if (strategy[v] >= 0) {
            solution.set_strategy(v, strategy[v]);
        }
    }
    record(solution, counters, level, begin);
    return solution;
}

} // namespace extremal_prices
} // namespace ggg
