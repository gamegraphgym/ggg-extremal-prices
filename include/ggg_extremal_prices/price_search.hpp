#pragma once

#include <boost/multiprecision/cpp_int.hpp>
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <thread>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace ggg {
namespace extremal_prices {
namespace price_search {

/// Exact integers and rationals of the search.
using Integer = boost::multiprecision::cpp_int;
/// Exact rationals: prices, wealth and the market's objective.
using Rational = boost::multiprecision::cpp_rational;

/**
 * @brief The shape of the search tree of Theorem 2 (Secs. 6.2 and 6.4 of @cite OAI-LP-2026)
 *
 * The defaults are the paper's: depth the least odd D with (5/4)^D > 2N (`depth` 0), r = 2^19 + 1 probes at every
 * internal node, and r + 3072 ceil(log2(|E| + 1)) at the root. Only with them does the theorem guarantee its output;
 * they make the tree too large to complete (about 10^29 probes already for N = 1), so a caller that needs an answer
 * either stops the search early on its own certificate or passes smaller values and checks the result.
 */
struct Schedule {
    static constexpr std::size_t max_depth = 255; ///< Above the paper's depth for every N < 2^64 (at most 203).
    std::size_t depth = 0;                        ///< Leaf level D, odd and at most max_depth; 0 for the paper's depth.
    std::uint64_t probes = (1u << 19) + 1;        ///< Probes r at each internal node below the root, odd.
    std::uint64_t root_factor = 3072;             ///< The root makes r + root_factor ceil(log2(|E| + 1)) probes; even.
};

/**
 * @brief Refinements of the search that follow from the paper (docs/variants.md); all off is the paper's run
 *
 * - `early_leaves`: a node below the root returns the median of its history, as a leaf does, when every coordinate
 *   has enough ancestors on each side of that median for the counting of Lemma 6.1 (leaves) to apply already at its
 *   level. Such a node succeeds for every consistent hypothesis, so the guarantee is kept with fewer probes.
 * - `zero_start`: along the first descent (the first probe of each node on it: equal wealth, all ancestors 0) the
 *   market's minimizer is 0, and unique, so it is not computed. Same run.
 * - `sign_of`: only the sign of this coordinate of the output is needed. The root stops as soon as a strict majority
 *   of its children agree on it, which fixes the sign of their median; the other coordinates are then meaningless.
 * - `one_sign`: only hypotheses whose slots all have one sign and whose demands lie in [1, R] are needed. The pool
 *   then keeps the experts whose four slots and pivot share a sign, guessing in [0, R] (0 keeps the first descent's
 *   minimizer unique), and Lemma 6.1's counting starts from mass 1/N (such a hypothesis has at most N slots).
 *
 * Exact speed-ups that leave the run unchanged (same queries, same output); merge_slots and merge_pivots follow Oink's
 * implementation (docs/variants.md, E5-E7):
 * - `merge_slots`: options of an expert at the same slot differ only by their guess, and only the largest one can be
 *   maximal, so a group keeps one option per distinct slot, guessing the largest guess; a cell then stands for
 *   prod_s ((b_s - lo + 1)^m_s - (b_s - lo)^m_s) ordered guesses at each point b, for m_s repetitions of slot s.
 * - `merge_pivots`: a threshold expert depends on its pivot slot only through the prices of that slot at its level,
 *   so groups whose pivots have had equal prices at every proposal of that level so far have equal cells and wealth,
 *   and Phi evaluates one of them with their number as weight.
 * - `threads`: Phi and the refinement of cells, over groups in parallel (exact sums: the order does not matter).
 */
struct Refinements {
    bool early_leaves = false;
    bool zero_start = false;
    std::optional<std::size_t> sign_of;
    bool one_sign = false;
    bool merge_slots = false;
    bool merge_pivots = false;
    unsigned threads = 1;
};

/// Counters of one search.
struct Statistics {
    std::uint64_t probes = 0;         ///< Market proposals, one per probe.
    std::uint64_t queries = 0;        ///< Label vectors requested, one per probe.
    std::uint64_t lps = 0;            ///< Linear programs solved to compute the proposals.
    std::uint64_t lp_nanoseconds = 0; ///< Time spent in the linear programming backend (DualLp).
    std::uint64_t early_leaves = 0;   ///< Nodes that returned early (Refinements::early_leaves).
    bool majority_stop = false;       ///< Whether the root stopped at a majority before its last probe (sign_of).
};

/// The label oracle: one label (+1 or -1) per coordinate at the given prices, or std::nullopt to stop the search.
using Labels = std::function<std::optional<std::vector<int>>(const std::vector<Rational> &prices)>;

namespace detail {

constexpr int MaxVars = 5; ///< Four slot guesses and a pivot guess.
constexpr int Outside = 4; ///< Index of an expert's outside option.

inline Integer floor_of(const Rational &x) {
    const Integer n = boost::multiprecision::numerator(x);
    const Integer d = boost::multiprecision::denominator(x);
    Integer q = n / d;
    if (n % d != 0 && n < 0) {
        --q;
    }
    return q;
}

inline Integer ceil_of(const Rational &x) {
    const Rational minus = -x;
    return -floor_of(minus);
}

// ------------------------------------------------------------------ cells: difference-bound matrices

/// An upper bound, or none.
struct Bound {
    bool finite = false;
    Integer value;
};

/**
 * @brief A cell of experts: the integer points with bounds on variables x_1..x_k and on their differences
 *
 * Node 0 stands for the constant 0, and m[p][q] bounds x_p - x_q from above. Kept closed (Floyd-Warshall), so a
 * cell is empty exactly when some m[p][p] is negative.
 */
struct Dbm {
    int k = 0;
    std::array<std::array<Bound, MaxVars + 1>, MaxVars + 1> m;

    /// Closes the matrix; false if it is empty.
    bool close() {
        for (int r = 0; r <= k; ++r) {
            for (int p = 0; p <= k; ++p) {
                if (!m[p][r].finite) {
                    continue;
                }
                for (int q = 0; q <= k; ++q) {
                    if (!m[r][q].finite) {
                        continue;
                    }
                    Integer s = m[p][r].value + m[r][q].value;
                    if (!m[p][q].finite || s < m[p][q].value) {
                        m[p][q].finite = true;
                        m[p][q].value = std::move(s);
                    }
                }
            }
        }
        for (int p = 0; p <= k; ++p) {
            if (m[p][p].finite && m[p][p].value < 0) {
                return false;
            }
        }
        return true;
    }

    /// The cell with x_p - x_q <= c added, or std::nullopt if that empties it.
    std::optional<Dbm> constrained(int p, int q, const Integer &c) const {
        Dbm d = *this;
        if (!d.m[p][q].finite || c < d.m[p][q].value) {
            d.m[p][q].finite = true;
            d.m[p][q].value = c;
        }
        if (!d.close()) {
            return std::nullopt;
        }
        return d;
    }

    friend bool operator==(const Dbm &a, const Dbm &b) {
        if (a.k != b.k) {
            return false;
        }
        for (int p = 0; p <= a.k; ++p) {
            for (int q = 0; q <= a.k; ++q) {
                if (a.m[p][q].finite != b.m[p][q].finite || (a.m[p][q].finite && a.m[p][q].value != b.m[p][q].value)) {
                    return false;
                }
            }
        }
        return true;
    }

    static Dbm box(int k, const Integer &lo, const Integer &hi) {
        Dbm d;
        d.k = k;
        for (int p = 0; p <= k; ++p) {
            d.m[p][p].finite = true;
            d.m[p][p].value = 0;
        }
        for (int v = 1; v <= k; ++v) {
            d.m[v][0] = {true, hi};
            d.m[0][v] = {true, -lo};
        }
        d.close();
        return d;
    }
};

/// Hash of a cell, from the limbs of its bounds.
struct DbmHash {
    std::size_t operator()(const Dbm &d) const {
        std::size_t h = static_cast<std::size_t>(d.k);
        const auto mix = [&h](std::size_t x) { h ^= x + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2); };
        for (int p = 0; p <= d.k; ++p) {
            for (int q = 0; q <= d.k; ++q) {
                const Bound &b = d.m[p][q];
                mix(b.finite ? 1 : 0);
                if (b.finite) {
                    const auto &backend = b.value.backend();
                    mix(backend.sign() ? 1 : 0);
                    for (unsigned i = 0; i < backend.size(); ++i) {
                        mix(static_cast<std::size_t>(backend.limbs()[i]));
                    }
                }
            }
        }
        return h;
    }
};

// ------------------------------------------------------------------ sums over the cells

/// Exponents of a product of binomials C(x_1, e_1) ... C(x_k, e_k).
using Exponents = std::array<std::uint8_t, MaxVars>;
/**
 * @brief A polynomial in x_1..x_k in the binomial basis, with integer coefficients
 *
 * The basis C(x, p) = x (x - 1) ... (x - p + 1) / p! keeps the sums over integer cells in integer arithmetic: its
 * discrete antiderivative is sum_{t=L}^{U} C(t, p) = C(U + 1, p + 1) - C(L, p + 1), a shift is Vandermonde's identity
 * C(x + c, n) = sum_i C(c, i) C(x, n - i), and C(x, a) C(x, b) = sum_k (a + b - k)! / (k! (a - k)! (b - k)!)
 * C(x, a + b - k).
 */
using Polynomial = std::map<Exponents, Integer>;

inline void add_to(Polynomial &p, const Exponents &e, const Integer &c) {
    if (c == 0) {
        return;
    }
    Integer &t = p[e];
    t += c;
    if (t == 0) {
        p.erase(e);
    }
}

/// Degrees stay below this in every variable: each of the at most MaxVars eliminations adds one, the
/// antiderivative one more.
constexpr int MaxDegree = MaxVars + 3;

/// n! for n < 21, from a table.
inline std::uint64_t factorial(int n) {
    static constexpr std::array<std::uint64_t, 21> table = [] {
        std::array<std::uint64_t, 21> f{1};
        for (std::size_t i = 1; i < f.size(); ++i) {
            f[i] = f[i - 1] * i;
        }
        return f;
    }();
    return table[static_cast<std::size_t>(n)];
}

/// C(c, i) for an integer c of either sign: c (c - 1) ... (c - i + 1) / i!.
inline Integer binomial(const Integer &c, int i) {
    Integer num = 1;
    for (int j = 0; j < i; ++j) {
        num *= c - j;
    }
    return num / factorial(i);
}

/// C(x, a) C(x, b) as (degree, coefficient) pairs, for a, b < MaxDegree; computed once, read-only afterwards.
inline const std::vector<std::pair<int, Integer>> &binomial_product(int a, int b) {
    using Terms = std::vector<std::pair<int, Integer>>;
    static const std::array<std::array<Terms, MaxDegree>, MaxDegree> table = [] {
        std::array<std::array<Terms, MaxDegree>, MaxDegree> t;
        for (int x = 0; x < MaxDegree; ++x) {
            for (int y = 0; y < MaxDegree; ++y) {
                for (int k = 0; k <= std::min(x, y); ++k) {
                    t[x][y].emplace_back(x + y - k, Integer(factorial(x + y - k) /
                                                            (factorial(k) * factorial(x - k) * factorial(y - k))));
                }
            }
        }
        return t;
    }();
    assert(a < MaxDegree && b < MaxDegree);
    return table[a][b];
}

inline Polynomial multiply(const Polynomial &p, const Polynomial &q) {
    Polynomial r;
    for (const auto &[e1, c1] : p) {
        for (const auto &[e2, c2] : q) {
            // expand variable by variable
            std::vector<std::pair<Exponents, Integer>> partial{{Exponents{}, c1 * c2}};
            for (int v = 0; v < MaxVars; ++v) {
                if (e1[v] == 0 || e2[v] == 0) {
                    for (auto &[e, c] : partial) {
                        e[v] = static_cast<std::uint8_t>(e1[v] + e2[v]);
                    }
                    continue;
                }
                std::vector<std::pair<Exponents, Integer>> next;
                for (const auto &[e, c] : partial) {
                    for (const auto &[degree, coefficient] : binomial_product(e1[v], e2[v])) {
                        Exponents f = e;
                        f[v] = static_cast<std::uint8_t>(degree);
                        next.emplace_back(f, c * coefficient);
                    }
                }
                partial = std::move(next);
            }
            for (const auto &[e, c] : partial) {
                add_to(r, e, c);
            }
        }
    }
    return r;
}

/// C(x_var + c, n) as a polynomial (a constant if var is node 0).
inline Polynomial shifted_binomial(int var, const Integer &c, int n) {
    Polynomial p;
    if (var == 0) {
        add_to(p, Exponents{}, binomial(c, n));
        return p;
    }
    for (int i = 0; i <= n; ++i) {
        Exponents e{};
        e[var - 1] = static_cast<std::uint8_t>(n - i);
        add_to(p, e, binomial(c, i));
    }
    return p;
}

/**
 * @brief Sums of several polynomials over the integer points of a closed nonempty cell, restricted to `active`
 *
 * Eliminates the last active variable: its range runs from the largest lower bound to the smallest upper bound,
 * each a constant or another variable plus a constant; the cell is split by which bounds attain them (first in case
 * of ties, node 0 first) with lower <= upper, and the sum over the range uses the discrete antiderivative. A bound
 * that the box already implies (m[q][v] = m[q][0] + m[0][v]) never attains the extremum before node 0, so it does
 * not split the cell. Sec. 6.6 of @cite OAI-LP-2026.
 */
inline std::vector<Integer> sum_many(const Dbm &d, const std::vector<Polynomial> &polys, std::vector<int> active) {
    if (active.empty()) {
        std::vector<Integer> out;
        for (const auto &p : polys) {
            const auto it = p.find(Exponents{});
            out.push_back(it == p.end() ? Integer(0) : it->second);
        }
        return out;
    }
    const int v = active.back();
    active.pop_back();
    const auto implied = [&](int a, int b) {
        return d.m[a][0].finite && d.m[0][b].finite && d.m[a][b].value >= d.m[a][0].value + d.m[0][b].value;
    };
    std::vector<int> lowers{0}, uppers{0};
    for (const int q : active) {
        if (d.m[q][v].finite && !implied(q, v)) {
            lowers.push_back(q);
        }
        if (d.m[v][q].finite && !implied(v, q)) {
            uppers.push_back(q);
        }
    }
    std::vector<Integer> totals(polys.size());
    for (std::size_t ia = 0; ia < lowers.size(); ++ia) {
        const int a = lowers[ia];
        for (std::size_t ib = 0; ib < uppers.size(); ++ib) {
            const int b = uppers[ib];
            Dbm n = d;
            for (int q = 0; q <= n.k; ++q) {
                if (q != v) {
                    n.m[v][q].finite = false;
                    n.m[q][v].finite = false;
                }
            }
            bool ok = true;
            const auto add = [&](int p, int q, const Integer &c) {
                if (p == q) {
                    ok = ok && c >= 0;
                    return;
                }
                if (!n.m[p][q].finite || c < n.m[p][q].value) {
                    n.m[p][q].finite = true;
                    n.m[p][q].value = c;
                }
            };
            for (std::size_t ia2 = 0; ia2 < lowers.size(); ++ia2) {
                const int a2 = lowers[ia2];
                if (a2 != a) {
                    add(a2, a, d.m[a2][v].value - d.m[a][v].value - (ia2 < ia ? 1 : 0));
                }
            }
            for (std::size_t ib2 = 0; ib2 < uppers.size(); ++ib2) {
                const int b2 = uppers[ib2];
                if (b2 != b) {
                    add(b, b2, d.m[v][b2].value - d.m[v][b].value - (ib2 < ib ? 1 : 0));
                }
            }
            add(a, b, d.m[v][b].value + d.m[a][v].value);
            if (!ok || !n.close()) {
                continue;
            }
            // sum_{x_v = L}^{U} C(x_v, p) = C(U + 1, p + 1) - C(L, p + 1), U = x_b + m[v][b], L = x_a - m[a][v]
            std::map<int, Polynomial> antiderivative;
            std::vector<Polynomial> reduced;
            for (const auto &p : polys) {
                Polynomial r;
                for (const auto &[e, c] : p) {
                    const int power = e[v - 1];
                    auto it = antiderivative.find(power);
                    if (it == antiderivative.end()) {
                        Polynomial difference = shifted_binomial(b, d.m[v][b].value + 1, power + 1);
                        for (const auto &[f, coefficient] : shifted_binomial(a, -d.m[a][v].value, power + 1)) {
                            add_to(difference, f, -coefficient);
                        }
                        it = antiderivative.emplace(power, std::move(difference)).first;
                    }
                    Exponents rest = e;
                    rest[v - 1] = 0;
                    for (const auto &[f, coefficient] : multiply(Polynomial{{rest, c}}, it->second)) {
                        add_to(r, f, coefficient);
                    }
                }
                reduced.push_back(std::move(r));
            }
            const auto part = sum_many(n, reduced, active);
            for (std::size_t i = 0; i < totals.size(); ++i) {
                totals[i] += part[i];
            }
        }
    }
    return totals;
}

/// The number of integer points of a cell and the sums of each variable over them (both weighted, see Weights).
struct CellSums {
    Integer count;
    std::vector<Integer> sums; ///< sum of x_v for v = 1..k
};

/**
 * @brief Point weights of a cell: prod_v ((x_v - lo + 1)^m_v - (x_v - lo)^m_v), 1 when every m_v is 1
 *
 * A merged option stands for m_v options at one slot whose largest guess is x_v, each guessing in [lo, R]: there are
 * (x_v - lo + 1)^m_v - (x_v - lo)^m_v such ordered guesses. In the binomial basis, with y = x_v - lo,
 * (y + 1)^m - y^m = sum_{k=1}^{m} S(m, k) k! C(y, k - 1) (Stirling numbers of the second kind).
 */
struct Weights {
    std::array<std::uint8_t, MaxVars> repeats{1, 1, 1, 1, 1}; ///< m_v for v = 1..k
    Integer lo;                                               ///< lowest guess; 0 when every m_v is 1

    bool trivial() const {
        return std::all_of(repeats.begin(), repeats.end(), [](std::uint8_t m) { return m == 1; });
    }
    friend bool operator==(const Weights &a, const Weights &b) { return a.repeats == b.repeats && a.lo == b.lo; }

    /// The weight of variable v (1..k) as a polynomial.
    Polynomial of(int v) const {
        static constexpr std::array<std::array<int, 5>, 5> stirling{
            {{1, 0, 0, 0, 0}, {0, 1, 0, 0, 0}, {0, 1, 1, 0, 0}, {0, 1, 3, 1, 0}, {0, 1, 7, 6, 1}}};
        const int m = repeats[static_cast<std::size_t>(v - 1)];
        assert(m >= 1 && m <= 4);
        Polynomial p;
        for (int k = 1; k <= m; ++k) {
            for (const auto &[e, c] : shifted_binomial(v, -lo, k - 1)) {
                add_to(p, e, c * stirling[m][k] * static_cast<int>(factorial(k)));
            }
        }
        return p;
    }
};

/// Count and linear sums over a closed nonempty cell, by independent groups of variables (only non-redundant
/// difference bounds link variables), with closed forms for a lone unweighted variable.
inline CellSums cell_sums(const Dbm &d, const Weights &weights = {}) {
    const int k = d.k;
    std::vector<int> parent(k + 1);
    for (int i = 0; i <= k; ++i) {
        parent[i] = i;
    }
    const std::function<int(int)> find = [&](int x) { return parent[x] == x ? x : parent[x] = find(parent[x]); };
    for (int p = 1; p <= k; ++p) {
        for (int q = 1; q <= k; ++q) {
            if (p != q && d.m[p][q].finite &&
                !(d.m[p][0].finite && d.m[0][q].finite && d.m[p][q].value >= d.m[p][0].value + d.m[0][q].value)) {
                parent[find(p)] = find(q);
            }
        }
    }
    std::map<int, std::vector<int>> components;
    for (int v = 1; v <= k; ++v) {
        components[find(v)].push_back(v);
    }
    std::map<int, Integer> counts;
    std::vector<Integer> linear(k + 1);
    for (const auto &[root, vars] : components) {
        const bool weighted = std::any_of(vars.begin(), vars.end(),
                                          [&](int v) { return weights.repeats[static_cast<std::size_t>(v - 1)] > 1; });
        if (weighted) {
            Polynomial weight{{Exponents{}, Integer(1)}};
            for (const int v : vars) {
                weight = multiply(weight, weights.of(v));
            }
            std::vector<Polynomial> polys{weight};
            for (const int v : vars) {
                Exponents e{};
                e[v - 1] = 1;
                polys.push_back(multiply(weight, Polynomial{{e, Integer(1)}}));
            }
            const auto res = sum_many(d, polys, vars);
            counts[root] = res[0];
            for (std::size_t i = 0; i < vars.size(); ++i) {
                linear[vars[i]] = res[i + 1];
            }
        } else if (vars.size() == 1) {
            const int v = vars[0];
            const Integer lo = -d.m[0][v].value;
            const Integer hi = d.m[v][0].value;
            const Integer n = hi - lo + 1;
            counts[root] = n;
            linear[v] = (lo + hi) * n / 2;
        } else {
            std::vector<Polynomial> polys{Polynomial{{Exponents{}, Integer(1)}}};
            for (const int v : vars) {
                Exponents e{};
                e[v - 1] = 1;
                polys.push_back(Polynomial{{e, Integer(1)}}); // C(x_v, 1) = x_v
            }
            const auto res = sum_many(d, polys, vars);
            counts[root] = res[0];
            for (std::size_t i = 0; i < vars.size(); ++i) {
                linear[vars[i]] = res[i + 1];
            }
        }
    }
    CellSums out;
    out.count = 1;
    for (const auto &[root, c] : counts) {
        out.count *= c;
    }
    for (int v = 1; v <= k; ++v) {
        Integer other = 1;
        for (const auto &[root, c] : counts) {
            if (root != find(v)) {
                other *= c;
            }
        }
        out.sums.push_back(linear[v] * other);
    }
    return out;
}

// ------------------------------------------------------------------ exact linear programming

/**
 * @brief Minimise c.x subject to A x <= b and x >= 0, for c >= 0, through the dual, with rows added one at a time
 *
 * The dual, max -b.u subject to -A^T u <= c and u >= 0, has one constraint per primal variable, so its tableau has
 * n + 1 rows however many primal rows there are, and its origin is feasible since c >= 0. A new primal row is a new
 * dual column, priced from the current basis, which stays feasible: the next solve continues from it. Bland's rule;
 * the primal optimum is the vector of the reduced costs of the dual slacks.
 */
class DualLp {
  public:
    explicit DualLp(const std::vector<Rational> &c) : n_(c.size()), T_(c.size() + 1), rhs_(c), basis_(c.size()) {
        for (std::size_t i = 0; i < n_; ++i) {
            assert(c[i] >= 0);
            for (std::size_t j = 0; j < n_; ++j) {
                T_[i].emplace_back(i == j ? 1 : 0);
            }
            T_[n_].emplace_back(0);
            basis_[i] = i;
        }
    }

    /// Adds the primal row a.x <= b.
    void add_row(const std::vector<Rational> &a, const Rational &b) {
        // dual column -a with cost b, in the current basis: B^-1 (-a) from the slack columns, b + obj_slacks.(-a)
        for (std::size_t i = 0; i <= n_; ++i) {
            Rational entry = i == n_ ? b : Rational(0);
            for (std::size_t j = 0; j < n_; ++j) {
                if (a[j] != 0 && T_[i][j] != 0) {
                    entry -= T_[i][j] * a[j];
                }
            }
            T_[i].push_back(std::move(entry));
        }
    }

    /// The optimum, or std::nullopt if the primal is infeasible (the dual unbounded).
    std::optional<std::vector<Rational>> solve() {
        const std::size_t cols = T_[n_].size();
        while (true) {
            std::size_t col = cols;
            for (std::size_t j = 0; j < cols; ++j) {
                if (T_[n_][j] < 0) {
                    col = j;
                    break;
                }
            }
            if (col == cols) {
                break;
            }
            std::size_t r = n_;
            Rational best;
            for (std::size_t i = 0; i < n_; ++i) {
                if (T_[i][col] > 0) {
                    Rational ratio = rhs_[i] / T_[i][col];
                    if (r == n_ || ratio < best || (ratio == best && basis_[i] < basis_[r])) {
                        best = std::move(ratio);
                        r = i;
                    }
                }
            }
            if (r == n_) {
                return std::nullopt;
            }
            pivot(r, col);
        }
        return std::vector<Rational>(T_[n_].begin(), T_[n_].begin() + static_cast<std::ptrdiff_t>(n_));
    }

  private:
    std::size_t n_;
    std::vector<std::vector<Rational>> T_; ///< rows 0..n-1: constraints, row n: reduced costs (minimise b.u)
    std::vector<Rational> rhs_;
    std::vector<std::size_t> basis_;

    void pivot(std::size_t r, std::size_t col) {
        const Rational piv = T_[r][col];
        if (piv != 1) {
            for (auto &v : T_[r]) {
                if (v != 0) {
                    v /= piv;
                }
            }
            rhs_[r] /= piv;
        }
        for (std::size_t i = 0; i <= n_; ++i) {
            if (i == r || T_[i][col] == 0) {
                continue;
            }
            const Rational f = T_[i][col];
            for (std::size_t j = 0; j < T_[r].size(); ++j) {
                if (T_[r][j] != 0) {
                    T_[i][j] -= f * T_[r][j];
                }
            }
            if (i < n_) {
                rhs_[i] -= f * rhs_[r];
            }
        }
        basis_[r] = col;
    }
};

// ------------------------------------------------------------------ the pool of experts

inline int coordinate(int slot) { return slot / 2; }
inline int sign_of(int slot) { return slot % 2 == 0 ? 1 : -1; }
inline Rational slot_price(const std::vector<Rational> &y, int slot) {
    return sign_of(slot) == 1 ? y[coordinate(slot)] : Rational(-y[coordinate(slot)]);
}

/// A comparison of x_p - x_q (x_0 = 0), an integer, with a rational constant c, by its integer thresholds.
struct Comparison {
    int p, q;
    Integer below;                ///< the largest integer < c
    Integer above;                ///< the smallest integer > c
    std::optional<Integer> equal; ///< c, if it is an integer

    Comparison(int p_, int q_, const Rational &c) : p(p_), q(q_), below(ceil_of(c) - 1), above(floor_of(c) + 1) {
        if (boost::multiprecision::denominator(c) == 1) {
            equal = Integer(boost::multiprecision::numerator(c));
        }
    }
};

/// '<', '=' or '>' if the cell decides the comparison, 0 otherwise.
inline char decide(const Dbm &d, const Comparison &cmp) {
    const Bound &ub = d.m[cmp.p][cmp.q];
    const Bound &nlb = d.m[cmp.q][cmp.p]; // -lower bound
    if (ub.finite && ub.value <= cmp.below) {
        return '<';
    }
    if (nlb.finite && -nlb.value >= cmp.above) {
        return '>';
    }
    if (cmp.equal && ub.finite && nlb.finite && ub.value == *cmp.equal && -nlb.value == *cmp.equal) {
        return '=';
    }
    return 0;
}

inline std::vector<Dbm> split(const Dbm &d, const Comparison &cmp) {
    std::vector<Dbm> out;
    if (auto lt = d.constrained(cmp.p, cmp.q, cmp.below)) {
        out.push_back(std::move(*lt));
    }
    if (cmp.equal) {
        if (auto le = d.constrained(cmp.p, cmp.q, *cmp.equal)) {
            if (auto eq = le->constrained(cmp.q, cmp.p, -*cmp.equal)) {
                out.push_back(std::move(*eq));
            }
        }
    }
    if (auto gt = d.constrained(cmp.q, cmp.p, -cmp.above)) {
        out.push_back(std::move(*gt));
    }
    return out;
}

/// The comparisons of a group at given prices: each option against the outside option, then the pairs (i, j),
/// i < j, in order.
struct Comparisons {
    int options = 4;
    std::vector<Comparison> list;

    /// Index in `list` of the comparison of options i < j (j may be Outside).
    std::size_t index(int i, int j) const {
        if (j == Outside) {
            return static_cast<std::size_t>(i);
        }
        return static_cast<std::size_t>(options + i * (2 * options - i - 1) / 2 + (j - i - 1));
    }
};

/**
 * @brief An expert group: a sorted tuple of four slots and a threshold description (zero, or a level and a pivot)
 *
 * Its options are the four slots; with Refinements::merge_slots, one option per distinct slot, which stands for the
 * `repeats` slots of the tuple equal to it and guesses their largest guess (Weights). Variables 1..options are the
 * options' guesses, variable options + 1 the pivot's.
 */
struct Group {
    std::array<int, 4> slots{}; ///< the options' slots, the first `options` of them
    int options = 4;
    bool thresholded = false;
    std::size_t level = 0; ///< level j of the pivot proposal
    int pivot = 0;         ///< pivot slot
    int k = 4;             ///< number of guesses: one per option, and the pivot's if thresholded
    Weights weights;       ///< point weights of the cells: merged repetitions of slots

    bool bids(std::size_t node_level) const { return !thresholded || level < node_level; }

    /// Comparisons that decide the maximizing options at prices y.
    Comparisons comparisons(const std::vector<Rational> &y, const std::vector<std::vector<Rational>> &history) const {
        Comparisons out{options, {}};
        for (int i = 0; i < options; ++i) {
            if (thresholded) {
                out.list.emplace_back(i + 1, options + 1,
                                      slot_price(y, slots[i]) - slot_price(history[level], pivot));
            } else {
                out.list.emplace_back(i + 1, 0, slot_price(y, slots[i]));
            }
        }
        for (int i = 0; i < options; ++i) {
            for (int j = i + 1; j < options; ++j) {
                out.list.emplace_back(i + 1, j + 1, slot_price(y, slots[i]) - slot_price(y, slots[j]));
            }
        }
        return out;
    }
};

/// u_i compared with u_j for options i, j or Outside (utility 0): '<', '=', '>' if the cell decides it, else 0.
inline char compare(const Dbm &d, const Comparisons &comps, int i, int j) {
    const auto flip = [](char c) { return c == '<' ? '>' : (c == '>' ? '<' : c); };
    if (i == j) {
        return '=';
    }
    if (i == Outside || (j != Outside && j < i)) {
        return flip(decide(d, comps.list[comps.index(j, i)]));
    }
    return decide(d, comps.list[comps.index(i, j)]);
}

/**
 * @brief Splits a cell until its experts share their set of maximizing options, and returns the parts with that set
 *
 * Wealth depends only on each expert's maximizing options at each proposal, so this is all the refinement the market
 * needs: the parts are unions of the cells that deciding every comparison would give (Sec. 6.6 refines on all of them),
 * with the same maximizing options throughout. An option beaten strictly by another can never be maximal; once the
 * comparisons among the remaining ones are decided, the maximal options are those at least as good as all of them.
 * The cell's closure carries the transitivity between decided comparisons.
 */
inline std::vector<std::pair<Dbm, std::vector<int>>> refine_maximizing(const Dbm &d, const Comparisons &comps) {
    std::array<int, Outside + 1> ids{}; // the options, then Outside
    const int n = comps.options + 1;
    for (int i = 0; i < comps.options; ++i) {
        ids[i] = i;
    }
    ids[comps.options] = Outside;
    std::vector<std::pair<Dbm, std::vector<int>>> done;
    std::vector<Dbm> todo{d};
    while (!todo.empty()) {
        Dbm a = std::move(todo.back());
        todo.pop_back();
        std::array<bool, Outside + 1> live{};
        for (int ie = 0; ie < n; ++ie) {
            const int e = ids[ie];
            live[e] = true;
            for (int jf = 0; jf < n && live[e]; ++jf) {
                if (compare(a, comps, ids[jf], e) == '>') {
                    live[e] = false;
                }
            }
        }
        std::optional<std::size_t> open;
        for (int ii = 0; ii < n && !open; ++ii) {
            for (int jj = ii + 1; jj < n && !open; ++jj) {
                const int i = ids[ii], j = ids[jj];
                if (live[i] && live[j] && compare(a, comps, i, j) == 0) {
                    open = comps.index(i, j);
                }
            }
        }
        if (open) {
            for (auto &part : split(a, comps.list[*open])) {
                todo.push_back(std::move(part));
            }
            continue;
        }
        std::vector<int> best;
        for (int ie = 0; ie < n; ++ie) {
            const int e = ids[ie];
            bool maximal = live[e];
            for (int jf = 0; jf < n && maximal; ++jf) {
                if (live[ids[jf]] && compare(a, comps, e, ids[jf]) == '<') {
                    maximal = false;
                }
            }
            if (maximal) {
                best.push_back(e);
            }
        }
        done.emplace_back(std::move(a), std::move(best));
    }
    return done;
}

/// A dyadic rational num / 2^exp. Wealth stays dyadic (the rates are 2^-14 and (16 +- 1)/16), so it needs no gcd.
struct Dyadic {
    Integer num;
    std::uint64_t exp = 0;

    Dyadic() = default;
    Dyadic(Integer n, std::uint64_t e) : num(std::move(n)), exp(e) { normalize(); }

    void normalize() {
        if (num == 0) {
            exp = 0;
            return;
        }
        const std::uint64_t z = std::min<std::uint64_t>(boost::multiprecision::lsb(num < 0 ? Integer(-num) : num), exp);
        if (z > 0) {
            num >>= z;
            exp -= z;
        }
    }

    friend Dyadic operator*(const Dyadic &a, const Dyadic &b) { return Dyadic(a.num * b.num, a.exp + b.exp); }
    friend Dyadic operator*(const Dyadic &a, const Integer &b) { return Dyadic(a.num * b, a.exp); }
    friend Dyadic operator+(const Dyadic &a, const Dyadic &b) {
        if (a.exp >= b.exp) {
            return Dyadic(a.num + (b.num << (a.exp - b.exp)), a.exp);
        }
        return Dyadic((a.num << (b.exp - a.exp)) + b.num, b.exp);
    }
    Rational rational() const { return Rational(num, Integer(1) << exp); }
};

/// Count and linear sums of cells, which depend on the cell and its weights alone, so one cache can serve successive
/// searches. Safe to share between threads.
class SumsCache {
  public:
    /// The sums of a cell, computed once while the cache holds it.
    std::shared_ptr<const CellSums> get(const Dbm &d, const Weights &weights) {
        {
            const std::lock_guard<std::mutex> lock(mutex_);
            if (const auto found = find(d, weights)) {
                return found;
            }
        }
        auto sums = std::make_shared<const CellSums>(cell_sums(d, weights));
        const std::lock_guard<std::mutex> lock(mutex_);
        if (const auto found = find(d, weights)) { // computed meanwhile by another thread: the same sums
            return found;
        }
        if (size_ >= Capacity) { // about 2 KB per cell: start over rather than grow without bound
            map_.clear();
            size_ = 0;
        }
        map_[d].emplace_back(weights, sums);
        ++size_;
        return sums;
    }

  private:
    static constexpr std::size_t Capacity = 1u << 16;
    std::mutex mutex_;
    std::size_t size_ = 0;
    std::unordered_map<Dbm, std::vector<std::pair<Weights, std::shared_ptr<const CellSums>>>, DbmHash> map_;

    std::shared_ptr<const CellSums> find(const Dbm &d, const Weights &weights) const {
        const auto it = map_.find(d);
        if (it != map_.end()) {
            for (const auto &[w, sums] : it->second) {
                if (w == weights) {
                    return sums;
                }
            }
        }
        return nullptr;
    }
};

/// A cell of a group: its experts share all option comparisons so far, hence wealth.
struct Cell {
    Dbm dbm;
    Integer mult;                         ///< ordered experts per unit of weight (Weights) at each integer point
    std::vector<Dyadic> wealth;           ///< per ordered expert, for each level on the current path
    std::vector<std::vector<int>> amax;   ///< maximizing options at each level's proposal
    std::shared_ptr<const CellSums> sums; ///< count and linear sums of the cell, once computed
};

/// The implicit pool of experts of Sec. 6.3, by groups and cells.
class Pool {
  public:
    /// All experts, or (one_sign) those whose slots and pivot share a sign, guessing in [0, R]; the other
    /// refinements that concern the pool are merge_slots, merge_pivots and threads.
    Pool(std::size_t N, const Integer &R, std::size_t D, SumsCache &cache, const Refinements &refinements = {})
        : N_(N), R_(R), D_(D), cache_(cache), merge_pivots_(refinements.merge_pivots),
          threads_(std::max(1u, refinements.threads)), pivot_label_(D, std::vector<std::size_t>(2 * N)),
          runs_(D) {
        std::vector<std::vector<int>> classes; // slots that may share a group
        if (refinements.one_sign) {
            for (int parity = 0; parity < 2; ++parity) {
                classes.emplace_back();
                for (int i = 0; i < static_cast<int>(N); ++i) {
                    classes.back().push_back(2 * i + parity);
                }
            }
        } else {
            classes.emplace_back();
            for (int s = 0; s < static_cast<int>(2 * N); ++s) {
                classes.back().push_back(s);
            }
        }
        const Integer lo = refinements.one_sign ? Integer(0) : Integer(-R);
        for (const auto &slots : classes) {
            const std::size_t S = slots.size();
            for (std::size_t a = 0; a < S; ++a) {
                for (std::size_t b = a; b < S; ++b) {
                    for (std::size_t c = b; c < S; ++c) {
                        for (std::size_t d = c; d < S; ++d) {
                            const std::array<int, 4> tuple{slots[a], slots[b], slots[c], slots[d]};
                            add_group(tuple, false, 0, 0, lo, refinements.merge_slots);
                            for (std::size_t j = 0; j < D; ++j) {
                                const std::size_t first = groups.size();
                                for (const int p : slots) {
                                    add_group(tuple, true, j, p, lo, refinements.merge_slots);
                                }
                                runs_[j].emplace_back(first, groups.size());
                            }
                        }
                    }
                }
            }
        }
        copies_.assign(groups.size(), 1);
        for (std::size_t j = 0; j < D && merge_pivots_; ++j) {
            classify(j);
        }
    }

    std::vector<Group> groups;
    std::vector<std::vector<Cell>> cells; // per group

    /// Count and linear sums of a permanent cell of group g, kept with it.
    std::shared_ptr<const CellSums> sums_of(Cell &cell, std::size_t g) {
        if (!cell.sums) {
            cell.sums = cache_.get(cell.dbm, groups[g].weights);
        }
        return cell.sums;
    }

    /// Count and linear sums of a temporary cell of group g: splitting at different test prices often gives the same
    /// integer cells, and the cells of the permanent refinement are among them.
    std::shared_ptr<const CellSums> sums_of(const Dbm &d, std::size_t g) { return cache_.get(d, groups[g].weights); }

    /// The number of ordered experts in the pool.
    Rational count_experts() {
        Rational total = 0;
        for (std::size_t g = 0; g < groups.size(); ++g) {
            for (auto &cell : cells[g]) {
                total += Rational(cell.mult) * sums_of(cell, g)->count;
            }
        }
        return total;
    }

    /// Records the proposal y of a node at `level`: with merge_pivots, pivots at that level stay in one class while
    /// their prices have been equal at every proposal of the level.
    void observe(std::size_t level, const std::vector<Rational> &y) {
        if (!merge_pivots_ || level >= D_) {
            return;
        }
        auto &label = pivot_label_[level];
        std::map<std::pair<std::size_t, Rational>, std::size_t> next;
        for (std::size_t s = 0; s < label.size(); ++s) {
            label[s] = next.emplace(std::make_pair(label[s], slot_price(y, static_cast<int>(s))), next.size())
                           .first->second;
        }
        classify(level);
    }

    /// Phi at y with the wealth of `level`, and an affine minorant alpha + beta.y tight at y.
    Rational phi_cut(const std::vector<Rational> &y, const std::vector<std::vector<Rational>> &history,
                     std::size_t level, Rational &alpha, std::vector<Rational> &beta) {
        // Dyadic accumulation per cell; the rational pivot prices enter once per group.
        struct Partial {
            Dyadic guesses;            // sum of w (sum of the best guess, minus the pivot guess)
            std::vector<Dyadic> slope; // per coordinate: sum of w count sign
            Rational pivot_terms = 0;  // sum over groups of (sum of w count) times the pivot price
        };
        std::vector<Partial> partial(threads_, Partial{Dyadic(), std::vector<Dyadic>(N_), 0});
        for_groups([&](std::size_t g, unsigned thread) {
            const Group &group = groups[g];
            if (!group.bids(level) || copies_[g] == 0) {
                return;
            }
            Partial &acc = partial[thread];
            const auto comps = group.comparisons(y, history);
            Dyadic pivot_weight;
            const auto add = [&](const Dyadic &w, const CellSums &s, int best) {
                const int slot = group.slots[best];
                Integer guess_sum = s.sums[best];
                if (group.thresholded) {
                    guess_sum -= s.sums[group.options];
                    pivot_weight = pivot_weight + w * s.count;
                }
                acc.guesses = acc.guesses + w * guess_sum;
                const Dyadic m = w * s.count;
                auto &slope = acc.slope[coordinate(slot)];
                slope = sign_of(slot) == 1 ? slope + m : slope + Dyadic(-m.num, m.exp);
            };
            const Integer copies = copies_[g];
            for (auto &cell : cells[g]) {
                const Dyadic w = cell.wealth[level] * Integer(cell.mult * copies);
                const auto parts = refine_maximizing(cell.dbm, comps);
                for (const auto &[d, best] : parts) {
                    if (best.front() != Outside) {
                        add(w, parts.size() == 1 ? *sums_of(cell, g) : *sums_of(d, g), best.front());
                    }
                }
            }
            if (group.thresholded && pivot_weight.num != 0) {
                acc.pivot_terms += pivot_weight.rational() * slot_price(history[group.level], group.pivot);
            }
        });
        Dyadic guesses;
        std::vector<Dyadic> slope(N_);
        Rational pivot_terms = 0;
        for (const auto &acc : partial) {
            guesses = guesses + acc.guesses;
            for (std::size_t i = 0; i < N_; ++i) {
                slope[i] = slope[i] + acc.slope[i];
            }
            pivot_terms += acc.pivot_terms;
        }
        alpha = guesses.rational() + pivot_terms;
        beta.assign(N_, Rational(0));
        Rational phi = alpha;
        for (std::size_t i = 0; i < N_; ++i) {
            beta[i] = -slope[i].rational();
            phi += beta[i] * y[i];
        }
        return phi;
    }

    /// Permanent refinement at the proposal y, recording each cell's maximizing options at `level`.
    void refine_at(const std::vector<Rational> &y, const std::vector<std::vector<Rational>> &history,
                   std::size_t level) {
        for_groups([&](std::size_t g, unsigned) {
            const Group &group = groups[g];
            if (!group.bids(level)) {
                for (auto &cell : cells[g]) {
                    cell.amax[level] = {Outside};
                }
                return;
            }
            const auto comps = group.comparisons(y, history);
            std::vector<Cell> refined;
            for (auto &cell : cells[g]) {
                auto parts = refine_maximizing(cell.dbm, comps);
                if (parts.size() == 1) {
                    cell.amax[level] = std::move(parts.front().second);
                    refined.push_back(std::move(cell));
                    continue;
                }
                for (auto &[d, best] : parts) {
                    Cell sub{std::move(d), cell.mult, cell.wealth, cell.amax, nullptr};
                    sub.amax[level] = std::move(best);
                    refined.push_back(std::move(sub));
                }
            }
            cells[g] = std::move(refined);
        });
    }

    std::size_t N() const { return N_; }
    const Integer &R() const { return R_; }
    std::size_t D() const { return D_; }

  private:
    std::size_t N_;
    Integer R_;
    std::size_t D_;
    SumsCache &cache_;
    bool merge_pivots_;
    unsigned threads_;
    std::vector<std::vector<std::size_t>> pivot_label_;                  ///< per level and slot: class of its prices at that level
    std::vector<std::vector<std::pair<std::size_t, std::size_t>>> runs_; ///< per level: groups [first, last) that
                                                                         ///< differ only by their pivot
    std::vector<std::size_t> copies_;                                    ///< per group: groups it stands for in Phi (0 if another stands for it)

    /// Calls f(g, thread) for every group g, on `threads_` threads (thread 0 is the caller's).
    template <class F>
    void for_groups(F &&f) {
        if (threads_ == 1) {
            for (std::size_t g = 0; g < groups.size(); ++g) {
                f(g, 0u);
            }
            return;
        }
        std::atomic<std::size_t> next{0};
        std::exception_ptr error;
        std::mutex error_mutex;
        const auto work = [&](unsigned thread) {
            try {
                for (std::size_t g = next++; g < groups.size(); g = next++) {
                    f(g, thread);
                }
            } catch (...) {
                const std::lock_guard<std::mutex> lock(error_mutex);
                if (!error) {
                    error = std::current_exception();
                }
                next = groups.size();
            }
        };
        std::vector<std::thread> workers;
        for (unsigned t = 1; t < threads_; ++t) {
            workers.emplace_back(work, t);
        }
        work(0);
        for (auto &w : workers) {
            w.join();
        }
        if (error) {
            std::rethrow_exception(error);
        }
    }

    /// The first group of each pivot class at `level` stands for the whole class.
    void classify(std::size_t level) {
        const auto &label = pivot_label_[level];
        for (const auto &[first, last] : runs_[level]) {
            for (std::size_t g = first; g < last; ++g) {
                copies_[g] = 0;
            }
            for (std::size_t g = first; g < last; ++g) {
                std::size_t rep = first;
                while (label[static_cast<std::size_t>(groups[rep].pivot)] !=
                       label[static_cast<std::size_t>(groups[g].pivot)]) {
                    ++rep;
                }
                ++copies_[rep];
            }
        }
    }

    void add_group(const std::array<int, 4> &tuple, bool thresholded, std::size_t level, int pivot, const Integer &lo,
                   bool merge_slots) {
        Group group;
        group.thresholded = thresholded;
        group.level = level;
        group.pivot = pivot;
        std::vector<Cell> group_cells;
        if (merge_slots) {
            // One option per distinct slot, guessing the largest guess of its repetitions; 4!/prod(m!) orderings of
            // the slots, and the guesses below the largest one in the weights.
            Integer mult = 24;
            group.options = 0;
            for (int q = 0; q < 4;) {
                int m = 0;
                while (q + m < 4 && tuple[q + m] == tuple[q]) {
                    ++m;
                }
                group.slots[group.options] = tuple[q];
                group.weights.repeats[group.options] = static_cast<std::uint8_t>(m);
                mult /= factorial(m);
                ++group.options;
                q += m;
            }
            group.weights.lo = group.weights.trivial() ? Integer(0) : lo;
            group.k = group.options + (thresholded ? 1 : 0);
            Cell cell{Dbm::box(group.k, lo, R_), mult, std::vector<Dyadic>(D_ + 1),
                      std::vector<std::vector<int>>(D_ + 1), nullptr};
            cell.wealth[0] = Dyadic(1, 0);
            group_cells.push_back(std::move(cell));
        } else {
            group.slots = tuple;
            group.k = thresholded ? 5 : 4;
            // Guesses are nondecreasing within runs of equal slots; the equality pattern fixes the multiplicity
            // 4!/prod(m!) over blocks of identical (slot, guess) options.
            std::vector<int> pairs;
            for (int q = 0; q < 3; ++q) {
                if (tuple[q] == tuple[q + 1]) {
                    pairs.push_back(q);
                }
            }
            for (unsigned pattern = 0; pattern < (1u << pairs.size()); ++pattern) {
                std::optional<Dbm> d = Dbm::box(group.k, lo, R_);
                std::array<bool, 3> equal{};
                for (std::size_t i = 0; i < pairs.size() && d; ++i) {
                    const int q = pairs[i];
                    equal[q] = (pattern >> i) & 1u;
                    d = d->constrained(q + 1, q + 2, equal[q] ? 0 : -1);
                    if (d && equal[q]) {
                        d = d->constrained(q + 2, q + 1, 0);
                    }
                }
                if (!d) {
                    continue;
                }
                Integer mult = 24;
                int size = 1;
                for (int q = 0; q < 3; ++q) {
                    if (equal[q]) {
                        ++size;
                    } else {
                        mult /= factorial(size);
                        size = 1;
                    }
                }
                mult /= factorial(size);
                Cell cell{std::move(*d), mult, std::vector<Dyadic>(D_ + 1), std::vector<std::vector<int>>(D_ + 1),
                          nullptr};
                cell.wealth[0] = Dyadic(1, 0);
                group_cells.push_back(std::move(cell));
            }
        }
        groups.push_back(std::move(group));
        cells.push_back(std::move(group_cells));
    }
};

/// The lexicographically first minimizer of Phi (height first, then y_1, ..., y_N), exactly: cutting planes over
/// exact linear programs (DualLp, the backend, timed in `stats`), in a box that grows until the minimizer lies
/// strictly inside it.
inline std::vector<Rational> market(Pool &pool, const std::vector<std::vector<Rational>> &history, std::size_t level,
                                    const std::optional<std::vector<Rational>> &start, Statistics &stats) {
    const std::size_t N = pool.N();
    Rational B = Rational(4 * Integer(pool.D() + 2) * Integer(N + 1) * (pool.R() + 1));
    // Runs f on the linear programming backend, adding its time to the statistics.
    const auto backend = [&stats](auto &&f) {
        const auto begin = std::chrono::steady_clock::now();
        auto result = f();
        stats.lp_nanoseconds += static_cast<std::uint64_t>(
            std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - begin).count());
        return result;
    };
    while (true) {
        std::vector<std::pair<Rational, std::vector<Rational>>> cuts;
        if (start) { // a cut where the previous probe's minimizer was: a valid minorant, usually close to the new one
            Rational alpha;
            std::vector<Rational> beta;
            pool.phi_cut(*start, history, level, alpha, beta);
            cuts.emplace_back(std::move(alpha), std::move(beta));
        }
        // variables y'_i = y_i + B >= 0 and the height h >= 0; a cut alpha + beta.y <= h is the row (beta, -1)
        const auto cut_row = [&](const std::pair<Rational, std::vector<Rational>> &cut) {
            std::vector<Rational> row = cut.second;
            row.push_back(-1);
            Rational sum = 0;
            for (const auto &v : cut.second) {
                sum += v;
            }
            return std::make_pair(std::move(row), Rational(-cut.first + B * sum));
        };
        // Minimise the objective over the cuts, the box y' <= 2B and the extra rows; each violated cut is added to
        // the same program, which continues from its last basis.
        const auto converge = [&](const std::vector<Rational> &objective,
                                  const std::vector<std::pair<std::vector<Rational>, Rational>> &extra,
                                  const std::optional<Rational> &cap) {
            DualLp lp = backend([&] {
                DualLp built(objective);
                for (const auto &cut : cuts) {
                    const auto [row, rhs] = cut_row(cut);
                    built.add_row(row, rhs);
                }
                for (std::size_t i = 0; i < N; ++i) {
                    std::vector<Rational> row(N + 1);
                    row[i] = 1;
                    built.add_row(row, 2 * B);
                }
                for (const auto &[row, rhs] : extra) {
                    built.add_row(row, rhs);
                }
                return built;
            });
            while (true) {
                ++stats.lps;
                const auto xs = backend([&] { return lp.solve(); });
                if (!xs) {
                    throw std::logic_error("extremal prices: the market LP is not solvable");
                }
                std::vector<Rational> y(N);
                for (std::size_t i = 0; i < N; ++i) {
                    y[i] = (*xs)[i] - B;
                }
                Rational alpha;
                std::vector<Rational> beta;
                const Rational phi = pool.phi_cut(y, history, level, alpha, beta);
                if (phi <= (cap ? *cap : (*xs)[N])) {
                    return std::make_pair(y, phi);
                }
                cuts.emplace_back(std::move(alpha), std::move(beta));
                backend([&] {
                    const auto [row, rhs] = cut_row(cuts.back());
                    lp.add_row(row, rhs);
                    return 0;
                });
            }
        };
        std::vector<Rational> height(N + 1);
        height[N] = 1;
        const Rational hstar = converge(height, {}, std::nullopt).second;
        std::vector<std::pair<std::size_t, Rational>> fixed;
        std::vector<Rational> y;
        for (std::size_t i = 0; i < N; ++i) {
            std::vector<Rational> objective(N + 1);
            objective[i] = 1;
            std::vector<std::pair<std::vector<Rational>, Rational>> extra{{height, hstar}};
            for (const auto &[j, v] : fixed) {
                std::vector<Rational> row(N + 1);
                row[j] = 1;
                extra.emplace_back(row, v + B);
                for (auto &e : row) {
                    e = -e;
                }
                extra.emplace_back(row, -(v + B));
            }
            y = converge(objective, extra, hstar).first;
            fixed.emplace_back(i, y[i]);
        }
        bool inside = true;
        for (const auto &v : y) {
            inside = inside && boost::multiprecision::abs(v) < B;
        }
        if (inside) {
            return y;
        }
        B *= 4;
    }
}

inline std::vector<Rational> median(const std::vector<std::vector<Rational>> &vectors) {
    std::vector<Rational> out(vectors.front().size());
    std::vector<Rational> column(vectors.size());
    for (std::size_t i = 0; i < out.size(); ++i) {
        for (std::size_t t = 0; t < vectors.size(); ++t) {
            column[t] = vectors[t][i];
        }
        std::nth_element(column.begin(), column.begin() + static_cast<std::ptrdiff_t>(column.size() / 2), column.end());
        out[i] = column[column.size() / 2];
    }
    return out;
}

/// Thrown through the recursion when the label oracle stops the search.
struct Stopped {};

/// The paper's depth: the least odd D with (5/4)^D > 2N.
inline std::size_t paper_depth(std::size_t N) {
    std::size_t D = 1;
    Integer five = 5, four = 4;
    while (!(five > Integer(2 * N) * four)) {
        five *= 25;
        four *= 16;
        D += 2;
    }
    return D;
}

/// The number |E| of ordered experts: (2N)^4 (2R+1)^4 (1 + D 2N (2R+1)); with one_sign 2 N^4 (R+1)^4 (1 + D N (R+1)).
inline Integer ordered_experts(std::size_t N, const Integer &R, std::size_t D, bool one_sign = false) {
    const Integer S = one_sign ? Integer(N) : Integer(2 * N);
    const Integer G = one_sign ? Integer(R + 1) : Integer(2 * R + 1);
    return Integer(one_sign ? 2 : 1) * S * S * S * S * G * G * G * G * (1 + Integer(D) * S * G);
}

/// The probe tree of Secs. 6.2-6.4 with the market of Sec. 6.1 at every internal node.
class Search {
  public:
    Search(std::size_t N, const Integer &R, const Schedule &schedule, const Refinements &refinements,
           const Labels &labels, Statistics &stats, SumsCache &cache)
        : N_(N), D_(checked_depth(N, schedule)), r_(schedule.probes), refinements_(refinements), labels_(labels),
          stats_(stats), pool_(N, R, D_, cache, refinements) {
        if (refinements_.sign_of && *refinements_.sign_of >= N) {
            throw std::invalid_argument("extremal prices: the sign coordinate is out of range");
        }
        const Integer E = ordered_experts(N, R, D_, refinements.one_sign);
        const Integer root = Integer(r_) + Integer(schedule.root_factor) * (boost::multiprecision::msb(E) + 1);
        if (root > std::numeric_limits<std::uint64_t>::max()) {
            throw std::invalid_argument("extremal prices: more than 2^64 probes at the root");
        }
        r0_ = static_cast<std::uint64_t>(root);
        // Lemma 6.1's counting at level l: a slot boosted k times on the path from the root has mass at least
        // 4^k / (|S| (1 + 3 delta)^l) = 4^k 5^l / (|S| 8^l), more than 1 as soon as 4^k 5^l > |S| 8^l, with |S| <= 2N
        // slots in a hypothesis (N with one_sign).
        const Integer slots = refinements.one_sign ? Integer(N) : Integer(2 * N);
        Integer five = 1, eight = 1;
        for (std::size_t level = 0; level < D_; ++level) {
            std::size_t k = 0;
            for (Integer four = 1; !(four * five > slots * eight); four *= 4) {
                ++k;
            }
            agreements_.push_back(k);
            five *= 5;
            eight *= 8;
        }
    }

    std::vector<Rational> run() { return node(0, {}, true); }

  private:
    /// The leaf level, after checking the schedule (before the pool is built with it).
    static std::size_t checked_depth(std::size_t N, const Schedule &schedule) {
        const std::size_t D = schedule.depth == 0 ? paper_depth(N) : schedule.depth;
        if (D % 2 == 0 || D > Schedule::max_depth || schedule.probes % 2 == 0 || schedule.root_factor % 2 != 0) {
            throw std::invalid_argument("extremal prices: depth (at most 255) and probes must be odd and the root "
                                        "factor even");
        }
        return D;
    }

    static constexpr int eta_den = 16; // eta = 1/16 = 2^-4
    static constexpr int c_bits = 14;  // c = 2^-14
    std::size_t N_, D_;
    std::uint64_t r_, r0_ = 0;
    Refinements refinements_;
    std::vector<std::size_t> agreements_; ///< Boosts needed at each level for Lemma 6.1's counting.
    const Labels &labels_;
    Statistics &stats_;
    Pool pool_;

    /// Whether at least k ancestors lie on each side of the candidate in every coordinate.
    static bool agreed(const std::vector<std::vector<Rational>> &history, const std::vector<Rational> &candidate,
                       std::size_t k) {
        for (std::size_t i = 0; i < candidate.size(); ++i) {
            std::size_t below = 0, above = 0;
            for (const auto &y : history) {
                below += y[i] <= candidate[i] ? 1 : 0;
                above += y[i] >= candidate[i] ? 1 : 0;
            }
            if (below < k || above < k) {
                return false;
            }
        }
        return true;
    }

    /// `first` holds on the first descent: the first probe of every node on the path from the root.
    std::vector<Rational> node(std::size_t level, std::vector<std::vector<Rational>> history, bool first) {
        if (level == D_) {
            return median(history);
        }
        if (refinements_.early_leaves && level > 0 && agreements_[level] <= level) {
            auto candidate = median(history);
            if (agreed(history, candidate, agreements_[level])) {
                ++stats_.early_leaves;
                return candidate;
            }
        }
        const std::uint64_t T = level == 0 ? r0_ : r_;
        std::vector<std::vector<Rational>> children;
        std::optional<std::vector<Rational>> previous;
        std::uint64_t positive = 0, negative = 0; // children by the sign of coordinate sign_of, at the root
        for (std::uint64_t t = 0; t < T; ++t) {
            ++stats_.probes;
            const bool descent = first && t == 0;
            const auto y = descent && refinements_.zero_start ? std::vector<Rational>(N_)
                                                              : market(pool_, history, level, previous, stats_);
            previous = y;
            pool_.observe(level, y);
            pool_.refine_at(y, history, level);
            for (auto &group_cells : pool_.cells) {
                for (auto &cell : group_cells) {
                    cell.wealth[level + 1] = Dyadic(cell.wealth[level].num, cell.wealth[level].exp + c_bits);
                }
            }
            history.push_back(y);
            auto x = node(level + 1, history, descent);
            history.pop_back();
            ++stats_.queries;
            const auto z = labels_(x);
            if (!z) {
                throw Stopped{};
            }
            std::vector<int> v(x.size());
            for (std::size_t i = 0; i < x.size(); ++i) {
                v[i] = x[i] != y[i] ? (x[i] > y[i] ? 1 : -1) : (*z)[i];
            }
            for (std::size_t g = 0; g < pool_.groups.size(); ++g) {
                const auto &slots = pool_.groups[g].slots;
                for (auto &cell : pool_.cells[g]) {
                    int gain = 1;
                    for (const int o : cell.amax[level]) {
                        gain = std::min(gain, o == Outside ? 0 : sign_of(slots[o]) * v[coordinate(slots[o])]);
                    }
                    // (1 - c) w (1 + eta g) + w' with c = 2^-14, eta = 1/16
                    const Dyadic kept = cell.wealth[level] * Dyadic((Integer(1) << c_bits) - 1, c_bits);
                    cell.wealth[level] = kept * Dyadic(Integer(eta_den + gain), 4) + cell.wealth[level + 1];
                    cell.wealth[level + 1] = Dyadic();
                    cell.amax[level].clear();
                }
            }
            if (level == 0 && refinements_.sign_of) {
                const auto &value = x[*refinements_.sign_of];
                positive += value > 0 ? 1 : 0;
                negative += value < 0 ? 1 : 0;
            }
            children.push_back(std::move(x));
            // A strict majority of all T children fixes the sign of the median, even of the children so far.
            if (t + 1 < T && (2 * positive > T || 2 * negative > T)) {
                stats_.majority_stop = true;
                break;
            }
        }
        return median(children);
    }
};

} // namespace detail

/// Sums over cells of experts, which several searches can share: they depend on the cell alone.
using SumsCache = detail::SumsCache;

/**
 * @brief Extremal prices, Theorem 2 of @cite OAI-LP-2026
 *
 * Queries price vectors p in Q^N and receives a label in {-1, +1} for every coordinate, and returns x in Q^N such
 * that, for every hypothesis consistent with all the answers, the output meets all its demands. A hypothesis is a
 * nonempty set S of slots (i, h), h = +-1, with integer demands a_s in [-R, R]; it is consistent if every query
 * labels i with h at each slot s = (i, h) whose surplus a_s - h p_i is maximal over S and nonnegative; the output
 * meets a demand if h x_i >= a_s. The guarantee needs the paper's Schedule.
 *
 * The implementation follows Sec. 6: an implicit pool of experts that guess four slots with demands, and optionally
 * a threshold pivot, held as cells (Sec. 6.6); at every internal node, probes that each take the lexicographically
 * first minimizer of the market's wealth-weighted maximum utility (Sec. 6.1), invest a share 2^-14 of each expert's
 * wealth in a child, take feedback from the child's prices and the labels there (Sec. 6.2), and settle the wealth
 * with rate 1/16 (Sec. 6.4); every node returns the coordinatewise median of its children's prices, every leaf that
 * of its history. One exact simplification: experts that permute the same four options are merged with their
 * multiplicity. The markets are minimised exactly, by cutting planes over exact linear programs rather than by the
 * ellipsoid method; both give the same, lexicographically first, optimal vertex. The linear programs, the backend, are
 * solved by the simplex method on their duals (DualLp); Statistics times them apart from the rest.
 *
 * Running time: polynomial in N and log(R + 1) with the paper's Schedule, about (2^19)^(D-1) log(NR) probes for
 * D = O(log N), so a run to completion is out of reach for every N; each probe solves O(N) exact LPs whose
 * separation oracle visits O(N^5 D) expert groups. Space: the cells, polynomial in the number of probes.
 *
 * @param refinements Refinements that follow from the paper; all off (the default) is the paper's run.
 * @param labels Called once per probe; returning std::nullopt stops the search, which then returns std::nullopt.
 * @param cache    Sums over cells, which successive searches can share (the results do not depend on it); a
 *                 private one if null.
 */
inline std::optional<std::vector<Rational>> compute(std::size_t N, const Integer &R, const Schedule &schedule,
                                                    const Refinements &refinements, const Labels &labels,
                                                    Statistics &stats, SumsCache *cache = nullptr) {
    SumsCache own;
    detail::Search search(N, R, schedule, refinements, labels, stats, cache != nullptr ? *cache : own);
    try {
        return search.run();
    } catch (const detail::Stopped &) {
        return std::nullopt;
    }
}

} // namespace price_search
} // namespace extremal_prices
} // namespace ggg
