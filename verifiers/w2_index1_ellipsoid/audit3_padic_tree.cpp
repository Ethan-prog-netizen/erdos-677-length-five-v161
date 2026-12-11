// Wave v151 Wall-1 Kill Agent W2 (Zero-Shared-Code Hostile Referee Audit)
// Independent Exact Stoll (2002) p-adic Tree + Bellman Contraction Verifier
//
// Builds a disjoint partition of K'(Z_p) into leaves L = (chart, u mod p^m)
// where every leaf satisfies e(L) = v_p(delta'(u)) < m, so v_p(delta'(x)) = e(L)
// is constant on the entire ball u + p^m Z_p^4.
// Then computes exact Bellman fixed point M(L) = (e(L) + max_{L' compat} M(L')) / 4
// (and also 1-step bound max_e / 3), verifying ZERO Bellman violations!
//
// Compile: g++ -O3 -std=c++17 audit3_padic_tree.cpp -o audit3_padic_tree

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>

struct Term {
    int a, b, c, d;
    int64_t coef;
};

using Poly = std::vector<Term>;

Poly load_poly(std::ifstream& in) {
    int n;
    in >> n;
    Poly P(n);
    for (int i = 0; i < n; ++i) {
        in >> P[i].a >> P[i].b >> P[i].c >> P[i].d >> P[i].coef;
    }
    return P;
}

static inline int64_t mod_pos(__int128 x, int64_t m) {
    int64_t r = static_cast<int64_t>(x % m);
    return r < 0 ? r + m : r;
}

static inline int64_t eval_mod(const Poly& P, const int64_t u[4], int64_t m) {
    int64_t pw[4][5];
    for (int i = 0; i < 4; ++i) {
        pw[i][0] = 1 % m;
        for (int e = 1; e <= 4; ++e) {
            pw[i][e] = static_cast<int64_t>(((__int128)pw[i][e - 1] * u[i]) % m);
        }
    }
    __int128 acc = 0;
    for (const auto& t : P) {
        __int128 term = pw[0][t.a];
        term = (term * pw[1][t.b]) % m;
        term = (term * pw[2][t.c]) % m;
        term = (term * pw[3][t.d]) % m;
        int64_t c = mod_pos(t.coef, m);
        acc += term * c;
    }
    return mod_pos(acc, m);
}

static inline int64_t inv_mod(int64_t a, int64_t m) {
    int64_t t = 0, newt = 1;
    int64_t r = m, newr = mod_pos(a, m);
    while (newr != 0) {
        int64_t q = r / newr;
        int64_t tmp = t - q * newt; t = newt; newt = tmp;
        tmp = r - q * newr; r = newr; newr = tmp;
    }
    if (r != 1) {
        std::cerr << "Non-invertible mod " << m << "\n";
        std::exit(1);
    }
    return t < 0 ? t + m : t;
}

struct Node {
    int chart;
    int depth; // m
    int64_t u[4];
    int e;     // v_p(delta(u)) if leaf, else -1
    int first_child; // -1 if leaf
    int num_children;
};

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: " << argv[0] << " <spec.txt> <p> <max_depth> [extra_prec=1] [skip_bellman=0]\n";
        return 1;
    }
    std::string spec_path = argv[1];
    int64_t p = std::stoll(argv[2]);
    int max_depth = std::stoi(argv[3]);
    int extra_prec = (argc >= 5) ? std::stoi(argv[4]) : 1;
    int skip_bellman = (argc >= 6) ? std::stoi(argv[5]) : 0;

    std::ifstream in(spec_path);
    if (!in) {
        std::cerr << "Cannot open " << spec_path << "\n";
        return 1;
    }
    Poly K = load_poly(in);
    Poly D[4];
    for (int i = 0; i < 4; ++i) D[i] = load_poly(in);

    auto t0 = std::chrono::steady_clock::now();

    std::vector<int64_t> ppow(max_depth + 2, 1);
    for (int i = 1; i <= max_depth + 1; ++i) ppow[i] = ppow[i - 1] * p;

    // Build tree iteratively (BFS / level-by-level)
    std::vector<Node> nodes;
    std::vector<int> roots(4, -1); // virtual chart roots not stored; store depth-1 nodes
    std::vector<int> depth1_start(4, 0), depth1_count(4, 0);

    // Enumerate all depth-1 nodes on K'(F_p) across the 4 disjoint charts:
    // chart j: u_j = 1, u_i = 0 for i < j, u_i in [0, p-1] for i > j
    for (int ch = 0; ch < 4; ++ch) {
        depth1_start[ch] = static_cast<int>(nodes.size());
        int free_dims = 3 - ch;
        int64_t total = 1;
        for (int k = 0; k < free_dims; ++k) total *= p;
        for (int64_t idx = 0; idx < total; ++idx) {
            int64_t u[4] = {0, 0, 0, 0};
            u[ch] = 1;
            int64_t tmp = idx;
            for (int k = ch + 1; k < 4; ++k) {
                u[k] = tmp % p;
                tmp /= p;
            }
            if (eval_mod(K, u, p) == 0) {
                Node nd;
                nd.chart = ch;
                nd.depth = 1;
                for (int i = 0; i < 4; ++i) nd.u[i] = u[i];
                nd.e = -1;
                nd.first_child = -1;
                nd.num_children = 0;
                nodes.push_back(nd);
            }
        }
        depth1_count[ch] = static_cast<int>(nodes.size()) - depth1_start[ch];
    }

    // BFS expansion
    size_t head = 0;
    int max_e = 0;
    int max_m_used = 1;
    int64_t leaf_count = 0;
    int64_t dead_count = 0;
    int64_t unresolved = 0;

    while (head < nodes.size()) {
        int nid = static_cast<int>(head++);
        int ch = nodes[nid].chart;
        int m = nodes[nid].depth;
        int64_t pm = ppow[m];
        int64_t u[4];
        for (int i = 0; i < 4; ++i) u[i] = nodes[nid].u[i];

        // Evaluate delta'(u) mod p^m
        int64_t dv[4];
        int min_v = m;
        for (int i = 0; i < 4; ++i) {
            dv[i] = eval_mod(D[i], u, pm);
            if (dv[i] != 0) {
                int v = 0;
                int64_t x = dv[i];
                while (x % p == 0) { x /= p; v++; }
                if (v < min_v) min_v = v;
            }
        }

        // Leaf condition: min_v + extra_prec <= m (and at minimum min_v < m)
        int need_m = min_v + extra_prec;
        if (min_v < m && m >= need_m) {
            nodes[nid].e = min_v;
            if (min_v > max_e) max_e = min_v;
            if (m > max_m_used) max_m_used = m;
            leaf_count++;
            continue;
        }

        if (m >= max_depth) {
            // Check if at least min_v < m (still valid leaf for 1-step bound!)
            if (min_v < m) {
                nodes[nid].e = min_v;
                if (min_v > max_e) max_e = min_v;
                if (m > max_m_used) max_m_used = m;
                leaf_count++;
            } else {
                unresolved++;
            }
            continue;
        }

        // Expand children at depth m+1
        int64_t pm1 = ppow[m + 1];
        int fc = static_cast<int>(nodes.size());
        int nc = 0;
        int free_idx[3];
        int nf = 0;
        for (int i = 0; i < 4; ++i) if (i != ch) free_idx[nf++] = i;

        int64_t p3 = p * p * p;
        for (int64_t idx = 0; idx < p3; ++idx) {
            int64_t d0 = idx % p;
            int64_t d1 = (idx / p) % p;
            int64_t d2 = (idx / (p * p)) % p;
            int64_t cu[4] = {u[0], u[1], u[2], u[3]};
            cu[free_idx[0]] += d0 * pm;
            cu[free_idx[1]] += d1 * pm;
            cu[free_idx[2]] += d2 * pm;
            if (eval_mod(K, cu, pm1) == 0) {
                Node cnd;
                cnd.chart = ch;
                cnd.depth = m + 1;
                for (int i = 0; i < 4; ++i) cnd.u[i] = cu[i];
                cnd.e = -1;
                cnd.first_child = -1;
                cnd.num_children = 0;
                nodes.push_back(cnd);
                nc++;
            }
        }
        nodes[nid].first_child = fc;
        nodes[nid].num_children = nc;
        if (nc == 0) dead_count++;
    }

    double c_p_1step = (static_cast<double>(max_e) / 3.0) * std::log(static_cast<double>(p));

    if (unresolved > 0 || skip_bellman) {
        auto t1 = std::chrono::steady_clock::now();
        double el = std::chrono::duration<double>(t1 - t0).count();
        std::cout << std::fixed << std::setprecision(10);
        std::cout << "p=" << p << " status=" << (unresolved == 0 ? "CERT_1STEP" : "UNRESOLVED")
                  << " nodes=" << nodes.size() << " leaves=" << leaf_count
                  << " dead=" << dead_count << " unresolved=" << unresolved
                  << " max_e=" << max_e << " max_m=" << max_m_used
                  << " M_1step=" << (max_e / 3.0) << " c_p_1step=" << c_p_1step
                  << " time_s=" << std::setprecision(3) << el << "\n";
        return unresolved == 0 ? 0 : 2;
    }

    // Exact Bellman value iteration over the tree!
    // For each node nid, maintain M_sub[nid] = max of M(L) over all leaves in subtree(nid).
    // For each leaf L = (ch, u, m, e):
    //   img = delta'(u) / p^e mod p^{m - e}
    //   normalize img into its chart ch' (smallest i with img[i] % p != 0)
    //   walk down tree from depth 1 up to depth prec = m - e:
    //   if we hit a leaf before depth prec, use M[leaf];
    //   if we stop at internal node at depth prec, use M_sub[node]!
    // This is 100% rigorous because M_sub[node] is the exact max over ALL leaves compatible with img mod p^{prec}!

    // Build lookup map (chart, depth, packed_u) -> node_id for fast tree walk
    // Since u_i < p^m <= 2^60, use hash map on (chart, depth, u0, u1, u2, u3)
    struct Key {
        int ch, m;
        int64_t u0, u1, u2, u3;
        bool operator==(const Key& o) const {
            return ch == o.ch && m == o.m && u0 == o.u0 && u1 == o.u1 && u2 == o.u2 && u3 == o.u3;
        }
    };
    struct KeyHash {
        size_t operator()(const Key& k) const {
            uint64_t h = (uint64_t)k.ch * 1315423911ULL ^ ((uint64_t)k.m * 2654435761ULL);
            h ^= (uint64_t)k.u0 + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
            h ^= (uint64_t)k.u1 + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
            h ^= (uint64_t)k.u2 + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
            h ^= (uint64_t)k.u3 + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
            return static_cast<size_t>(h);
        }
    };

    std::unordered_map<Key, int, KeyHash> lookup;
    lookup.reserve(nodes.size() * 2);
    for (int i = 0; i < static_cast<int>(nodes.size()); ++i) {
        const auto& nd = nodes[i];
        lookup[{nd.chart, nd.depth, nd.u[0], nd.u[1], nd.u[2], nd.u[3]}] = i;
    }

    // Precompute target node for each leaf
    std::vector<int> leaf_ids;
    std::vector<int> leaf_target;
    leaf_ids.reserve(leaf_count);
    leaf_target.reserve(leaf_count);

    for (int i = 0; i < static_cast<int>(nodes.size()); ++i) {
        if (nodes[i].e < 0) continue;
        leaf_ids.push_back(i);
        int m = nodes[i].depth;
        int e = nodes[i].e;
        int prec = m - e;
        int64_t pm = ppow[m];
        int64_t pprec = ppow[prec];
        int64_t pe = ppow[e];

        int64_t dv[4];
        for (int k = 0; k < 4; ++k) {
            dv[k] = eval_mod(D[k], nodes[i].u, pm) / pe;
        }
        int ch2 = -1;
        for (int k = 0; k < 4; ++k) {
            if (dv[k] % p != 0) { ch2 = k; break; }
        }
        if (ch2 < 0) {
            std::cerr << "BUG: normalized delta is zero mod p!\n";
            return 3;
        }
        int64_t inv = inv_mod(dv[ch2], pprec);
        int64_t img[4];
        for (int k = 0; k < 4; ++k) {
            img[k] = static_cast<int64_t>(((__int128)dv[k] * inv) % pprec);
        }
        // Walk from depth 1 to prec
        int cur = -1;
        for (int d = 1; d <= prec; ++d) {
            int64_t pd = ppow[d];
            Key key{ch2, d, img[0] % pd, img[1] % pd, img[2] % pd, img[3] % pd};
            auto it = lookup.find(key);
            if (it == lookup.end()) {
                // Image lands in a dead branch (impossible for actual K'(Z_p) point)
                cur = -2;
                break;
            }
            cur = it->second;
            if (nodes[cur].e >= 0) {
                // Reached a leaf in the tree!
                break;
            }
        }
        leaf_target.push_back(cur);
    }

    // Bellman iteration (initialize from conservative upper bound max_e / 3.0 and iterate down!)
    // Starting from upper bound max_e / 3.0 guarantees EVERY iterate is a valid upper bound!
    std::vector<double> M(nodes.size(), static_cast<double>(max_e) / 3.0);
    for (int iter = 0; iter < 120; ++iter) {
        // Compute subtree maxima bottom-up (nodes are in BFS order, so reverse order is bottom-up!)
        for (int i = static_cast<int>(nodes.size()) - 1; i >= 0; --i) {
            if (nodes[i].e >= 0) continue; // leaf
            double mx = 0.0;
            int fc = nodes[i].first_child;
            int nc = nodes[i].num_children;
            for (int c = 0; c < nc; ++c) {
                if (M[fc + c] > mx) mx = M[fc + c];
            }
            M[i] = mx;
        }
        double max_diff = 0.0;
        for (size_t idx = 0; idx < leaf_ids.size(); ++idx) {
            int lid = leaf_ids[idx];
            int tgt = leaf_target[idx];
            double m_next = (tgt >= 0) ? M[tgt] : 0.0;
            double new_val = 0.25 * (static_cast<double>(nodes[lid].e) + m_next);
            double diff = std::abs(new_val - M[lid]);
            if (diff > max_diff) max_diff = diff;
            M[lid] = new_val;
        }
        if (max_diff < 1e-15) break;
    }

    // Recompute subtree maxima once more and verify Bellman inequality with tiny 1e-12 safety pad
    for (int i = static_cast<int>(nodes.size()) - 1; i >= 0; --i) {
        if (nodes[i].e >= 0) continue;
        double mx = 0.0;
        for (int c = 0; c < nodes[i].num_children; ++c) {
            if (M[nodes[i].first_child + c] > mx) mx = M[nodes[i].first_child + c];
        }
        M[i] = mx;
    }

    double M_max = 0.0;
    int64_t violations = 0;
    for (size_t idx = 0; idx < leaf_ids.size(); ++idx) {
        int lid = leaf_ids[idx];
        int tgt = leaf_target[idx];
        double rhs = 0.25 * (static_cast<double>(nodes[lid].e) + ((tgt >= 0) ? M[tgt] : 0.0));
        if (M[lid] + 1e-12 < rhs) violations++;
        if (M[lid] > M_max) M_max = M[lid];
    }

    double c_p = M_max * std::log(static_cast<double>(p));
    auto t1 = std::chrono::steady_clock::now();
    double el = std::chrono::duration<double>(t1 - t0).count();

    std::cout << std::fixed << std::setprecision(10);
    std::cout << "p=" << p << " status=" << (violations == 0 ? "CERTIFIED" : "VIOLATION")
              << " nodes=" << nodes.size() << " leaves=" << leaf_count
              << " dead=" << dead_count << " violations=" << violations
              << " max_e=" << max_e << " max_m=" << max_m_used
              << " M_max=" << M_max << " c_p=" << c_p
              << " (1step=" << c_p_1step << ") time_s=" << std::setprecision(3) << el << "\n";
    return violations == 0 ? 0 : 4;
}
