// Wave v151 Wall-1 Kill Agent W2 (Zero-Shared-Code Hostile Referee Audit)
// Independent Rigorous Outward-Rounded Interval Arithmetic (Centered MVT Form)
// Verifier for Archimedean Stoll (2002) Bound c_inf on ALL FOUR curves:
//   H_{3/2}, H_6, H_4, H_{12}.
//
// Proves: for all u in R^4 with ||u||_inf = 1 and K'(u) = 0,
//   ||delta'(u)||_inf >= eta_target > 0,
// hence c_inf <= (1/3) * ln(1 / eta_target).
//
// Compile: g++ -O2 -fno-fast-math -frounding-math -std=c++17 audit2_c_inf_interval.cpp -o audit2_c_inf_interval

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

struct Term {
    int a, b, c, d;
    int64_t coef;
};

struct Poly {
    std::vector<Term> terms;
    std::vector<Term> deriv[4]; // partial derivatives wrt u0, u1, u2, u3
};

struct Iv {
    double lo, hi;
    Iv() : lo(0.0), hi(0.0) {}
    Iv(double v) : lo(v), hi(v) {}
    Iv(double l, double h) : lo(l), hi(h) {}
};

static inline double rdn(double x) {
    if (std::isnan(x)) return -std::numeric_limits<double>::infinity();
    return std::nextafter(x, -std::numeric_limits<double>::infinity());
}
static inline double rup(double x) {
    if (std::isnan(x)) return std::numeric_limits<double>::infinity();
    return std::nextafter(x, std::numeric_limits<double>::infinity());
}

static inline Iv iadd(const Iv& x, const Iv& y) {
    return Iv(rdn(x.lo + y.lo), rup(x.hi + y.hi));
}
static inline Iv imul(const Iv& x, const Iv& y) {
    double p1 = x.lo * y.lo;
    double p2 = x.lo * y.hi;
    double p3 = x.hi * y.lo;
    double p4 = x.hi * y.hi;
    return Iv(rdn(std::min({p1, p2, p3, p4})), rup(std::max({p1, p2, p3, p4})));
}
static inline Iv iscale(int64_t c, const Iv& x) {
    // Note: int64_t up to 2^53 is exact in double; if |c| > 2^53, enclose c in an interval!
    double clo = static_cast<double>(c);
    double chi = clo;
    if (std::llabs(c) > (1LL << 52)) {
        clo = rdn(clo);
        chi = rup(chi);
    }
    return imul(Iv(clo, chi), x);
}
static inline Iv ipow(const Iv& x, int e) {
    if (e == 0) return Iv(1.0);
    if (e == 1) return x;
    if (e == 2) {
        if (x.lo <= 0.0 && x.hi >= 0.0) {
            return Iv(0.0, rup(std::max(x.lo * x.lo, x.hi * x.hi)));
        }
        double a = x.lo * x.lo, b = x.hi * x.hi;
        return Iv(rdn(std::min(a, b)), rup(std::max(a, b)));
    }
    if (e == 3) {
        // x^3 is monotone
        double a = x.lo * x.lo * x.lo;
        double b = x.hi * x.hi * x.hi;
        // 2 multiplications -> 2 ULP outward
        return Iv(rdn(rdn(a)), rup(rup(b)));
    }
    // e == 4
    Iv s = ipow(x, 2);
    return ipow(s, 2);
}

static inline Iv eval_raw(const std::vector<Term>& terms, const Iv u[4]) {
    Iv p[4][5];
    for (int i = 0; i < 4; ++i) {
        for (int e = 0; e <= 4; ++e) p[i][e] = ipow(u[i], e);
    }
    Iv acc(0.0);
    for (const auto& t : terms) {
        Iv m = imul(imul(p[0][t.a], p[1][t.b]), imul(p[2][t.c], p[3][t.d]));
        acc = iadd(acc, iscale(t.coef, m));
    }
    return acc;
}

static inline Iv eval_centered(const Poly& P, const Iv u[4]) {
    // Centered MVT form: P(u) in P(c) + sum_i (dP/du_i)(u) * (u_i - c_i)
    Iv c[4];
    double rad[4];
    for (int i = 0; i < 4; ++i) {
        double mid = 0.5 * (u[i].lo + u[i].hi);
        c[i] = Iv(mid);
        // Safe upper bound on |u_i - mid|
        rad[i] = rup(std::max(std::abs(u[i].hi - mid), std::abs(mid - u[i].lo)));
    }
    Iv val = eval_raw(P.terms, c);
    for (int i = 0; i < 4; ++i) {
        if (rad[i] == 0.0) continue;
        Iv g = eval_raw(P.deriv[i], u);
        double max_abs_g = std::max(std::abs(g.lo), std::abs(g.hi));
        double err = rup(max_abs_g * rad[i]);
        val = Iv(rdn(val.lo - err), rup(val.hi + err));
    }
    // Also intersect with raw interval evaluation (always sound)
    Iv raw = eval_raw(P.terms, u);
    return Iv(std::max(val.lo, raw.lo), std::min(val.hi, raw.hi));
}

Poly load_poly(std::ifstream& in) {
    int n;
    in >> n;
    Poly P;
    P.terms.resize(n);
    for (int i = 0; i < n; ++i) {
        in >> P.terms[i].a >> P.terms[i].b >> P.terms[i].c >> P.terms[i].d >> P.terms[i].coef;
    }
    for (const auto& t : P.terms) {
        int ex[4] = {t.a, t.b, t.c, t.d};
        for (int i = 0; i < 4; ++i) {
            if (ex[i] > 0) {
                int nex[4] = {t.a, t.b, t.c, t.d};
                nex[i] -= 1;
                P.deriv[i].push_back({nex[0], nex[1], nex[2], nex[3], t.coef * ex[i]});
            }
        }
    }
    return P;
}

struct Box {
    int fixed_idx;
    Iv u[4];
    int depth;
};

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " <spec.txt> <eta_target> [max_boxes]\n";
        return 1;
    }
    std::string spec_path = argv[1];
    double eta_target = std::stod(argv[2]);
    int64_t max_boxes = (argc >= 4) ? std::stoll(argv[3]) : 2000000;

    std::ifstream in(spec_path);
    if (!in) {
        std::cerr << "Cannot open " << spec_path << "\n";
        return 1;
    }
    Poly K = load_poly(in);
    Poly D[4];
    for (int i = 0; i < 4; ++i) D[i] = load_poly(in);

    auto t0 = std::chrono::steady_clock::now();

    // Cover S^3_inf / {+/-1}: by homogeneity K(-u)=K(u), delta(-u)=delta(u),
    // it suffices to check the 4 faces u_k = +1, u_j in [-1, 1] for j != k!
    std::vector<Box> stack;
    for (int k = 0; k < 4; ++k) {
        Box b;
        b.fixed_idx = k;
        b.depth = 0;
        for (int j = 0; j < 4; ++j) {
            b.u[j] = (j == k) ? Iv(1.0, 1.0) : Iv(-1.0, 1.0);
        }
        stack.push_back(b);
    }

    int64_t total_boxes = 0, pruned_K = 0, cert_D = 0, failed = 0;
    int max_depth = 0;

    while (!stack.empty()) {
        Box b = stack.back();
        stack.pop_back();
        total_boxes++;
        if (b.depth > max_depth) max_depth = b.depth;

        // 1. Check if K(u) = 0 is impossible on box b
        Iv kv = eval_centered(K, b.u);
        if (kv.lo > 0.0 || kv.hi < 0.0) {
            pruned_K++;
            continue;
        }

        // 2. Check if some |delta_i(u)| >= eta_target on box b
        bool ok = false;
        for (int i = 0; i < 4; ++i) {
            Iv dv = eval_centered(D[i], b.u);
            if (dv.lo >= eta_target || dv.hi <= -eta_target) {
                ok = true;
                break;
            }
        }
        if (ok) {
            cert_D++;
            continue;
        }

        if (total_boxes >= max_boxes || b.depth >= 60) {
            failed++;
            continue;
        }

        // 3. Split along widest non-fixed coordinate
        int split_dim = -1;
        double best_w = -1.0;
        for (int j = 0; j < 4; ++j) {
            if (j == b.fixed_idx) continue;
            double w = b.u[j].hi - b.u[j].lo;
            if (w > best_w) {
                best_w = w;
                split_dim = j;
            }
        }
        double mid = 0.5 * (b.u[split_dim].lo + b.u[split_dim].hi);
        Box b1 = b, b2 = b;
        b1.depth = b.depth + 1;
        b2.depth = b.depth + 1;
        b1.u[split_dim] = Iv(b.u[split_dim].lo, mid);
        b2.u[split_dim] = Iv(mid, b.u[split_dim].hi);
        stack.push_back(b1);
        stack.push_back(b2);
    }

    auto t1 = std::chrono::steady_clock::now();
    double elapsed = std::chrono::duration<double>(t1 - t0).count();
    double c_inf_ub = std::log(1.0 / eta_target) / 3.0;

    std::cout << std::fixed << std::setprecision(10);
    std::cout << "SPEC=" << spec_path
              << " eta_target=" << eta_target
              << " c_inf_ub=" << c_inf_ub
              << " status=" << (failed == 0 ? "CERTIFIED" : "FAILED")
              << " total_boxes=" << total_boxes
              << " pruned_K=" << pruned_K
              << " cert_D=" << cert_D
              << " failed=" << failed
              << " max_depth=" << max_depth
              << " time_s=" << std::setprecision(3) << elapsed << "\n";
    return (failed == 0) ? 0 : 2;
}
