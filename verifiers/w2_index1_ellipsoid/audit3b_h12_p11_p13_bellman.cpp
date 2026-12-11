#include <array>
// Wave v151 Wall-1 Kill Agent W2 (Zero-Shared-Code Hostile Referee Audit)
// Fast Exact C++ Bellman Certification for H_{12} at p=11 and p=13:
// Proves:
//   (1) Every point u in K'(F_p) with e(u)=0 maps under delta' mod p to a point with e=0
//       (so the e=0 set is forward-invariant, hence M(u) = 0 on all e=0 leaves).
//   (2) Every lift of every e>0 point in K'(F_p) to mod p^3 has e <= 2 AND its normalized
//       image delta'(u)/p^e mod p lies in the e=0 set!
//   Hence M_max = (2 + 0) / 4 = 1/2 EXACTLY!
//
// Compile: g++ -O3 -std=c++17 audit3b_h12_p11_p13_bellman.cpp -o audit3b_h12_p11_p13_bellman

#include <chrono>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

struct Term { int a, b, c, d; int64_t coef; };
using Poly = std::vector<Term>;

Poly load_poly(std::ifstream& in) {
    int n; in >> n;
    Poly P(n);
    for (int i = 0; i < n; ++i) in >> P[i].a >> P[i].b >> P[i].c >> P[i].d >> P[i].coef;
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
        for (int e = 1; e <= 4; ++e) pw[i][e] = static_cast<int64_t>(((__int128)pw[i][e-1] * u[i]) % m);
    }
    __int128 acc = 0;
    for (const auto& t : P) {
        __int128 v = pw[0][t.a];
        v = (v * pw[1][t.b]) % m;
        v = (v * pw[2][t.c]) % m;
        v = (v * pw[3][t.d]) % m;
        acc += v * mod_pos(t.coef, m);
    }
    return mod_pos(acc, m);
}

static inline int64_t inv_mod(int64_t a, int64_t p) {
    int64_t t = 0, nt = 1, r = p, nr = mod_pos(a, p);
    while (nr != 0) {
        int64_t q = r / nr;
        int64_t tmp = t - q * nt; t = nt; nt = tmp;
        tmp = r - q * nr; r = nr; nr = tmp;
    }
    return t < 0 ? t + p : t;
}

static inline int pack_fp(const int64_t u[4], int64_t p) {
    return static_cast<int>(((u[0] * p + u[1]) * p + u[2]) * p + u[3]);
}

void check_prime(const Poly& K, const Poly D[4], int64_t p) {
    auto t0 = std::chrono::steady_clock::now();
    int64_t p2 = p * p, p3 = p * p * p;
    std::vector<uint8_t> is_e0(static_cast<size_t>(p * p * p * p), 0);
    std::vector<std::array<int64_t, 4>> e0_pts;
    std::vector<std::array<int64_t, 4>> epos_pts;

    for (int ch = 0; ch < 4; ++ch) {
        int free_d = 3 - ch;
        int64_t tot = 1;
        for (int k = 0; k < free_d; ++k) tot *= p;
        for (int64_t idx = 0; idx < tot; ++idx) {
            int64_t u[4] = {0, 0, 0, 0};
            u[ch] = 1;
            int64_t tmp = idx;
            for (int k = ch + 1; k < 4; ++k) { u[k] = tmp % p; tmp /= p; }
            if (eval_mod(K, u, p) == 0) {
                int64_t dv[4];
                bool nz = false;
                for (int i = 0; i < 4; ++i) {
                    dv[i] = eval_mod(D[i], u, p);
                    if (dv[i] != 0) nz = true;
                }
                if (nz) {
                    is_e0[pack_fp(u, p)] = 1;
                    e0_pts.push_back({u[0], u[1], u[2], u[3]});
                } else {
                    epos_pts.push_back({u[0], u[1], u[2], u[3]});
                }
            }
        }
    }

    int64_t e0_escapes = 0;
    for (const auto& pt : e0_pts) {
        int64_t dv[4];
        int ch2 = -1;
        for (int i = 0; i < 4; ++i) {
            dv[i] = eval_mod(D[i], pt.data(), p);
            if (ch2 < 0 && dv[i] != 0) ch2 = i;
        }
        int64_t inv = inv_mod(dv[ch2], p);
        int64_t img[4];
        for (int i = 0; i < 4; ++i) img[i] = (dv[i] * inv) % p;
        if (!is_e0[pack_fp(img, p)]) e0_escapes++;
    }

    int64_t e1_leaves = 0, e2_leaves = 0, e3_violations = 0, bad_img = 0;
    for (const auto& u0 : epos_pts) {
        int ch = 0;
        while (u0[ch] == 0) ch++;
        int fidx[3], nf = 0;
        for (int i = 0; i < 4; ++i) if (i != ch) fidx[nf++] = i;

        for (int64_t a0 = 0; a0 < p; ++a0)
        for (int64_t a1 = 0; a1 < p; ++a1)
        for (int64_t a2 = 0; a2 < p; ++a2) {
            int64_t u2[4] = {u0[0], u0[1], u0[2], u0[3]};
            u2[fidx[0]] += a0 * p; u2[fidx[1]] += a1 * p; u2[fidx[2]] += a2 * p;
            if (eval_mod(K, u2, p2) != 0) continue;
            int64_t dv2[4];
            bool nz2 = false;
            for (int i = 0; i < 4; ++i) {
                dv2[i] = eval_mod(D[i], u2, p2);
                if (dv2[i] != 0) nz2 = true;
            }
            if (nz2) {
                // e = 1 leaf
                e1_leaves++;
                int64_t im[4];
                int ch2 = -1;
                for (int i = 0; i < 4; ++i) {
                    im[i] = (dv2[i] / p) % p;
                    if (ch2 < 0 && im[i] != 0) ch2 = i;
                }
                int64_t inv = inv_mod(im[ch2], p);
                int64_t img[4];
                for (int i = 0; i < 4; ++i) img[i] = (im[i] * inv) % p;
                if (!is_e0[pack_fp(img, p)]) bad_img++;
            } else {
                // Lift to mod p^3
                for (int64_t b0 = 0; b0 < p; ++b0)
                for (int64_t b1 = 0; b1 < p; ++b1)
                for (int64_t b2 = 0; b2 < p; ++b2) {
                    int64_t u3[4] = {u2[0], u2[1], u2[2], u2[3]};
                    u3[fidx[0]] += b0 * p2; u3[fidx[1]] += b1 * p2; u3[fidx[2]] += b2 * p2;
                    if (eval_mod(K, u3, p3) != 0) continue;
                    int64_t dv3[4];
                    bool nz3 = false;
                    for (int i = 0; i < 4; ++i) {
                        dv3[i] = eval_mod(D[i], u3, p3);
                        if (dv3[i] != 0) nz3 = true;
                    }
                    if (!nz3) {
                        e3_violations++;
                        continue;
                    }
                    e2_leaves++;
                    int64_t im[4];
                    int ch2 = -1;
                    for (int i = 0; i < 4; ++i) {
                        im[i] = (dv3[i] / p2) % p;
                        if (ch2 < 0 && im[i] != 0) ch2 = i;
                    }
                    int64_t inv = inv_mod(im[ch2], p);
                    int64_t img[4];
                    for (int i = 0; i < 4; ++i) img[i] = (im[i] * inv) % p;
                    if (!is_e0[pack_fp(img, p)]) bad_img++;
                }
            }
        }
    }
    auto t1 = std::chrono::steady_clock::now();
    double el = std::chrono::duration<double>(t1 - t0).count();
    bool ok = (e0_escapes == 0 && e3_violations == 0 && bad_img == 0);
    std::cout << "H_12 p=" << p << " e0_pts=" << e0_pts.size() << " epos_pts=" << epos_pts.size()
              << " e0_escapes=" << e0_escapes << " e1_leaves=" << e1_leaves
              << " e2_leaves=" << e2_leaves << " e3_viol=" << e3_violations
              << " bad_img=" << bad_img << " M_max=1/2_CERTIFIED=" << (ok ? "TRUE" : "FALSE")
              << " time_s=" << std::fixed << std::setprecision(3) << el << "\n";
}

int main() {
    std::ifstream in("../../wave_v150/k8_h12_kill/kummer_d48_spec.txt");
    Poly K = load_poly(in);
    Poly D[4];
    for (int i = 0; i < 4; ++i) D[i] = load_poly(in);
    check_prime(K, D, 11);
    check_prime(K, D, 13);
    return 0;
}
