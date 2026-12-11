#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <cstdint>
#include <cmath>
#include <algorithm>
#include <set>
#include <array>
#include <map>
#include <chrono>
#include <iomanip>
#include <atomic>
#include <cassert>
#include <omp.h>

using namespace std;
using i64 = int64_t;
using u64 = uint64_t;
using u128 = __uint128_t;

inline i64 modp(i64 x, i64 p) { x %= p; return x < 0 ? x + p : x; }
inline i64 powmod(i64 a, i64 e, i64 p) {
    i64 r = 1; a = modp(a, p);
    while (e > 0) { if (e & 1) r = (__int128)r * a % p; a = (__int128)a * a % p; e >>= 1; }
    return r;
}
inline i64 invmod(i64 a, i64 p) { return powmod(a, p - 2, p); }
inline i64 gcd64(i64 a, i64 b) { while (b) { i64 t = a % b; a = b; b = t; } return a; }

// Fast Barrett/Lemire modular reduction for u64 % m (m >= 1)
struct FastMod {
    u64 m;
    u64 inv; // floor(2^64 / m)
    void init(u64 m_) {
        m = m_;
        inv = (m == 1) ? 0 : (u64)(((u128)1 << 64) / m);
    }
    inline u64 reduce(u64 x) const {
        if (m == 1) return 0;
        u64 q = (u64)(((u128)x * inv) >> 64);
        u64 r = x - q * m;
        if (r >= m) r -= m;
        if (r >= m) r -= m;
        return r;
    }
};

struct FilterMaster {
    int p;
    i64 m1, m2;
    array<i64, 6> w1, w2;
    vector<pair<i64, i64>> E_vals;
};

struct Level1DFilter {
    int p;
    u64 m1, m2, step1;
    FastMod fm1, fm2;
    int ell;
    u64 w1[6], w2[6];
    int a[6], b[6];
    vector<u64> ok_bits;
    int ok_cnt;
    double surv_ratio;

    inline bool is_ok_raw(const u64 c[6]) const {
        u64 s1 = w1[0]*c[0] + w1[1]*c[1] + w1[2]*c[2] + w1[3]*c[3] + w1[4]*c[4] + w1[5]*c[5];
        u64 v1 = fm1.reduce(s1);
        u64 v2 = 0;
        if (m2 > 1) {
            u64 s2 = w2[0]*c[0] + w2[1]*c[1] + w2[2]*c[2] + w2[3]*c[3] + w2[4]*c[4] + w2[5]*c[5];
            v2 = fm2.reduce(s2);
        }
        u64 idx = v2 * m1 + v1;
        return (ok_bits[idx >> 6] >> (idx & 63)) & 1ULL;
    }
    inline u64 allowed_mask(const u64 c[6]) const {
        u64 s1 = w1[0]*c[0] + w1[1]*c[1] + w1[2]*c[2] + w1[3]*c[3] + w1[4]*c[4] + w1[5]*c[5];
        u64 cur = fm1.reduce(s1);
        u64 base = 0;
        if (m2 > 1) {
            u64 s2 = w2[0]*c[0] + w2[1]*c[1] + w2[2]*c[2] + w2[3]*c[3] + w2[4]*c[4] + w2[5]*c[5];
            base = fm2.reduce(s2) * m1;
        }
        const u64* bits = ok_bits.data();
        u64 mask = 0;
        for (int t = 0; t < ell; ++t) {
            u64 idx = base + cur;
            mask |= (((bits[idx >> 6] >> (idx & 63)) & 1ULL) << t);
            cur += step1;
            if (cur >= m1) cur -= m1;
        }
        return mask;
    }
};

struct Level2DFilter {
    string name;
    u64 m1, m2;
    FastMod fm1, fm2;
    u64 w1[6], w2[6];
    vector<u64> ok_bits;
    inline bool check(const u64 c[6]) const {
        u64 s1 = w1[0]*c[0] + w1[1]*c[1] + w1[2]*c[2] + w1[3]*c[3] + w1[4]*c[4] + w1[5]*c[5];
        u64 s2 = w2[0]*c[0] + w2[1]*c[1] + w2[2]*c[2] + w2[3]*c[3] + w2[4]*c[4] + w2[5]*c[5];
        u64 idx = fm1.reduce(s1) * m2 + fm2.reduce(s2);
        return (ok_bits[idx >> 6] >> (idx & 63)) & 1ULL;
    }
};

bool invert_6x6_mod(const int A[6][6], int ell, int Minv[6][6]) {
    int aug[6][12];
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) {
            aug[i][j] = (A[i][j] % ell + ell) % ell;
            aug[i][6 + j] = (i == j) ? 1 : 0;
        }
    for (int col = 0; col < 6; ++col) {
        int piv = -1;
        for (int r = col; r < 6; ++r) if (aug[r][col] != 0) { piv = r; break; }
        if (piv == -1) return false;
        if (piv != col) for (int j = 0; j < 12; ++j) swap(aug[col][j], aug[piv][j]);
        int inv_p = (int)invmod(aug[col][col], ell);
        for (int j = 0; j < 12; ++j) aug[col][j] = (aug[col][j] * inv_p) % ell;
        for (int r = 0; r < 6; ++r) {
            if (r == col || aug[r][col] == 0) continue;
            int fac = aug[r][col];
            for (int j = 0; j < 12; ++j) aug[r][j] = (aug[r][j] - fac * aug[col][j] % ell + ell) % ell;
        }
    }
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
            Minv[i][j] = aug[i][6 + j];
    return true;
}

static constexpr int MAX_PRE = 24;

struct Level {
    int step, ell;
    u64 B_prev, B_cur;
    bool use_basis_lift;
    vector<Level1DFilter> basis_f;
    vector<Level1DFilter> extra_f;
    int n_pre;
    uint8_t pre_b[MAX_PRE][6];
    uint8_t M_inv[6][6];
    uint8_t mod_ell[8192]; // fast lookup x % ell for x < 1024!
    vector<Level2DFilter> local2d_f;
    bool check_23_mask;
    bool apply_b1_sym;
};

static const int SURV23_MASKS[2] = { (1<<0)|(1<<3), (1<<0)|(1<<1)|(1<<3)|(1<<4) };
static const int B11_0[6] = {10, 34, 1, 128, 28, 134};
static const int B11_1[6] = {1, 2, 0, 1, 2, 0};
static const int B13_0[6] = {114, 303, 60, 202, 500, 76};

int main(int argc, char** argv) {
    string mode = (argc >= 2) ? argv[1] : "--full";
    size_t range_start = 0, range_end = 0;
    string out_json = "";
    if (mode == "--diag") {
        range_end = (argc >= 3) ? stoull(argv[2]) : 500;
    } else if (mode == "--range") {
        assert(argc >= 5);
        range_start = stoull(argv[2]);
        range_end = stoull(argv[3]);
        out_json = argv[4];
    }
    bool use_b1_sym = true;

    auto t0 = chrono::steady_clock::now();
    cout << "=================================================================\n";
    cout << "WAVE v151 W3: H_12 TURBO ZERO-IDIV LIVE MWS ENGINE (mode=" << mode << ")\n";
    cout << "OpenMP threads: " << omp_get_max_threads() << "\n";
    cout << "=================================================================\n" << flush;

    vector<int> chain = {2, 2, 2, 3, 3, 7, 3, 5, 13, 11, 41};
    int BFS_STEPS = 4;
    i64 B_final = 1;
    for (int ell : chain) B_final *= ell;

    // Load local filters
    vector<pair<int,int>> E11_list; vector<int> E13_list;
    {
        ifstream fin("local_filters_11_13_fixed.txt");
        assert(fin.good());
        int n11, n13;
        fin >> n11; E11_list.resize(n11);
        for (int i = 0; i < n11; ++i) fin >> E11_list[i].first >> E11_list[i].second;
        fin >> n13; E13_list.resize(n13);
        for (int i = 0; i < n13; ++i) fin >> E13_list[i];
    }
    int p3_mod, p5_mod;
    array<int, 6> p3_w0, p3_w1, p5_w0, p5_w1;
    vector<pair<int,int>> E_p3_27, E_p5_25;
    {
        ifstream fin("../../wave_v151/w3_h12_mws_crush/filters_p3_p5_compact.txt");
        assert(fin.good());
        fin >> p3_mod;
        for (int i = 0; i < 6; ++i) fin >> p3_w0[i] >> p3_w1[i];
        int n3; fin >> n3; E_p3_27.resize(n3);
        for (int i = 0; i < n3; ++i) fin >> E_p3_27[i].first >> E_p3_27[i].second;
        fin >> p5_mod;
        for (int i = 0; i < 6; ++i) fin >> p5_w0[i] >> p5_w1[i];
        int n5; fin >> n5; E_p5_25.resize(n5);
        for (int i = 0; i < n5; ++i) fin >> E_p5_25[i].first >> E_p5_25[i].second;
    }

    vector<FilterMaster> masters;
    {
        FilterMaster m13; m13.p = 13; m13.m1 = 504; m13.m2 = 1;
        for (int i = 0; i < 6; ++i) { m13.w1[i] = B13_0[i]; m13.w2[i] = 0; }
        for (int c : E13_list) m13.E_vals.push_back({c, 0});
        masters.push_back(std::move(m13));

        ifstream fin("../../wave_v151/w3_h12_mws_crush/filters_71_401_compact.txt");
        assert(fin.good());
        for (int k = 0; k < 2; ++k) {
            int p, m1, m2; fin >> p >> m1 >> m2; assert(m2 == 1);
            array<i64, 6> bc1, bc2;
            for (int i = 0; i < 6; ++i) fin >> bc1[i];
            for (int i = 0; i < 6; ++i) fin >> bc2[i];
            int ne; fin >> ne;
            i64 H_use = gcd64(m1, B_final);
            if (use_b1_sym && ((4 * bc1[0]) % gcd64(H_use, 8) != 0)) {
                while (H_use % 2 == 0 && ((4 * bc1[0]) % gcd64(H_use, 8) != 0)) H_use /= 2;
            }
            FilterMaster mp; mp.p = p; mp.m1 = H_use; mp.m2 = 1;
            for (int i = 0; i < 6; ++i) { mp.w1[i] = bc1[i] % H_use; mp.w2[i] = 0; }
            set<pair<i64,i64>> es;
            for (int i = 0; i < ne; ++i) { int x, y; fin >> x >> y; es.insert({x % H_use, 0}); }
            mp.E_vals.assign(es.begin(), es.end());
            masters.push_back(std::move(mp));
        }
    }

    {
        ifstream cache_in("good_primes_full_cache_v151_FIXED.txt");
        assert(cache_in.good());
        int ng; cache_in >> ng;
        for (int i = 0; i < ng; ++i) {
            FilterMaster m; int ne;
            cache_in >> m.p >> m.m1 >> m.m2;
            for (int j = 0; j < 6; ++j) cache_in >> m.w1[j];
            for (int j = 0; j < 6; ++j) cache_in >> m.w2[j];
            cache_in >> ne; m.E_vals.resize(ne);
            for (int j = 0; j < ne; ++j) cache_in >> m.E_vals[j].first >> m.E_vals[j].second;
            masters.push_back(std::move(m));
        }
    }
    // Machine-verify B1_sym on ALL masters!
    for (const auto& m : masters) {
        assert((4 * m.w1[0]) % gcd64(m.m1, 8) == 0 && (4 * m.w2[0]) % gcd64(m.m2, 8) == 0);
    }
    assert((4 * B11_0[0]) % 8 == 0);

    // Build Levels
    vector<Level> levels(chain.size());
    map<int, int> B_fac;
    i64 B_cur = 1;
    for (size_t s = 0; s < chain.size(); ++s) {
        Level& L = levels[s];
        L.step = (int)s; L.ell = chain[s]; L.B_prev = (u64)B_cur;
        B_cur *= L.ell; L.B_cur = (u64)B_cur; B_fac[L.ell]++;
        L.check_23_mask = (s == 0);
        L.apply_b1_sym = (use_b1_sym && s == 2);
        for (int x = 0; x < 8192; ++x) L.mod_ell[x] = (uint8_t)(x % L.ell);

        auto add_2d = [&](const string& name, i64 m1, i64 m2, const array<i64,6>& w1, const array<i64,6>& w2, const vector<pair<i64,i64>>& E) {
            Level2DFilter f; f.name = name; f.m1 = (u64)m1; f.m2 = (u64)m2;
            f.fm1.init(f.m1); f.fm2.init(f.m2);
            for (int i = 0; i < 6; ++i) { f.w1[i] = (u64)w1[i]; f.w2[i] = (u64)w2[i]; }
            f.ok_bits.assign((f.m1 * f.m2 + 63) / 64, 0ULL);
            u64 cnt = 0;
            for (auto& pr : E) {
                u64 idx = (u64)(pr.first % m1) * f.m2 + (u64)(pr.second % m2);
                if (!((f.ok_bits[idx >> 6] >> (idx & 63)) & 1ULL)) {
                    f.ok_bits[idx >> 6] |= (1ULL << (idx & 63));
                    cnt++;
                }
            }
            if (cnt < f.m1 * f.m2) L.local2d_f.push_back(std::move(f));
        };

        if (L.ell == 2 || (L.ell == 3 && B_fac[3] <= 2)) {
            int e2 = min(B_fac[2], 4), e3 = min(B_fac[3], 2);
            i64 m1 = (1 << e2) * (e3 == 0 ? 1 : (e3 == 1 ? 3 : 9));
            i64 m2 = (e3 >= 1) ? 3 : 1;
            array<i64,6> w1, w2;
            for (int i = 0; i < 6; ++i) { w1[i] = B11_0[i] % m1; w2[i] = B11_1[i] % m2; }
            vector<pair<i64,i64>> E; for (auto& pr : E11_list) E.push_back({pr.first, pr.second});
            add_2d("p11", m1, m2, w1, w2, E);
        }
        if (L.ell == 3 && (B_fac[3] == 2 || B_fac[3] == 3)) {
            i64 m = (B_fac[3] == 2) ? 9 : 27;
            array<i64,6> w1, w2;
            for (int i = 0; i < 6; ++i) { w1[i] = p3_w0[i] % m; w2[i] = p3_w1[i] % m; }
            vector<pair<i64,i64>> E; for (auto& pr : E_p3_27) E.push_back({pr.first, pr.second});
            add_2d("p3_log", m, m, w1, w2, E);
        }
        if (L.ell == 5 && B_fac[5] == 1) {
            i64 m = 5;
            array<i64,6> w1, w2;
            for (int i = 0; i < 6; ++i) { w1[i] = p5_w0[i] % m; w2[i] = p5_w1[i] % m; }
            vector<pair<i64,i64>> E; for (auto& pr : E_p5_25) E.push_back({pr.first, pr.second});
            add_2d("p5_log", m, m, w1, w2, E);
        }

        vector<Level1DFilter> all_1d;
        for (const auto& M : masters) {
            i64 m1_s = gcd64(M.m1, B_cur), m1_p = gcd64(M.m1, (i64)L.B_prev);
            i64 m2_s = gcd64(M.m2, B_cur), m2_p = gcd64(M.m2, (i64)L.B_prev);
            bool g1 = (m1_s == m1_p * L.ell), g2 = (m2_s == m2_p * L.ell);
            if (!g1 && !g2) continue;
            if (g1 && g2) {
                array<i64,6> w1, w2;
                for (int i = 0; i < 6; ++i) { w1[i] = M.w1[i] % m1_s; w2[i] = M.w2[i] % m2_s; }
                add_2d("p" + to_string(M.p), m1_s, m2_s, w1, w2, M.E_vals);
                continue;
            }
            Level1DFilter lf;
            lf.p = M.p; lf.m1 = (u64)m1_s; lf.m2 = (u64)m2_s; lf.step1 = lf.m1 / (u64)L.ell; lf.ell = L.ell;
            lf.fm1.init(lf.m1); lf.fm2.init(lf.m2);
            u64 tot_sz = lf.m1 * lf.m2;
            lf.ok_bits.assign((tot_sz + 63) / 64, 0ULL);
            u64 cnt = 0;
            for (const auto& pr : M.E_vals) {
                u64 idx = (u64)(pr.second % m2_s) * lf.m1 + (u64)(pr.first % m1_s);
                if (!((lf.ok_bits[idx >> 6] >> (idx & 63)) & 1ULL)) {
                    lf.ok_bits[idx >> 6] |= (1ULL << (idx & 63));
                    cnt++;
                }
            }
            if (cnt >= tot_sz) continue;
            lf.ok_cnt = (int)cnt;
            lf.surv_ratio = (double)cnt / (double)tot_sz;
            for (int i = 0; i < 6; ++i) {
                lf.w1[i] = (u64)(M.w1[i] % m1_s);
                lf.w2[i] = (u64)(M.w2[i] % m2_s);
                u64 bw = (u64)(((u128)L.B_prev * lf.w1[i]) % lf.m1);
                assert(bw % lf.step1 == 0);
                lf.a[i] = (int)(bw / lf.step1);
            }
            bool nz = false; for (int i = 0; i < 6; ++i) if (lf.a[i] != 0) nz = true;
            if (!nz) continue;
            all_1d.push_back(std::move(lf));
        }

        sort(all_1d.begin(), all_1d.end(), [](const Level1DFilter& x, const Level1DFilter& y){ return x.surv_ratio < y.surv_ratio; });

        L.use_basis_lift = false; L.n_pre = 0;
        if (s >= 4 && all_1d.size() >= 6) {
            vector<int> chosen;
            int mat[6][6], rref[6][6], piv_col[6], rank = 0;
            for (size_t idx = 0; idx < all_1d.size() && rank < 6; ++idx) {
                int row[6]; for (int j = 0; j < 6; ++j) row[j] = all_1d[idx].a[j];
                for (int r = 0; r < rank; ++r) {
                    int pc = piv_col[r];
                    if (row[pc] != 0) {
                        int fac = row[pc];
                        for (int j = 0; j < 6; ++j) row[j] = (row[j] - fac * rref[r][j] % L.ell + L.ell) % L.ell;
                    }
                }
                int pc = -1;
                for (int j = 0; j < 6; ++j) if (row[j] != 0) { pc = j; break; }
                if (pc != -1) {
                    int inv_p = (int)invmod(row[pc], L.ell);
                    for (int j = 0; j < 6; ++j) rref[rank][j] = (row[j] * inv_p) % L.ell;
                    piv_col[rank] = pc;
                    for (int j = 0; j < 6; ++j) mat[rank][j] = all_1d[idx].a[j];
                    chosen.push_back((int)idx);
                    rank++;
                }
            }
            if (rank == 6) {
                int Minv_int[6][6];
                assert(invert_6x6_mod(mat, L.ell, Minv_int));
                for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) L.M_inv[i][j] = (uint8_t)Minv_int[i][j];
                L.use_basis_lift = true;
                vector<char> is_chosen(all_1d.size(), 0);
                for (int idx : chosen) { is_chosen[idx] = 1; L.basis_f.push_back(std::move(all_1d[idx])); }
                for (size_t idx = 0; idx < all_1d.size(); ++idx) {
                    if (is_chosen[idx]) continue;
                    for (int j = 0; j < 6; ++j) {
                        int sv = 0; for (int k = 0; k < 6; ++k) sv += all_1d[idx].a[k] * Minv_int[k][j];
                        all_1d[idx].b[j] = sv % L.ell;
                    }
                    L.extra_f.push_back(std::move(all_1d[idx]));
                }
                L.n_pre = min((int)L.extra_f.size(), MAX_PRE);
                for (int k = 0; k < L.n_pre; ++k)
                    for (int j = 0; j < 6; ++j) L.pre_b[k][j] = (uint8_t)L.extra_f[k].b[j];
            }
        }
        if (!L.use_basis_lift) L.extra_f = std::move(all_1d);
    }

    // BFS through B = 24
    vector<array<u64, 6>> cosets = {{0, 0, 0, 0, 0, 0}};
    vector<u64> level_counts(chain.size(), 0);
    for (int s = 0; s < BFS_STEPS; ++s) {
        const Level& L = levels[s];
        int ell = L.ell; u64 B_prev = L.B_prev;
        vector<vector<array<u64, 6>>> tls(omp_get_max_threads());
        #pragma omp parallel
        {
            auto& out = tls[omp_get_thread_num()];
            #pragma omp for schedule(dynamic, 32)
            for (size_t ci = 0; ci < cosets.size(); ++ci) {
                const auto& c = cosets[ci];
                int total_m = 1; for (int i = 0; i < 6; ++i) total_m *= ell;
                for (int m = 0; m < total_m; ++m) {
                    if (L.check_23_mask) {
                        int mask23 = (m >> 1) & 31;
                        if (mask23 != SURV23_MASKS[0] && mask23 != SURV23_MASKS[1]) continue;
                    }
                    if (L.apply_b1_sym && (m & 1)) continue;
                    int tmp = m; array<u64, 6> cn;
                    for (int i = 0; i < 6; ++i) { cn[i] = c[i] + B_prev * (u64)(tmp % ell); tmp /= ell; }
                    bool ok = true;
                    for (const auto& f2 : L.local2d_f) if (!f2.check(cn.data())) { ok = false; break; }
                    if (!ok) continue;
                    for (const auto& fc : L.extra_f) if (!fc.is_ok_raw(cn.data())) { ok = false; break; }
                    if (ok) out.push_back(cn);
                }
            }
        }
        cosets.clear();
        for (auto& v : tls) { cosets.insert(cosets.end(), v.begin(), v.end()); v.clear(); v.shrink_to_fit(); }
        level_counts[s] = cosets.size();
    }
    sort(cosets.begin(), cosets.end());
    cout << "BFS through B=24: " << cosets.size() << " parents in "
         << fixed << setprecision(2) << chrono::duration<double>(chrono::steady_clock::now() - t0).count() << "s\n" << flush;

    if (mode == "--full") { range_start = 0; range_end = cosets.size(); }
    else { range_end = min(range_end, cosets.size()); }
    size_t total_parents = range_end - range_start;
    cout << "Running range [" << range_start << ", " << range_end << ") = " << total_parents << " / " << cosets.size() << " parents\n" << flush;
    auto t_dfs0 = chrono::steady_clock::now();
    vector<atomic<u64>> dfs_counts(chain.size());
    for (auto& a : dfs_counts) a.store(0);
    atomic<size_t> parents_done(0);

    auto dfs = [&](auto&& self, int s, const u64 c[6], u64* loc_cnt) -> void {
        const Level& L = levels[s];
        const int ell = L.ell;
        const u64 B_prev = L.B_prev;
        const uint8_t* mod_ell = L.mod_ell;

        if (!L.use_basis_lift) {
            int total_m = 1; for (int i = 0; i < 6; ++i) total_m *= ell;
            for (int m = 0; m < total_m; ++m) {
                int tmp = m; u64 cn[6];
                for (int i = 0; i < 6; ++i) { cn[i] = c[i] + B_prev * (u64)(tmp % ell); tmp /= ell; }
                bool ok = true;
                for (const auto& f2 : L.local2d_f) if (!f2.check(cn)) { ok = false; break; }
                if (!ok) continue;
                for (const auto& fc : L.extra_f) if (!fc.is_ok_raw(cn)) { ok = false; break; }
                if (!ok) continue;
                loc_cnt[s]++;
                if (s + 1 < (int)chain.size()) self(self, s + 1, cn, loc_cnt);
            }
            return;
        }

        uint8_t A_vals[6][48]; int A_len[6];
        for (int j = 0; j < 6; ++j) {
            u64 msk = L.basis_f[j].allowed_mask(c);
            if (msk == 0) return;
            int len = 0;
            while (msk) { int t = __builtin_ctzll(msk); A_vals[j][len++] = (uint8_t)t; msk &= msk - 1; }
            A_len[j] = len;
        }
        const int n_pre = L.n_pre;
        u64 pre_masks[MAX_PRE];
        for (int k = 0; k < n_pre; ++k) {
            u64 pm = L.extra_f[k].allowed_mask(c);
            if (pm == 0) return;
            pre_masks[k] = pm;
        }

        // Incremental sums for first 4 extra filters (zero idiv!)
        const uint8_t (*pb)[6] = L.pre_b;
        for (int i0 = 0; i0 < A_len[0]; ++i0) {
            int t0 = A_vals[0][i0];
            int p0_0 = pb[0][0]*t0, p1_0 = pb[1][0]*t0, p2_0 = pb[2][0]*t0, p3_0 = pb[3][0]*t0;
        for (int i1 = 0; i1 < A_len[1]; ++i1) {
            int t1 = A_vals[1][i1];
            int p0_1 = p0_0 + pb[0][1]*t1, p1_1 = p1_0 + pb[1][1]*t1, p2_1 = p2_0 + pb[2][1]*t1, p3_1 = p3_0 + pb[3][1]*t1;
        for (int i2 = 0; i2 < A_len[2]; ++i2) {
            int t2 = A_vals[2][i2];
            int p0_2 = mod_ell[p0_1 + pb[0][2]*t2], p1_2 = mod_ell[p1_1 + pb[1][2]*t2];
            int p2_2 = mod_ell[p2_1 + pb[2][2]*t2], p3_2 = mod_ell[p3_1 + pb[3][2]*t2];
        for (int i3 = 0; i3 < A_len[3]; ++i3) {
            int t3 = A_vals[3][i3];
            int p0_3 = p0_2 + pb[0][3]*t3, p1_3 = p1_2 + pb[1][3]*t3, p2_3 = p2_2 + pb[2][3]*t3, p3_3 = p3_2 + pb[3][3]*t3;
        for (int i4 = 0; i4 < A_len[4]; ++i4) {
            int t4 = A_vals[4][i4];
            int p0_4 = mod_ell[p0_3 + pb[0][4]*t4], p1_4 = mod_ell[p1_3 + pb[1][4]*t4];
            int p2_4 = mod_ell[p2_3 + pb[2][4]*t4], p3_4 = mod_ell[p3_3 + pb[3][4]*t4];
        for (int i5 = 0; i5 < A_len[5]; ++i5) {
            int t5 = A_vals[5][i5];
            if (n_pre > 0 && !((pre_masks[0] >> mod_ell[p0_4 + pb[0][5]*t5]) & 1ULL)) continue;
            if (n_pre > 1 && !((pre_masks[1] >> mod_ell[p1_4 + pb[1][5]*t5]) & 1ULL)) continue;
            if (n_pre > 2 && !((pre_masks[2] >> mod_ell[p2_4 + pb[2][5]*t5]) & 1ULL)) continue;
            if (n_pre > 3 && !((pre_masks[3] >> mod_ell[p3_4 + pb[3][5]*t5]) & 1ULL)) continue;
            bool ok = true;
            for (int k = 4; k < n_pre; ++k) {
                int s_lo = mod_ell[pb[k][0]*t0 + pb[k][1]*t1 + pb[k][2]*t2];
                int idx = mod_ell[s_lo + pb[k][3]*t3 + pb[k][4]*t4 + pb[k][5]*t5];
                if (!((pre_masks[k] >> idx) & 1ULL)) { ok = false; break; }
            }
            if (!ok) continue;
            u64 cn[6];
            for (int i = 0; i < 6; ++i) {
                int s_lo = mod_ell[L.M_inv[i][0]*t0 + L.M_inv[i][1]*t1 + L.M_inv[i][2]*t2];
                int di = mod_ell[s_lo + L.M_inv[i][3]*t3 + L.M_inv[i][4]*t4 + L.M_inv[i][5]*t5];
                cn[i] = c[i] + B_prev * (u64)di;
            }
            for (const auto& f2 : L.local2d_f) if (!f2.check(cn)) { ok = false; break; }
            if (!ok) continue;
            for (size_t k = n_pre; k < L.extra_f.size(); ++k) if (!L.extra_f[k].is_ok_raw(cn)) { ok = false; break; }
            if (!ok) continue;
            loc_cnt[s]++;
            if (s + 1 < (int)chain.size()) self(self, s + 1, cn, loc_cnt);
        }}}}}}
    };

    #pragma omp parallel
    {
        u64 loc_cnt[16] = {0};
        #pragma omp for schedule(dynamic, 16)
        for (size_t ci = range_start; ci < range_end; ++ci) {
            dfs(dfs, BFS_STEPS, cosets[ci].data(), loc_cnt);
            size_t done = ++parents_done;
            if ((mode == "--full" || mode == "--range") && (done % 4000 == 0 || done == total_parents)) {
                double el = chrono::duration<double>(chrono::steady_clock::now() - t_dfs0).count();
                double pct = 100.0 * (double)done / (double)total_parents;
                double eta = (el / max(1e-6, pct)) * (100.0 - pct);
                #pragma omp critical
                cout << "  [DFS] " << done << "/" << total_parents << " (" << fixed << setprecision(1) << pct
                     << "%) | el=" << el << "s | ETA=" << eta << "s\n" << flush;
            }
        }
        for (size_t s = BFS_STEPS; s < chain.size(); ++s) dfs_counts[s].fetch_add(loc_cnt[s]);
    }

    auto t_end = chrono::steady_clock::now();
    double dfs_secs = chrono::duration<double>(t_end - t_dfs0).count();
    double scale = (double)cosets.size() / (double)total_parents;
    cout << "\n================ TURBO LIVE RESULTS (" << mode << ", scale=" << fixed << setprecision(2) << scale << "x) ================\n";
    for (size_t s = 0; s < chain.size(); ++s) {
        u64 cnt = (s < (size_t)BFS_STEPS) ? level_counts[s] : dfs_counts[s].load();
        double est = (s < (size_t)BFS_STEPS) ? (double)cnt : (double)cnt * scale;
        cout << "Step " << setw(2) << (s+1) << " (*" << setw(2) << levels[s].ell << ") B="
             << setw(10) << levels[s].B_cur << " : raw=" << setw(12) << cnt
             << " | proj=" << setw(13) << (u64)est
             << " (log10=" << setprecision(3) << (est > 0 ? log10(est) : -99.0) << ")\n";
    }
    cout << "DFS time: " << setprecision(2) << dfs_secs << "s | Projected FULL DFS time: " << (dfs_secs * scale) << "s\n";
    if (!out_json.empty()) {
        ofstream jf(out_json);
        jf << "{\n";
        jf << "  \"range_start\": " << range_start << ", \"range_end\": " << range_end << ", \"total_b24\": " << cosets.size() << ",\n";
        jf << "  \"dfs_secs\": " << fixed << setprecision(3) << dfs_secs << ",\n";
        jf << "  \"counts\": [";
        for (size_t s = 0; s < chain.size(); ++s) {
            u64 cnt = (s < (size_t)BFS_STEPS) ? level_counts[s] : dfs_counts[s].load();
            jf << cnt << (s + 1 < chain.size() ? ", " : "");
        }
        jf << "]\n}\n";
        jf.close();
        cout << "Wrote " << out_json << "\n";
    }
    if ((mode == "--full" || mode == "--range") && dfs_counts[chain.size() - 1].load() == 0) {
        cout << "\n*** CHUNK/RUN FINISHED WITH 0 SURVIVING COSETS AT B = 44,324,280! ***\n";
    }
    return 0;
}
