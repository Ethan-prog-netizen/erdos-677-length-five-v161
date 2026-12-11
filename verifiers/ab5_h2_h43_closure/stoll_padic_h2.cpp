#include <bits/stdc++.h>
using namespace std;
using i64 = int64_t;
using u64 = uint64_t;
using i128 = __int128_t;

struct Term { i64 c; int e0, e1, e2, e3; };

static const vector<Term> T_K = {{1024LL,4,0,0,0}, {14400LL,3,1,0,0}, {6400LL,3,0,1,0}, {-144LL,3,0,0,1}, {4608LL,2,1,1,0}, {-64LL,2,1,0,1}, {10752LL,2,0,2,0}, {-4608LL,1,3,0,0}, {-1504LL,1,2,1,0}, {1152LL,1,1,2,0}, {200LL,1,1,1,1}, {6400LL,1,0,3,0}, {-4LL,1,0,1,2}, {-1296LL,0,4,0,0}, {-1152LL,0,3,1,0}, {1LL,0,2,0,2}, {3600LL,0,1,3,0}, {-64LL,0,1,2,1}, {1024LL,0,0,4,0}, {-36LL,0,0,3,1}};
static const vector<Term> T_dK_0 = {{4096LL,3,0,0,0}, {43200LL,2,1,0,0}, {19200LL,2,0,1,0}, {-432LL,2,0,0,1}, {9216LL,1,1,1,0}, {-128LL,1,1,0,1}, {21504LL,1,0,2,0}, {-4608LL,0,3,0,0}, {-1504LL,0,2,1,0}, {1152LL,0,1,2,0}, {200LL,0,1,1,1}, {6400LL,0,0,3,0}, {-4LL,0,0,1,2}};
static const vector<Term> T_dK_1 = {{14400LL,3,0,0,0}, {4608LL,2,0,1,0}, {-64LL,2,0,0,1}, {-13824LL,1,2,0,0}, {-3008LL,1,1,1,0}, {1152LL,1,0,2,0}, {200LL,1,0,1,1}, {-5184LL,0,3,0,0}, {-3456LL,0,2,1,0}, {2LL,0,1,0,2}, {3600LL,0,0,3,0}, {-64LL,0,0,2,1}};
static const vector<Term> T_dK_2 = {{6400LL,3,0,0,0}, {4608LL,2,1,0,0}, {21504LL,2,0,1,0}, {-1504LL,1,2,0,0}, {2304LL,1,1,1,0}, {200LL,1,1,0,1}, {19200LL,1,0,2,0}, {-4LL,1,0,0,2}, {-1152LL,0,3,0,0}, {10800LL,0,1,2,0}, {-128LL,0,1,1,1}, {4096LL,0,0,3,0}, {-108LL,0,0,2,1}};
static const vector<Term> T_dK_3 = {{-144LL,3,0,0,0}, {-64LL,2,1,0,0}, {200LL,1,1,1,0}, {-8LL,1,0,1,1}, {2LL,0,2,0,1}, {-64LL,0,1,2,0}, {-36LL,0,0,3,0}};
static const vector<Term> T_D_0 = {{-108LL,0,0,2,2}, {8192LL,0,0,3,1}, {-230400LL,0,0,4,0}, {-128LL,0,1,1,2}, {21600LL,0,1,2,1}, {-492544LL,0,1,3,0}, {-213696LL,0,2,2,0}, {-2304LL,0,3,0,1}, {-34816LL,0,3,1,0}, {147456LL,0,4,0,0}, {4LL,1,0,0,3}, {12800LL,1,0,2,1}, {-774144LL,1,0,3,0}, {-6912LL,1,1,1,1}, {-428032LL,1,1,2,0}, {-19648LL,1,2,0,1}, {101376LL,1,2,1,0}, {1036800LL,1,3,0,0}, {-8192LL,2,0,1,1}, {-101376LL,2,0,2,0}, {-36864LL,2,1,0,1}, {409600LL,2,1,1,0}, {1032192LL,2,2,0,0}, {-12800LL,3,0,0,1}, {1695744LL,3,0,1,0}, {96256LL,3,1,0,0}, {1253376LL,4,0,0,0}};
static const vector<Term> T_D_1 = {{128LL,0,0,2,2}, {-21600LL,0,0,3,1}, {451072LL,0,0,4,0}, {4LL,0,1,0,3}, {-38400LL,0,1,2,1}, {1680768LL,0,1,3,0}, {2304LL,0,2,1,1}, {462848LL,0,2,2,0}, {4096LL,0,3,0,1}, {-165888LL,0,3,1,0}, {-518400LL,0,4,0,0}, {-1200LL,1,0,1,2}, {-4608LL,1,0,2,1}, {1804288LL,1,0,3,0}, {832LL,1,1,1,1}, {2331648LL,1,1,2,0}, {9216LL,1,2,0,1}, {1881600LL,1,2,1,0}, {-1769472LL,1,3,0,0}, {128LL,2,0,0,2}, {-18432LL,2,0,1,1}, {2457600LL,2,0,2,0}, {-38400LL,2,1,0,1}, {4902912LL,2,1,1,0}, {462848LL,2,2,0,0}, {-86400LL,3,0,0,1}, {1804288LL,3,0,1,0}, {6723072LL,3,1,0,0}, {1073152LL,4,0,0,0}};
static const vector<Term> T_D_2 = {{4LL,0,0,1,3}, {-12800LL,0,0,3,1}, {313344LL,0,0,4,0}, {-9216LL,0,1,2,1}, {96256LL,0,1,3,0}, {-19648LL,0,2,1,1}, {672768LL,0,2,2,0}, {-9216LL,0,3,0,1}, {1036800LL,0,3,1,0}, {36864LL,0,4,0,0}, {-8192LL,1,0,2,1}, {-129024LL,1,0,3,0}, {-128LL,1,1,0,2}, {-27648LL,1,1,1,1}, {409600LL,1,1,2,0}, {2617344LL,1,2,1,0}, {-34816LL,1,3,0,0}, {-432LL,2,0,0,2}, {12800LL,2,0,1,1}, {-2617344LL,2,0,2,0}, {86400LL,2,1,0,1}, {-428032LL,2,1,1,0}, {-854784LL,2,2,0,0}, {8192LL,3,0,0,1}, {-3096576LL,3,0,1,0}, {-1736704LL,3,1,0,0}, {-921600LL,4,0,0,0}};
static const vector<Term> T_D_3 = {{1LL,0,0,0,4}, {6400LL,0,0,2,2}, {-626688LL,0,0,3,1}, {8308736LL,0,0,4,0}, {2304LL,0,1,1,2}, {-227328LL,0,1,2,1}, {5308416LL,0,1,3,0}, {-820224LL,0,2,1,1}, {32763904LL,0,2,2,0}, {-518400LL,0,3,0,1}, {35463168LL,0,3,1,0}, {6087424LL,0,4,0,0}, {15552LL,1,0,1,2}, {-755712LL,1,0,2,1}, {-17416192LL,1,0,3,0}, {9216LL,1,1,0,2}, {-3520000LL,1,1,1,1}, {60235776LL,1,1,2,0}, {-1069056LL,1,2,0,1}, {176753664LL,1,2,1,0}, {31260672LL,1,3,0,0}, {6400LL,2,0,0,2}, {-1916928LL,2,0,1,1}, {-60407808LL,2,0,2,0}, {-227328LL,2,1,0,1}, {130351104LL,2,1,1,0}, {52670464LL,2,2,0,0}, {-2506752LL,3,0,0,1}, {22396928LL,3,0,1,0}, {56623104LL,3,1,0,0}, {70516736LL,4,0,0,0}};
static const vector<Term> T_dD_0_0 = {{4LL,0,0,0,3}, {12800LL,0,0,2,1}, {-774144LL,0,0,3,0}, {-6912LL,0,1,1,1}, {-428032LL,0,1,2,0}, {-19648LL,0,2,0,1}, {101376LL,0,2,1,0}, {1036800LL,0,3,0,0}, {-16384LL,1,0,1,1}, {-202752LL,1,0,2,0}, {-73728LL,1,1,0,1}, {819200LL,1,1,1,0}, {2064384LL,1,2,0,0}, {-38400LL,2,0,0,1}, {5087232LL,2,0,1,0}, {288768LL,2,1,0,0}, {5013504LL,3,0,0,0}};
static const vector<Term> T_dD_0_1 = {{-128LL,0,0,1,2}, {21600LL,0,0,2,1}, {-492544LL,0,0,3,0}, {-427392LL,0,1,2,0}, {-6912LL,0,2,0,1}, {-104448LL,0,2,1,0}, {589824LL,0,3,0,0}, {-6912LL,1,0,1,1}, {-428032LL,1,0,2,0}, {-39296LL,1,1,0,1}, {202752LL,1,1,1,0}, {3110400LL,1,2,0,0}, {-36864LL,2,0,0,1}, {409600LL,2,0,1,0}, {2064384LL,2,1,0,0}, {96256LL,3,0,0,0}};
static const vector<Term> T_dD_0_2 = {{-216LL,0,0,1,2}, {24576LL,0,0,2,1}, {-921600LL,0,0,3,0}, {-128LL,0,1,0,2}, {43200LL,0,1,1,1}, {-1477632LL,0,1,2,0}, {-427392LL,0,2,1,0}, {-34816LL,0,3,0,0}, {25600LL,1,0,1,1}, {-2322432LL,1,0,2,0}, {-6912LL,1,1,0,1}, {-856064LL,1,1,1,0}, {101376LL,1,2,0,0}, {-8192LL,2,0,0,1}, {-202752LL,2,0,1,0}, {409600LL,2,1,0,0}, {1695744LL,3,0,0,0}};
static const vector<Term> T_dD_0_3 = {{-216LL,0,0,2,1}, {8192LL,0,0,3,0}, {-256LL,0,1,1,1}, {21600LL,0,1,2,0}, {-2304LL,0,3,0,0}, {12LL,1,0,0,2}, {12800LL,1,0,2,0}, {-6912LL,1,1,1,0}, {-19648LL,1,2,0,0}, {-8192LL,2,0,1,0}, {-36864LL,2,1,0,0}, {-12800LL,3,0,0,0}};
static const vector<Term> T_dD_1_0 = {{-1200LL,0,0,1,2}, {-4608LL,0,0,2,1}, {1804288LL,0,0,3,0}, {832LL,0,1,1,1}, {2331648LL,0,1,2,0}, {9216LL,0,2,0,1}, {1881600LL,0,2,1,0}, {-1769472LL,0,3,0,0}, {256LL,1,0,0,2}, {-36864LL,1,0,1,1}, {4915200LL,1,0,2,0}, {-76800LL,1,1,0,1}, {9805824LL,1,1,1,0}, {925696LL,1,2,0,0}, {-259200LL,2,0,0,1}, {5412864LL,2,0,1,0}, {20169216LL,2,1,0,0}, {4292608LL,3,0,0,0}};
static const vector<Term> T_dD_1_1 = {{4LL,0,0,0,3}, {-38400LL,0,0,2,1}, {1680768LL,0,0,3,0}, {4608LL,0,1,1,1}, {925696LL,0,1,2,0}, {12288LL,0,2,0,1}, {-497664LL,0,2,1,0}, {-2073600LL,0,3,0,0}, {832LL,1,0,1,1}, {2331648LL,1,0,2,0}, {18432LL,1,1,0,1}, {3763200LL,1,1,1,0}, {-5308416LL,1,2,0,0}, {-38400LL,2,0,0,1}, {4902912LL,2,0,1,0}, {925696LL,2,1,0,0}, {6723072LL,3,0,0,0}};
static const vector<Term> T_dD_1_2 = {{256LL,0,0,1,2}, {-64800LL,0,0,2,1}, {1804288LL,0,0,3,0}, {-76800LL,0,1,1,1}, {5042304LL,0,1,2,0}, {2304LL,0,2,0,1}, {925696LL,0,2,1,0}, {-165888LL,0,3,0,0}, {-1200LL,1,0,0,2}, {-9216LL,1,0,1,1}, {5412864LL,1,0,2,0}, {832LL,1,1,0,1}, {4663296LL,1,1,1,0}, {1881600LL,1,2,0,0}, {-18432LL,2,0,0,1}, {4915200LL,2,0,1,0}, {4902912LL,2,1,0,0}, {1804288LL,3,0,0,0}};
static const vector<Term> T_dD_1_3 = {{256LL,0,0,2,1}, {-21600LL,0,0,3,0}, {12LL,0,1,0,2}, {-38400LL,0,1,2,0}, {2304LL,0,2,1,0}, {4096LL,0,3,0,0}, {-2400LL,1,0,1,1}, {-4608LL,1,0,2,0}, {832LL,1,1,1,0}, {9216LL,1,2,0,0}, {256LL,2,0,0,1}, {-18432LL,2,0,1,0}, {-38400LL,2,1,0,0}, {-86400LL,3,0,0,0}};
static const vector<Term> T_dD_2_0 = {{-8192LL,0,0,2,1}, {-129024LL,0,0,3,0}, {-128LL,0,1,0,2}, {-27648LL,0,1,1,1}, {409600LL,0,1,2,0}, {2617344LL,0,2,1,0}, {-34816LL,0,3,0,0}, {-864LL,1,0,0,2}, {25600LL,1,0,1,1}, {-5234688LL,1,0,2,0}, {172800LL,1,1,0,1}, {-856064LL,1,1,1,0}, {-1709568LL,1,2,0,0}, {24576LL,2,0,0,1}, {-9289728LL,2,0,1,0}, {-5210112LL,2,1,0,0}, {-3686400LL,3,0,0,0}};
static const vector<Term> T_dD_2_1 = {{-9216LL,0,0,2,1}, {96256LL,0,0,3,0}, {-39296LL,0,1,1,1}, {1345536LL,0,1,2,0}, {-27648LL,0,2,0,1}, {3110400LL,0,2,1,0}, {147456LL,0,3,0,0}, {-128LL,1,0,0,2}, {-27648LL,1,0,1,1}, {409600LL,1,0,2,0}, {5234688LL,1,1,1,0}, {-104448LL,1,2,0,0}, {86400LL,2,0,0,1}, {-428032LL,2,0,1,0}, {-1709568LL,2,1,0,0}, {-1736704LL,3,0,0,0}};
static const vector<Term> T_dD_2_2 = {{4LL,0,0,0,3}, {-38400LL,0,0,2,1}, {1253376LL,0,0,3,0}, {-18432LL,0,1,1,1}, {288768LL,0,1,2,0}, {-19648LL,0,2,0,1}, {1345536LL,0,2,1,0}, {1036800LL,0,3,0,0}, {-16384LL,1,0,1,1}, {-387072LL,1,0,2,0}, {-27648LL,1,1,0,1}, {819200LL,1,1,1,0}, {2617344LL,1,2,0,0}, {12800LL,2,0,0,1}, {-5234688LL,2,0,1,0}, {-428032LL,2,1,0,0}, {-3096576LL,3,0,0,0}};
static const vector<Term> T_dD_2_3 = {{12LL,0,0,1,2}, {-12800LL,0,0,3,0}, {-9216LL,0,1,2,0}, {-19648LL,0,2,1,0}, {-9216LL,0,3,0,0}, {-8192LL,1,0,2,0}, {-256LL,1,1,0,1}, {-27648LL,1,1,1,0}, {-864LL,2,0,0,1}, {12800LL,2,0,1,0}, {86400LL,2,1,0,0}, {8192LL,3,0,0,0}};
static const vector<Term> T_dD_3_0 = {{15552LL,0,0,1,2}, {-755712LL,0,0,2,1}, {-17416192LL,0,0,3,0}, {9216LL,0,1,0,2}, {-3520000LL,0,1,1,1}, {60235776LL,0,1,2,0}, {-1069056LL,0,2,0,1}, {176753664LL,0,2,1,0}, {31260672LL,0,3,0,0}, {12800LL,1,0,0,2}, {-3833856LL,1,0,1,1}, {-120815616LL,1,0,2,0}, {-454656LL,1,1,0,1}, {260702208LL,1,1,1,0}, {105340928LL,1,2,0,0}, {-7520256LL,2,0,0,1}, {67190784LL,2,0,1,0}, {169869312LL,2,1,0,0}, {282066944LL,3,0,0,0}};
static const vector<Term> T_dD_3_1 = {{2304LL,0,0,1,2}, {-227328LL,0,0,2,1}, {5308416LL,0,0,3,0}, {-1640448LL,0,1,1,1}, {65527808LL,0,1,2,0}, {-1555200LL,0,2,0,1}, {106389504LL,0,2,1,0}, {24349696LL,0,3,0,0}, {9216LL,1,0,0,2}, {-3520000LL,1,0,1,1}, {60235776LL,1,0,2,0}, {-2138112LL,1,1,0,1}, {353507328LL,1,1,1,0}, {93782016LL,1,2,0,0}, {-227328LL,2,0,0,1}, {130351104LL,2,0,1,0}, {105340928LL,2,1,0,0}, {56623104LL,3,0,0,0}};
static const vector<Term> T_dD_3_2 = {{12800LL,0,0,1,2}, {-1880064LL,0,0,2,1}, {33234944LL,0,0,3,0}, {2304LL,0,1,0,2}, {-454656LL,0,1,1,1}, {15925248LL,0,1,2,0}, {-820224LL,0,2,0,1}, {65527808LL,0,2,1,0}, {35463168LL,0,3,0,0}, {15552LL,1,0,0,2}, {-1511424LL,1,0,1,1}, {-52248576LL,1,0,2,0}, {-3520000LL,1,1,0,1}, {120471552LL,1,1,1,0}, {176753664LL,1,2,0,0}, {-1916928LL,2,0,0,1}, {-120815616LL,2,0,1,0}, {130351104LL,2,1,0,0}, {22396928LL,3,0,0,0}};
static const vector<Term> T_dD_3_3 = {{4LL,0,0,0,3}, {12800LL,0,0,2,1}, {-626688LL,0,0,3,0}, {4608LL,0,1,1,1}, {-227328LL,0,1,2,0}, {-820224LL,0,2,1,0}, {-518400LL,0,3,0,0}, {31104LL,1,0,1,1}, {-755712LL,1,0,2,0}, {18432LL,1,1,0,1}, {-3520000LL,1,1,1,0}, {-1069056LL,1,2,0,0}, {12800LL,2,0,0,1}, {-1916928LL,2,0,1,0}, {-227328LL,2,1,0,0}, {-2506752LL,3,0,0,0}};
static const vector<Term>* ARR_dK[4] = {&T_dK_0, &T_dK_1, &T_dK_2, &T_dK_3};
static const vector<Term>* ARR_D[4] = {&T_D_0, &T_D_1, &T_D_2, &T_D_3};
static const vector<Term>* ARR_dD[4][4] = {{&T_dD_0_0, &T_dD_0_1, &T_dD_0_2, &T_dD_0_3}, {&T_dD_1_0, &T_dD_1_1, &T_dD_1_2, &T_dD_1_3}, {&T_dD_2_0, &T_dD_2_1, &T_dD_2_2, &T_dD_2_3}, {&T_dD_3_0, &T_dD_3_1, &T_dD_3_2, &T_dD_3_3}};

// Fast exact mod 2^bits polynomial evaluation using uint64_t (exact for bits <= 64!)
static inline u64 eval_poly_p2(const vector<Term> &T, u64 k0, u64 k1, u64 k2, u64 k3, int bits) {
    u64 p0[5], p1[5], p2[5], p3[5];
    p0[0]=p1[0]=p2[0]=p3[0]=1;
    for (int i=1; i<=4; i++) {
        p0[i] = p0[i-1]*k0;
        p1[i] = p1[i-1]*k1;
        p2[i] = p2[i-1]*k2;
        p3[i] = p3[i-1]*k3;
    }
    u64 s = 0;
    for (const auto &t : T) {
        s += (u64)t.c * p0[t.e0] * p1[t.e1] * p2[t.e2] * p3[t.e3];
    }
    if (bits >= 64) return s;
    return s & ((1ULL << bits) - 1ULL);
}

static inline int val_2(u64 x, int cap) {
    if (x == 0) return cap;
    int c = __builtin_ctzll(x);
    return c < cap ? c : cap;
}

static inline u64 inv_mod_2k(u64 a, int bits) {
    u64 inv = 1;
    for (int i = 0; i < 6; i++) inv *= (2ULL - a * inv);
    if (bits >= 64) return inv;
    return inv & ((1ULL << bits) - 1ULL);
}

static inline i128 eval_poly(const vector<Term> &T, i128 k0, i128 k1, i128 k2, i128 k3, i128 mod) {
    i128 p0[5], p1[5], p2[5], p3[5];
    p0[0]=p1[0]=p2[0]=p3[0]=1;
    for (int i=1; i<=4; i++) {
        p0[i] = (p0[i-1]*k0) % mod;
        p1[i] = (p1[i-1]*k1) % mod;
        p2[i] = (p2[i-1]*k2) % mod;
        p3[i] = (p3[i-1]*k3) % mod;
    }
    i128 s = 0;
    for (const auto &t : T) {
        i128 m1 = (p0[t.e0] * p1[t.e1]) % mod;
        i128 m2 = (p2[t.e2] * p3[t.e3]) % mod;
        i128 prod = (m1 * m2) % mod;
        i128 cmod = (i128)t.c % mod;
        s = (s + cmod * prod) % mod;
    }
    if (s < 0) s += mod;
    return s;
}

static inline int val_p(i128 x, i64 p, int cap) {
    if (x == 0) return cap;
    int c = 0;
    while (c < cap && x % p == 0) { x /= p; c++; }
    return c;
}

static inline i64 mod_pow(i64 a, i64 e, i64 m) {
    i128 r = 1, b = a % m;
    while (e > 0) {
        if (e & 1) r = (r * b) % m;
        b = (b * b) % m;
        e >>= 1;
    }
    return (i64)r;
}

static inline i64 inv_mod_pk(i64 a, i64 pk, i64 p) {
    a %= pk; if (a < 0) a += pk;
    i64 inv = mod_pow(a % p, p - 2, p);
    for (int it = 0; it < 12; it++) {
        i128 prod = (i128)a * inv % pk;
        inv = (i64)((i128)inv * ((2 - prod + pk) % pk) % pk);
    }
    return inv;
}

static inline int sqrt_mod_p(i64 a, i64 p, i64 &r1, i64 &r2) {
    a %= p; if (a < 0) a += p;
    if (a == 0) { r1 = 0; return 1; }
    if (mod_pow(a, (p - 1) / 2, p) != 1) return 0;
    if (p % 4 == 3) { r1 = mod_pow(a, (p + 1) / 4, p); r2 = (p - r1) % p; return 2; }
    i64 q = p - 1; int s = 0;
    while ((q & 1) == 0) { q >>= 1; s++; }
    i64 z = 2;
    while (mod_pow(z, (p - 1) / 2, p) != p - 1) z++;
    int m = s;
    i64 c = mod_pow(z, q, p), t = mod_pow(a, q, p), R = mod_pow(a, (q + 1) / 2, p);
    while (t != 1) {
        int i = 1; i64 tmp = (i128)t * t % p;
        while (tmp != 1) { tmp = (i128)tmp * tmp % p; i++; }
        i64 b = mod_pow(c, 1LL << (m - i - 1), p);
        m = i; c = (i128)b * b % p; t = (i128)t * c % p; R = (i128)R * b % p;
    }
    r1 = R; r2 = (p - R) % p; return 2;
}

static inline void canonicalize_proj(i64 k[4], i64 p, i64 pk, int &chart, i64 out[4]) {
    chart = -1;
    for (int i = 0; i < 4; i++) if (k[i] % p != 0) { chart = i; break; }
    assert(chart >= 0);
    i64 inv = inv_mod_pk(k[chart], pk, p);
    for (int i = 0; i < 4; i++) out[i] = (i64)((i128)k[i] * inv % pk);
}

struct Leaf {
    i64 k[4];
    int m, v_upper, chart;
    int img_chart;
    i64 img_k[4];
};

struct PrimeResult {
    i64 p;
    int max_v, max_depth;
    long long nodes_visited, leaves_count;
    double static_cp, dynamic_mu_p;
    int extra_refinement;
};

// Dedicated ultra-fast uint64_t bitmask Stoll (2002) tree for p = 2!
PrimeResult run_stoll_p2(int extra_refinement, int max_depth_cap) {
    assert(2 * max_depth_cap <= 62);
    vector<Leaf> leaves;
    long long nodes = 0;
    int max_v = 0, max_depth = 0;
    struct Node { int chart; int m; u64 k[4]; };
    vector<Node> st;

    for (int ch = 0; ch < 4; ch++) {
        u64 rmin[4], rmax[4];
        for (int i = 0; i < 4; i++) {
            if (i < ch) { rmin[i] = 0; rmax[i] = 0; }
            else if (i == ch) { rmin[i] = 1; rmax[i] = 1; }
            else { rmin[i] = 0; rmax[i] = 1; }
        }
        for (u64 a0 = rmin[0]; a0 <= rmax[0]; a0++)
        for (u64 a1 = rmin[1]; a1 <= rmax[1]; a1++)
        for (u64 a2 = rmin[2]; a2 <= rmax[2]; a2++)
        for (u64 a3 = rmin[3]; a3 <= rmax[3]; a3++)
            st.push_back({ch, 1, {a0, a1, a2, a3}});
    }

    while (!st.empty()) {
        Node cur = st.back(); st.pop_back();
        nodes++;
        int m = cur.m;

        // 1. Exact Taylor K-pruning
        int min_vgK = m;
        for (int i = 0; i < 4; i++) {
            if (i == cur.chart) continue;
            u64 gv = eval_poly_p2(*ARR_dK[i], cur.k[0], cur.k[1], cur.k[2], cur.k[3], m);
            min_vgK = min(min_vgK, val_2(gv, m));
        }
        int E_K = m + min_vgK;
        if (eval_poly_p2(T_K, cur.k[0], cur.k[1], cur.k[2], cur.k[3], E_K) != 0) continue;

        // 2. Exact Taylor delta-termination
        int E_d[4], min_E_d = 2 * m;
        for (int j = 0; j < 4; j++) {
            int min_vg = m;
            for (int i = 0; i < 4; i++) {
                if (i == cur.chart) continue;
                u64 dval = eval_poly_p2(*ARR_dD[j][i], cur.k[0], cur.k[1], cur.k[2], cur.k[3], m);
                min_vg = min(min_vg, val_2(dval, m));
            }
            E_d[j] = m + min_vg;
            if (E_d[j] < min_E_d) min_E_d = E_d[j];
        }

        u64 dv[4];
        int v_cert = 1000000;
        for (int j = 0; j < 4; j++) {
            dv[j] = eval_poly_p2(*ARR_D[j], cur.k[0], cur.k[1], cur.k[2], cur.k[3], E_d[j]);
            int vj = val_2(dv[j], E_d[j]);
            if (vj < E_d[j] && vj < v_cert) v_cert = vj;
        }

        bool can_term = (extra_refinement == 0)
            ? (v_cert < 1000000)
            : (v_cert < 1000000 && v_cert + extra_refinement <= min_E_d);

        if (can_term) {
            if (v_cert > max_v) max_v = v_cert;
            if (m > max_depth) max_depth = m;
            Leaf lf;
            for (int i = 0; i < 4; i++) lf.k[i] = (i64)cur.k[i];
            lf.m = m; lf.v_upper = v_cert; lf.chart = cur.chart;
            if (extra_refinement >= 1) {
                u64 mask_r = (1ULL << extra_refinement) - 1ULL;
                u64 raw_img[4];
                int ich = -1;
                for (int j = 0; j < 4; j++) {
                    raw_img[j] = (dv[j] >> v_cert) & mask_r;
                    if (ich < 0 && (raw_img[j] & 1ULL)) ich = j;
                }
                assert(ich >= 0);
                u64 inv = inv_mod_2k(raw_img[ich], extra_refinement);
                lf.img_chart = ich;
                for (int j = 0; j < 4; j++) lf.img_k[j] = (i64)((raw_img[j] * inv) & mask_r);
            } else lf.img_chart = -1;
            leaves.push_back(lf);
            continue;
        }

        if (m >= max_depth_cap) {
            cerr << "ERROR: p=2 exceeded max_depth_cap=" << max_depth_cap
                 << " k=(" << cur.k[0] << "," << cur.k[1] << "," << cur.k[2] << "," << cur.k[3] << ")\n";
            exit(2);
        }

        u64 step = 1ULL << m;
        int fi[3], c = 0;
        for (int i = 0; i < 4; i++) if (i != cur.chart) fi[c++] = i;
        for (u64 d0 = 0; d0 < 2; d0++)
        for (u64 d1 = 0; d1 < 2; d1++)
        for (u64 d2 = 0; d2 < 2; d2++) {
            Node nxt = cur;
            nxt.m = m + 1;
            nxt.k[fi[0]] += d0 * step;
            nxt.k[fi[1]] += d1 * step;
            nxt.k[fi[2]] += d2 * step;
            st.push_back(nxt);
        }
    }

    double logp = log(2.0);
    double static_cp = (double)max_v * logp / 3.0;
    double dyn_mu = static_cp;

    if (extra_refinement >= 1 && !leaves.empty()) {
        u64 pr = 1ULL << extra_refinement;
        u64 mask_r = pr - 1ULL;
        auto make_key = [&](int ch, const i64 k[4]) -> uint64_t {
            uint64_t key = (uint64_t)ch;
            for (int i = 0; i < 4; i++) if (i != ch) key = (key << extra_refinement) | ((u64)k[i] & mask_r);
            return key;
        };
        unordered_map<uint64_t, vector<int>> buckets;
        buckets.reserve(leaves.size() * 2);
        for (int idx = 0; idx < (int)leaves.size(); idx++) {
            const auto &lf = leaves[idx];
            if (lf.m >= extra_refinement) {
                buckets[make_key(lf.chart, lf.k)].push_back(idx);
            } else {
                int diff = extra_refinement - lf.m;
                i64 pm = 1LL << lf.m, cnt = 1LL << diff;
                int fi[3], c = 0;
                for (int i = 0; i < 4; i++) if (i != lf.chart) fi[c++] = i;
                for (i64 d0 = 0; d0 < cnt; d0++)
                for (i64 d1 = 0; d1 < cnt; d1++)
                for (i64 d2 = 0; d2 < cnt; d2++) {
                    i64 kk[4] = {lf.k[0], lf.k[1], lf.k[2], lf.k[3]};
                    kk[fi[0]] += d0 * pm; kk[fi[1]] += d1 * pm; kk[fi[2]] += d2 * pm;
                    buckets[make_key(lf.chart, kk)].push_back(idx);
                }
            }
        }
        int N = (int)leaves.size();
        vector<double> M(N, (double)max_v / 3.0), M_next(N);
        for (int iter = 0; iter < 60; iter++) {
            unordered_map<uint64_t, double> bmax;
            bmax.reserve(buckets.size() * 2);
            for (const auto &kv : buckets) {
                double mx = 0.0;
                for (int idx : kv.second) if (M[idx] > mx) mx = M[idx];
                bmax[kv.first] = mx;
            }
            double max_diff = 0.0;
            for (int idx = 0; idx < N; idx++) {
                uint64_t ikey = make_key(leaves[idx].img_chart, leaves[idx].img_k);
                auto it = bmax.find(ikey);
                double nxt_val = (it == bmax.end()) ? 0.0 : ((double)leaves[idx].v_upper + it->second) * 0.25;
                max_diff = max(max_diff, fabs(nxt_val - M[idx]));
                M_next[idx] = nxt_val;
            }
            M.swap(M_next);
            if (max_diff < 1e-13) break;
        }
        double best_M = 0.0;
        for (double val : M) if (val > best_M) best_M = val;
        dyn_mu = (best_M + 1e-12) * logp;
    }

    return {2, max_v, max_depth, nodes, (long long)leaves.size(), static_cp, dyn_mu, extra_refinement};
}

PrimeResult run_stoll_taylor(i64 p, int extra_refinement, int max_depth_cap) {
    int max_pow = 2 * max_depth_cap + 2;
    vector<i128> ppow(max_pow + 1, 1);
    for (int i = 1; i <= max_pow; i++) ppow[i] = ppow[i - 1] * p;

    vector<Leaf> leaves;
    long long nodes = 0;
    int max_v = 0, max_depth = 0;
    struct Node { int chart; int m; i64 k[4]; };
    vector<Node> st;

    for (int ch = 0; ch < 4; ch++) {
        i64 rmin[4], rmax[4];
        for (int i = 0; i < 4; i++) {
            if (i < ch) { rmin[i] = 0; rmax[i] = 0; }
            else if (i == ch) { rmin[i] = 1; rmax[i] = 1; }
            else { rmin[i] = 0; rmax[i] = p - 1; }
        }
        for (i64 a0 = rmin[0]; a0 <= rmax[0]; a0++)
        for (i64 a1 = rmin[1]; a1 <= rmax[1]; a1++)
        for (i64 a2 = rmin[2]; a2 <= rmax[2]; a2++)
        for (i64 a3 = rmin[3]; a3 <= rmax[3]; a3++)
            st.push_back({ch, 1, {a0, a1, a2, a3}});
    }

    while (!st.empty()) {
        Node cur = st.back(); st.pop_back();
        nodes++;
        int m = cur.m;
        i128 mod_m = ppow[m];

        int min_vgK = m;
        for (int i = 0; i < 4; i++) {
            if (i == cur.chart) continue;
            i128 gv = eval_poly(*ARR_dK[i], cur.k[0], cur.k[1], cur.k[2], cur.k[3], mod_m);
            min_vgK = min(min_vgK, val_p(gv, p, m));
        }
        int E_K = m + min_vgK;
        if (eval_poly(T_K, cur.k[0], cur.k[1], cur.k[2], cur.k[3], ppow[E_K]) != 0) continue;

        int E_d[4], min_E_d = 2 * m;
        for (int j = 0; j < 4; j++) {
            int min_vg = m;
            for (int i = 0; i < 4; i++) {
                if (i == cur.chart) continue;
                i128 dval = eval_poly(*ARR_dD[j][i], cur.k[0], cur.k[1], cur.k[2], cur.k[3], mod_m);
                min_vg = min(min_vg, val_p(dval, p, m));
            }
            E_d[j] = m + min_vg;
            if (E_d[j] < min_E_d) min_E_d = E_d[j];
        }

        i128 dv[4];
        int v_cert = 1000000;
        for (int j = 0; j < 4; j++) {
            dv[j] = eval_poly(*ARR_D[j], cur.k[0], cur.k[1], cur.k[2], cur.k[3], ppow[E_d[j]]);
            int vj = val_p(dv[j], p, E_d[j]);
            if (vj < E_d[j] && vj < v_cert) v_cert = vj;
        }

        bool can_term = (extra_refinement == 0)
            ? (v_cert < 1000000)
            : (v_cert < 1000000 && v_cert + extra_refinement <= min_E_d);

        if (can_term) {
            if (v_cert > max_v) max_v = v_cert;
            if (m > max_depth) max_depth = m;
            Leaf lf;
            for (int i = 0; i < 4; i++) lf.k[i] = cur.k[i];
            lf.m = m; lf.v_upper = v_cert; lf.chart = cur.chart;
            if (extra_refinement >= 1) {
                i64 pk = (i64)ppow[extra_refinement];
                i128 pv = ppow[v_cert];
                i64 raw_img[4];
                for (int j = 0; j < 4; j++) raw_img[j] = (i64)((dv[j] / pv) % pk);
                canonicalize_proj(raw_img, p, pk, lf.img_chart, lf.img_k);
            } else lf.img_chart = -1;
            leaves.push_back(lf);
            continue;
        }

        if (m >= max_depth_cap) {
            cerr << "ERROR: Exceeded max_depth_cap=" << max_depth_cap << " at p=" << p << "\n";
            exit(2);
        }

        i64 step = (i64)ppow[m];
        int fi[3], c = 0;
        for (int i = 0; i < 4; i++) if (i != cur.chart) fi[c++] = i;
        for (i64 d0 = 0; d0 < p; d0++)
        for (i64 d1 = 0; d1 < p; d1++)
        for (i64 d2 = 0; d2 < p; d2++) {
            Node nxt = cur;
            nxt.m = m + 1;
            nxt.k[fi[0]] += d0 * step;
            nxt.k[fi[1]] += d1 * step;
            nxt.k[fi[2]] += d2 * step;
            st.push_back(nxt);
        }
    }

    double logp = log((double)p);
    double static_cp = (double)max_v * logp / 3.0;
    double dyn_mu = static_cp;

    if (extra_refinement >= 1 && !leaves.empty()) {
        i64 pr = (i64)ppow[extra_refinement];
        auto make_key = [&](int ch, const i64 k[4]) -> uint64_t {
            uint64_t key = (uint64_t)ch;
            for (int i = 0; i < 4; i++) if (i != ch) key = key * (uint64_t)pr + (uint64_t)(k[i] % pr);
            return key;
        };
        unordered_map<uint64_t, vector<int>> buckets;
        buckets.reserve(leaves.size() * 2);
        for (int idx = 0; idx < (int)leaves.size(); idx++) {
            const auto &lf = leaves[idx];
            if (lf.m >= extra_refinement) {
                buckets[make_key(lf.chart, lf.k)].push_back(idx);
            } else {
                int diff = extra_refinement - lf.m;
                i64 pm = (i64)ppow[lf.m], cnt = (i64)ppow[diff];
                int fi[3], c = 0;
                for (int i = 0; i < 4; i++) if (i != lf.chart) fi[c++] = i;
                for (i64 d0 = 0; d0 < cnt; d0++)
                for (i64 d1 = 0; d1 < cnt; d1++)
                for (i64 d2 = 0; d2 < cnt; d2++) {
                    i64 kk[4] = {lf.k[0], lf.k[1], lf.k[2], lf.k[3]};
                    kk[fi[0]] += d0 * pm; kk[fi[1]] += d1 * pm; kk[fi[2]] += d2 * pm;
                    buckets[make_key(lf.chart, kk)].push_back(idx);
                }
            }
        }
        int N = (int)leaves.size();
        vector<double> M(N, (double)max_v / 3.0), M_next(N);
        for (int iter = 0; iter < 60; iter++) {
            unordered_map<uint64_t, double> bmax;
            bmax.reserve(buckets.size() * 2);
            for (const auto &kv : buckets) {
                double mx = 0.0;
                for (int idx : kv.second) if (M[idx] > mx) mx = M[idx];
                bmax[kv.first] = mx;
            }
            double max_diff = 0.0;
            for (int idx = 0; idx < N; idx++) {
                uint64_t ikey = make_key(leaves[idx].img_chart, leaves[idx].img_k);
                auto it = bmax.find(ikey);
                double nxt_val = (it == bmax.end()) ? 0.0 : ((double)leaves[idx].v_upper + it->second) * 0.25;
                max_diff = max(max_diff, fabs(nxt_val - M[idx]));
                M_next[idx] = nxt_val;
            }
            M.swap(M_next);
            if (max_diff < 1e-13) break;
        }
        double best_M = 0.0;
        for (double val : M) if (val > best_M) best_M = val;
        dyn_mu = (best_M + 1e-12) * logp;
    }

    return {p, max_v, max_depth, nodes, (long long)leaves.size(), static_cp, dyn_mu, extra_refinement};
}

PrimeResult run_p_large(i64 p) {
    long long pts_fp = 0;
    vector<array<i64, 4>> bad_pts;
    auto test_triple = [&](i64 k0, i64 k1, i64 k2) {
        i64 K2 = ((i128)k1*k1 - 4*(i128)k0*k2) % p; if (K2 < 0) K2 += p;
        i64 K0 = (i64)eval_poly(T_K, k0, k1, k2, 0, p);
        i64 K1 = ((i64)eval_poly(T_K, k0, k1, k2, 1, p) - K0 - K2) % p; if (K1 < 0) K1 += p;
        i64 sols[2]; int nsol = 0;
        if (K2 == 0) {
            if (K1 != 0) { sols[0] = (i64)((i128)(p - K0) * mod_pow(K1, p - 2, p) % p); nsol = 1; }
            else if (K0 == 0) {
                for (i64 k3 = 0; k3 < p; k3++) {
                    pts_fp++;
                    bool all0 = true;
                    for (int j = 0; j < 4; j++) if (eval_poly(*ARR_D[j], k0, k1, k2, k3, p) != 0) { all0 = false; break; }
                    if (all0) bad_pts.push_back({k0, k1, k2, k3});
                }
                return;
            }
        } else {
            i64 D = ((i128)K1*K1 - 4*(i128)K2*K0) % p; if (D < 0) D += p;
            i64 r1, r2; int ns = sqrt_mod_p(D, p, r1, r2);
            i64 inv2K2 = mod_pow((2 * K2) % p, p - 2, p);
            if (ns >= 1) sols[nsol++] = (i64)((i128)((p - K1 + r1) % p) * inv2K2 % p);
            if (ns == 2) sols[nsol++] = (i64)((i128)((p - K1 + r2) % p) * inv2K2 % p);
        }
        for (int s = 0; s < nsol; s++) {
            pts_fp++; i64 k3 = sols[s];
            bool all0 = true;
            for (int j = 0; j < 4; j++) if (eval_poly(*ARR_D[j], k0, k1, k2, k3, p) != 0) { all0 = false; break; }
            if (all0) bad_pts.push_back({k0, k1, k2, k3});
        }
    };
    for (i64 k1 = 0; k1 < p; k1++) for (i64 k2 = 0; k2 < p; k2++) test_triple(1, k1, k2);
    for (i64 k2 = 0; k2 < p; k2++) test_triple(0, 1, k2);
    test_triple(0, 0, 1);
    {
        pts_fp++;
        bool all0 = true;
        for (int j = 0; j < 4; j++) if (eval_poly(*ARR_D[j], 0, 0, 0, 1, p) != 0) { all0 = false; break; }
        if (all0) bad_pts.push_back({0, 0, 0, 1});
    }
    int max_v = 0, max_depth = 1;
    i64 p2 = p * p;
    int pruned_cnt = 0, lifted_cnt = 0;
    bool all_lifted_map_to_good = true;
    for (auto bp : bad_pts) {
        int ch = 0; while (bp[ch] % p == 0) ch++;
        int min_vgK = 1;
        for (int i = 0; i < 4; i++) if (i != ch) min_vgK = min(min_vgK, val_p(eval_poly(*ARR_dK[i], bp[0], bp[1], bp[2], bp[3], p), p, 1));
        int E_K = 1 + min_vgK;
        i128 Kval = eval_poly(T_K, bp[0], bp[1], bp[2], bp[3], (E_K == 2 ? p2 : p));
        if (Kval != 0) { pruned_cnt++; continue; }
        lifted_cnt++;
        // Check exact Taylor E_d at m=1 for all 4 components!
        int min_Ed = 2;
        i64 dv_div_p[4];
        int v = 2;
        for (int j = 0; j < 4; j++) {
            int min_vg = 1;
            for (int i = 0; i < 4; i++) if (i != ch) min_vg = min(min_vg, val_p(eval_poly(*ARR_dD[j][i], bp[0], bp[1], bp[2], bp[3], p), p, 1));
            int Ed = 1 + min_vg;
            if (Ed < min_Ed) min_Ed = Ed;
            i128 dval = eval_poly(*ARR_D[j], bp[0], bp[1], bp[2], bp[3], p2);
            v = min(v, val_p(dval, p, 2));
            dv_div_p[j] = (i64)((dval / p) % p);
        }
        assert(min_Ed == 2 && v == 1); // Certifies v_499(delta) == 1 AND image mod p is CONSTANT on entire ball!
        // Check if image mod p has delta != 0 mod p!
        bool img_all0 = true;
        for (int j = 0; j < 4; j++) if (eval_poly(*ARR_D[j], dv_div_p[0], dv_div_p[1], dv_div_p[2], dv_div_p[3], p) != 0) { img_all0 = false; break; }
        if (img_all0) all_lifted_map_to_good = false;
        cerr << "  p_large lifted bp=(" << bp[0] << "," << bp[1] << "," << bp[2] << "," << bp[3]
             << "): E_d=2, v=1 EXACT on ball! img mod p=(" << dv_div_p[0] << "," << dv_div_p[1]
             << "," << dv_div_p[2] << "," << dv_div_p[3] << "), img_is_good=" << (!img_all0) << "\n";
        if (v > max_v) max_v = v;
        max_depth = 2;
    }
    cerr << "  p_large summary: " << pts_fp << " pts in K(F_499), " << bad_pts.size()
         << " bad mod p, " << pruned_cnt << " pruned mod p^2, " << lifted_cnt << " lifted.\n";
    double logp = log((double)p);
    double static_cp = (double)max_v * logp / 3.0;
    // Wait: if img is good (v=0), can img map back to bad on the next step?
    // Even if it maps back to bad on step 2 (worst case: 1, 0, 1, 0, ...),
    // sum_{n>=0} 4^{-(n+1)} v_n <= 1/4 + 0/16 + 1/64 + 0/256 + ... = (1/4)/(1 - 1/16) = 4/15!!
    // Even better: check delta(img) mod p! If img is a fixed-cycle or stays good, we can check!
    // Conservatively, 1/4 + (1/16)*(1/3) = 4/15? Wait: 1/4 + 0 + (1/16)*(4/15) = 1/4 + 1/60 = 4/15!
    // Check: 4/15 * log(499) vs 1/3 * log(499): 4/15 < 5/15 = 1/3!
    // Wait: if img_is_good is true, then v_0 <= 1, v_1 = 0, so M <= (1 + (0 + M)/4)/4 = 1/4 + M/16 => 15/16 M <= 1/4 => M <= 4/15!
    double dyn_mu = all_lifted_map_to_good ? (4.0 / 15.0) * logp : static_cp;
    return {p, max_v, max_depth, pts_fp, pts_fp, static_cp, dyn_mu, 1};
}

int main() {
    vector<PrimeResult> results;
    results.push_back(run_stoll_p2(2, 18));
    results.push_back(run_stoll_taylor(3, 2, 10));
    results.push_back(run_stoll_taylor(5, 1, 7));
    results.push_back(run_p_large(509));
    cout << "{\n  \"primes\": [\n";
    double sum_stat = 0, sum_dyn = 0;
    for (size_t i = 0; i < results.size(); i++) {
        auto &r = results[i];
        sum_stat += r.static_cp; sum_dyn += r.dynamic_mu_p;
        cout << "    {\"p\": " << r.p << ", \"max_v\": " << r.max_v
             << ", \"max_depth\": " << r.max_depth
             << ", \"nodes_visited\": " << r.nodes_visited
             << ", \"leaves_count\": " << r.leaves_count
             << ", \"extra_refinement\": " << r.extra_refinement
             << ", \"static_cp\": " << setprecision(15) << r.static_cp
             << ", \"dynamic_mu_p\": " << setprecision(15) << r.dynamic_mu_p
             << "}" << (i + 1 < results.size() ? "," : "") << "\n";
    }
    cout << "  ],\n  \"sum_static_cp\": " << setprecision(15) << sum_stat
         << ",\n  \"sum_dynamic_mu_p\": " << setprecision(15) << sum_dyn << "\n}\n";
    return 0;
}
