#include <bits/stdc++.h>
using namespace std;
using i64 = int64_t;
using u64 = uint64_t;
using i128 = __int128_t;

struct Term { i64 c; int e0, e1, e2, e3; };

static const vector<Term> T_K = {{36864LL,4,0,0,0}, {345600LL,3,1,0,0}, {230400LL,3,0,1,0}, {-576LL,3,0,0,1}, {110592LL,2,1,1,0}, {-384LL,2,1,0,1}, {387072LL,2,0,2,0}, {-110592LL,1,3,0,0}, {-54144LL,1,2,1,0}, {62208LL,1,1,2,0}, {1200LL,1,1,1,1}, {230400LL,1,0,3,0}, {-4LL,1,0,1,2}, {-46656LL,0,4,0,0}, {-62208LL,0,3,1,0}, {1LL,0,2,0,2}, {194400LL,0,1,3,0}, {-384LL,0,1,2,1}, {36864LL,0,0,4,0}, {-324LL,0,0,3,1}};
static const vector<Term> T_dK_0 = {{147456LL,3,0,0,0}, {1036800LL,2,1,0,0}, {691200LL,2,0,1,0}, {-1728LL,2,0,0,1}, {221184LL,1,1,1,0}, {-768LL,1,1,0,1}, {774144LL,1,0,2,0}, {-110592LL,0,3,0,0}, {-54144LL,0,2,1,0}, {62208LL,0,1,2,0}, {1200LL,0,1,1,1}, {230400LL,0,0,3,0}, {-4LL,0,0,1,2}};
static const vector<Term> T_dK_1 = {{345600LL,3,0,0,0}, {110592LL,2,0,1,0}, {-384LL,2,0,0,1}, {-331776LL,1,2,0,0}, {-108288LL,1,1,1,0}, {62208LL,1,0,2,0}, {1200LL,1,0,1,1}, {-186624LL,0,3,0,0}, {-186624LL,0,2,1,0}, {2LL,0,1,0,2}, {194400LL,0,0,3,0}, {-384LL,0,0,2,1}};
static const vector<Term> T_dK_2 = {{230400LL,3,0,0,0}, {110592LL,2,1,0,0}, {774144LL,2,0,1,0}, {-54144LL,1,2,0,0}, {124416LL,1,1,1,0}, {1200LL,1,1,0,1}, {691200LL,1,0,2,0}, {-4LL,1,0,0,2}, {-62208LL,0,3,0,0}, {583200LL,0,1,2,0}, {-768LL,0,1,1,1}, {147456LL,0,0,3,0}, {-972LL,0,0,2,1}};
static const vector<Term> T_dK_3 = {{-576LL,3,0,0,0}, {-384LL,2,1,0,0}, {1200LL,1,1,1,0}, {-8LL,1,0,1,1}, {2LL,0,2,0,1}, {-384LL,0,1,2,0}, {-324LL,0,0,3,0}};
static const vector<Term> T_D_0 = {{-972LL,0,0,2,2}, {294912LL,0,0,3,1}, {-74649600LL,0,0,4,0}, {-768LL,0,1,1,2}, {1166400LL,0,1,2,1}, {-128784384LL,0,1,3,0}, {-69237504LL,0,2,2,0}, {-124416LL,0,3,0,1}, {-7520256LL,0,3,1,0}, {21233664LL,0,4,0,0}, {4LL,1,0,0,3}, {460800LL,1,0,2,1}, {-250822656LL,1,0,3,0}, {-373248LL,1,1,1,1}, {-92454912LL,1,1,2,0}, {-707328LL,1,2,0,1}, {139014144LL,1,2,1,0}, {223948800LL,1,3,0,0}, {-294912LL,2,0,1,1}, {-139014144LL,2,0,2,0}, {-884736LL,2,1,0,1}, {88473600LL,2,1,1,0}, {168542208LL,2,2,0,0}, {-460800LL,3,0,0,1}, {217645056LL,3,0,1,0}, {20791296LL,3,1,0,0}, {180486144LL,4,0,0,0}};
static const vector<Term> T_D_1 = {{768LL,0,0,2,2}, {-1166400LL,0,0,3,1}, {108628992LL,0,0,4,0}, {4LL,0,1,0,3}, {-1382400LL,0,1,2,1}, {544568832LL,0,1,3,0}, {124416LL,0,2,1,1}, {99975168LL,0,2,2,0}, {147456LL,0,3,0,1}, {-106831872LL,0,3,1,0}, {-111974400LL,0,4,0,0}, {-7200LL,1,0,1,2}, {-248832LL,1,0,2,1}, {389726208LL,1,0,3,0}, {29952LL,1,1,1,1}, {543117312LL,1,1,2,0}, {221184LL,1,2,0,1}, {406425600LL,1,2,1,0}, {-241532928LL,1,3,0,0}, {768LL,2,0,0,2}, {-442368LL,2,0,1,1}, {530841600LL,2,0,2,0}, {-1382400LL,2,1,0,1}, {759103488LL,2,1,1,0}, {99975168LL,2,2,0,0}, {-2073600LL,3,0,0,1}, {389726208LL,3,0,1,0}, {968122368LL,3,1,0,0}, {152174592LL,4,0,0,0}};
static const vector<Term> T_D_2 = {{4LL,0,0,1,3}, {-460800LL,0,0,3,1}, {101523456LL,0,0,4,0}, {-497664LL,0,1,2,1}, {20791296LL,0,1,3,0}, {-707328LL,0,2,1,1}, {138350592LL,0,2,2,0}, {-221184LL,0,3,0,1}, {223948800LL,0,3,1,0}, {11943936LL,0,4,0,0}, {-294912LL,1,0,2,1}, {64364544LL,1,0,3,0}, {-768LL,1,1,0,2}, {-663552LL,1,1,1,1}, {88473600LL,1,1,2,0}, {350355456LL,1,2,1,0}, {-7520256LL,1,3,0,0}, {-1728LL,2,0,0,2}, {460800LL,2,0,1,1}, {-350355456LL,2,0,2,0}, {2073600LL,2,1,0,1}, {-92454912LL,2,1,1,0}, {-123088896LL,2,2,0,0}, {294912LL,3,0,0,1}, {-445906944LL,3,0,1,0}, {-215875584LL,3,1,0,0}, {-132710400LL,4,0,0,0}};
static const vector<Term> T_D_3 = {{1LL,0,0,0,4}, {230400LL,0,0,2,2}, {-203046912LL,0,0,3,1}, {17486585856LL,0,0,4,0}, {124416LL,0,1,1,2}, {-49102848LL,0,1,2,1}, {20511719424LL,0,1,3,0}, {-159584256LL,0,2,1,1}, {44611928064LL,0,2,2,0}, {-111974400LL,0,3,0,1}, {37089902592LL,0,3,1,0}, {7889301504LL,0,4,0,0}, {559872LL,1,0,1,2}, {-191766528LL,1,0,2,1}, {-18271567872LL,1,0,3,0}, {221184LL,1,1,0,2}, {-760320000LL,1,1,1,1}, {85247852544LL,1,1,2,0}, {-180486144LL,1,2,0,1}, {229072748544LL,1,2,1,0}, {34971844608LL,1,3,0,0}, {230400LL,2,0,0,2}, {-289308672LL,2,0,1,1}, {-78288519168LL,2,0,2,0}, {-49102848LL,2,1,0,1}, {120585977856LL,2,1,1,0}, {52972683264LL,2,2,0,0}, {-360972288LL,3,0,0,1}, {-1550057472LL,3,0,1,0}, {46374322176LL,3,1,0,0}, {43613945856LL,4,0,0,0}};
static const vector<Term> T_dD_0_0 = {{4LL,0,0,0,3}, {460800LL,0,0,2,1}, {-250822656LL,0,0,3,0}, {-373248LL,0,1,1,1}, {-92454912LL,0,1,2,0}, {-707328LL,0,2,0,1}, {139014144LL,0,2,1,0}, {223948800LL,0,3,0,0}, {-589824LL,1,0,1,1}, {-278028288LL,1,0,2,0}, {-1769472LL,1,1,0,1}, {176947200LL,1,1,1,0}, {337084416LL,1,2,0,0}, {-1382400LL,2,0,0,1}, {652935168LL,2,0,1,0}, {62373888LL,2,1,0,0}, {721944576LL,3,0,0,0}};
static const vector<Term> T_dD_0_1 = {{-768LL,0,0,1,2}, {1166400LL,0,0,2,1}, {-128784384LL,0,0,3,0}, {-138475008LL,0,1,2,0}, {-373248LL,0,2,0,1}, {-22560768LL,0,2,1,0}, {84934656LL,0,3,0,0}, {-373248LL,1,0,1,1}, {-92454912LL,1,0,2,0}, {-1414656LL,1,1,0,1}, {278028288LL,1,1,1,0}, {671846400LL,1,2,0,0}, {-884736LL,2,0,0,1}, {88473600LL,2,0,1,0}, {337084416LL,2,1,0,0}, {20791296LL,3,0,0,0}};
static const vector<Term> T_dD_0_2 = {{-1944LL,0,0,1,2}, {884736LL,0,0,2,1}, {-298598400LL,0,0,3,0}, {-768LL,0,1,0,2}, {2332800LL,0,1,1,1}, {-386353152LL,0,1,2,0}, {-138475008LL,0,2,1,0}, {-7520256LL,0,3,0,0}, {921600LL,1,0,1,1}, {-752467968LL,1,0,2,0}, {-373248LL,1,1,0,1}, {-184909824LL,1,1,1,0}, {139014144LL,1,2,0,0}, {-294912LL,2,0,0,1}, {-278028288LL,2,0,1,0}, {88473600LL,2,1,0,0}, {217645056LL,3,0,0,0}};
static const vector<Term> T_dD_0_3 = {{-1944LL,0,0,2,1}, {294912LL,0,0,3,0}, {-1536LL,0,1,1,1}, {1166400LL,0,1,2,0}, {-124416LL,0,3,0,0}, {12LL,1,0,0,2}, {460800LL,1,0,2,0}, {-373248LL,1,1,1,0}, {-707328LL,1,2,0,0}, {-294912LL,2,0,1,0}, {-884736LL,2,1,0,0}, {-460800LL,3,0,0,0}};
static const vector<Term> T_dD_1_0 = {{-7200LL,0,0,1,2}, {-248832LL,0,0,2,1}, {389726208LL,0,0,3,0}, {29952LL,0,1,1,1}, {543117312LL,0,1,2,0}, {221184LL,0,2,0,1}, {406425600LL,0,2,1,0}, {-241532928LL,0,3,0,0}, {1536LL,1,0,0,2}, {-884736LL,1,0,1,1}, {1061683200LL,1,0,2,0}, {-2764800LL,1,1,0,1}, {1518206976LL,1,1,1,0}, {199950336LL,1,2,0,0}, {-6220800LL,2,0,0,1}, {1169178624LL,2,0,1,0}, {2904367104LL,2,1,0,0}, {608698368LL,3,0,0,0}};
static const vector<Term> T_dD_1_1 = {{4LL,0,0,0,3}, {-1382400LL,0,0,2,1}, {544568832LL,0,0,3,0}, {248832LL,0,1,1,1}, {199950336LL,0,1,2,0}, {442368LL,0,2,0,1}, {-320495616LL,0,2,1,0}, {-447897600LL,0,3,0,0}, {29952LL,1,0,1,1}, {543117312LL,1,0,2,0}, {442368LL,1,1,0,1}, {812851200LL,1,1,1,0}, {-724598784LL,1,2,0,0}, {-1382400LL,2,0,0,1}, {759103488LL,2,0,1,0}, {199950336LL,2,1,0,0}, {968122368LL,3,0,0,0}};
static const vector<Term> T_dD_1_2 = {{1536LL,0,0,1,2}, {-3499200LL,0,0,2,1}, {434515968LL,0,0,3,0}, {-2764800LL,0,1,1,1}, {1633706496LL,0,1,2,0}, {124416LL,0,2,0,1}, {199950336LL,0,2,1,0}, {-106831872LL,0,3,0,0}, {-7200LL,1,0,0,2}, {-497664LL,1,0,1,1}, {1169178624LL,1,0,2,0}, {29952LL,1,1,0,1}, {1086234624LL,1,1,1,0}, {406425600LL,1,2,0,0}, {-442368LL,2,0,0,1}, {1061683200LL,2,0,1,0}, {759103488LL,2,1,0,0}, {389726208LL,3,0,0,0}};
static const vector<Term> T_dD_1_3 = {{1536LL,0,0,2,1}, {-1166400LL,0,0,3,0}, {12LL,0,1,0,2}, {-1382400LL,0,1,2,0}, {124416LL,0,2,1,0}, {147456LL,0,3,0,0}, {-14400LL,1,0,1,1}, {-248832LL,1,0,2,0}, {29952LL,1,1,1,0}, {221184LL,1,2,0,0}, {1536LL,2,0,0,1}, {-442368LL,2,0,1,0}, {-1382400LL,2,1,0,0}, {-2073600LL,3,0,0,0}};
static const vector<Term> T_dD_2_0 = {{-294912LL,0,0,2,1}, {64364544LL,0,0,3,0}, {-768LL,0,1,0,2}, {-663552LL,0,1,1,1}, {88473600LL,0,1,2,0}, {350355456LL,0,2,1,0}, {-7520256LL,0,3,0,0}, {-3456LL,1,0,0,2}, {921600LL,1,0,1,1}, {-700710912LL,1,0,2,0}, {4147200LL,1,1,0,1}, {-184909824LL,1,1,1,0}, {-246177792LL,1,2,0,0}, {884736LL,2,0,0,1}, {-1337720832LL,2,0,1,0}, {-647626752LL,2,1,0,0}, {-530841600LL,3,0,0,0}};
static const vector<Term> T_dD_2_1 = {{-497664LL,0,0,2,1}, {20791296LL,0,0,3,0}, {-1414656LL,0,1,1,1}, {276701184LL,0,1,2,0}, {-663552LL,0,2,0,1}, {671846400LL,0,2,1,0}, {47775744LL,0,3,0,0}, {-768LL,1,0,0,2}, {-663552LL,1,0,1,1}, {88473600LL,1,0,2,0}, {700710912LL,1,1,1,0}, {-22560768LL,1,2,0,0}, {2073600LL,2,0,0,1}, {-92454912LL,2,0,1,0}, {-246177792LL,2,1,0,0}, {-215875584LL,3,0,0,0}};
static const vector<Term> T_dD_2_2 = {{4LL,0,0,0,3}, {-1382400LL,0,0,2,1}, {406093824LL,0,0,3,0}, {-995328LL,0,1,1,1}, {62373888LL,0,1,2,0}, {-707328LL,0,2,0,1}, {276701184LL,0,2,1,0}, {223948800LL,0,3,0,0}, {-589824LL,1,0,1,1}, {193093632LL,1,0,2,0}, {-663552LL,1,1,0,1}, {176947200LL,1,1,1,0}, {350355456LL,1,2,0,0}, {460800LL,2,0,0,1}, {-700710912LL,2,0,1,0}, {-92454912LL,2,1,0,0}, {-445906944LL,3,0,0,0}};
static const vector<Term> T_dD_2_3 = {{12LL,0,0,1,2}, {-460800LL,0,0,3,0}, {-497664LL,0,1,2,0}, {-707328LL,0,2,1,0}, {-221184LL,0,3,0,0}, {-294912LL,1,0,2,0}, {-1536LL,1,1,0,1}, {-663552LL,1,1,1,0}, {-3456LL,2,0,0,1}, {460800LL,2,0,1,0}, {2073600LL,2,1,0,0}, {294912LL,3,0,0,0}};
static const vector<Term> T_dD_3_0 = {{559872LL,0,0,1,2}, {-191766528LL,0,0,2,1}, {-18271567872LL,0,0,3,0}, {221184LL,0,1,0,2}, {-760320000LL,0,1,1,1}, {85247852544LL,0,1,2,0}, {-180486144LL,0,2,0,1}, {229072748544LL,0,2,1,0}, {34971844608LL,0,3,0,0}, {460800LL,1,0,0,2}, {-578617344LL,1,0,1,1}, {-156577038336LL,1,0,2,0}, {-98205696LL,1,1,0,1}, {241171955712LL,1,1,1,0}, {105945366528LL,1,2,0,0}, {-1082916864LL,2,0,0,1}, {-4650172416LL,2,0,1,0}, {139122966528LL,2,1,0,0}, {174455783424LL,3,0,0,0}};
static const vector<Term> T_dD_3_1 = {{124416LL,0,0,1,2}, {-49102848LL,0,0,2,1}, {20511719424LL,0,0,3,0}, {-319168512LL,0,1,1,1}, {89223856128LL,0,1,2,0}, {-335923200LL,0,2,0,1}, {111269707776LL,0,2,1,0}, {31557206016LL,0,3,0,0}, {221184LL,1,0,0,2}, {-760320000LL,1,0,1,1}, {85247852544LL,1,0,2,0}, {-360972288LL,1,1,0,1}, {458145497088LL,1,1,1,0}, {104915533824LL,1,2,0,0}, {-49102848LL,2,0,0,1}, {120585977856LL,2,0,1,0}, {105945366528LL,2,1,0,0}, {46374322176LL,3,0,0,0}};
static const vector<Term> T_dD_3_2 = {{460800LL,0,0,1,2}, {-609140736LL,0,0,2,1}, {69946343424LL,0,0,3,0}, {124416LL,0,1,0,2}, {-98205696LL,0,1,1,1}, {61535158272LL,0,1,2,0}, {-159584256LL,0,2,0,1}, {89223856128LL,0,2,1,0}, {37089902592LL,0,3,0,0}, {559872LL,1,0,0,2}, {-383533056LL,1,0,1,1}, {-54814703616LL,1,0,2,0}, {-760320000LL,1,1,0,1}, {170495705088LL,1,1,1,0}, {229072748544LL,1,2,0,0}, {-289308672LL,2,0,0,1}, {-156577038336LL,2,0,1,0}, {120585977856LL,2,1,0,0}, {-1550057472LL,3,0,0,0}};
static const vector<Term> T_dD_3_3 = {{4LL,0,0,0,3}, {460800LL,0,0,2,1}, {-203046912LL,0,0,3,0}, {248832LL,0,1,1,1}, {-49102848LL,0,1,2,0}, {-159584256LL,0,2,1,0}, {-111974400LL,0,3,0,0}, {1119744LL,1,0,1,1}, {-191766528LL,1,0,2,0}, {442368LL,1,1,0,1}, {-760320000LL,1,1,1,0}, {-180486144LL,1,2,0,0}, {460800LL,2,0,0,1}, {-289308672LL,2,0,1,0}, {-49102848LL,2,1,0,0}, {-360972288LL,3,0,0,0}};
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
    results.push_back(run_stoll_taylor(7, 1, 7));
    results.push_back(run_p_large(181));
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
