
#include <iostream>
#include <cmath>
#include <algorithm>

static inline __int128 eval_A(__int128 k1, __int128 k2, __int128 k3) {
    return (__int128)(-4LL) * k1 * k3 +
           (__int128)(1LL) * k2 * k2;
}

static inline __int128 eval_B(__int128 k1, __int128 k2, __int128 k3) {
    return (__int128)(-576LL) * k1 * k1 * k1 +
           (__int128)(-384LL) * k1 * k1 * k2 +
           (__int128)(1200LL) * k1 * k2 * k3 +
           (__int128)(-384LL) * k2 * k3 * k3 +
           (__int128)(-324LL) * k3 * k3 * k3;
}

static inline __int128 eval_C(__int128 k1, __int128 k2, __int128 k3) {
    return (__int128)(36864LL) * k1 * k1 * k1 * k1 +
           (__int128)(345600LL) * k1 * k1 * k1 * k2 +
           (__int128)(230400LL) * k1 * k1 * k1 * k3 +
           (__int128)(110592LL) * k1 * k1 * k2 * k3 +
           (__int128)(387072LL) * k1 * k1 * k3 * k3 +
           (__int128)(-110592LL) * k1 * k2 * k2 * k2 +
           (__int128)(-54144LL) * k1 * k2 * k2 * k3 +
           (__int128)(62208LL) * k1 * k2 * k3 * k3 +
           (__int128)(230400LL) * k1 * k3 * k3 * k3 +
           (__int128)(-46656LL) * k2 * k2 * k2 * k2 +
           (__int128)(-62208LL) * k2 * k2 * k2 * k3 +
           (__int128)(194400LL) * k2 * k3 * k3 * k3 +
           (__int128)(36864LL) * k3 * k3 * k3 * k3;
}


static inline long long my_gcd(long long a, long long b) {
    if (a < 0) a = -a;
    if (b < 0) b = -b;
    while (b) { long long t = a % b; a = b; b = t; }
    return a;
}

static inline bool isqrt128(__int128 n, __int128& root) {
    if (n < 0) return false;
    if (n == 0) { root = 0; return true; }
    long double ld = (long double)n;
    __int128 x = (__int128)std::sqrt(ld);
    if (x < 1) x = 1;
    for (int it = 0; it < 15; ++it) {
        __int128 nx = (x + n / x) / 2;
        if (nx == x || nx == x + 1) break;
        x = nx;
    }
    while (x * x > n) x--;
    while ((x + 1) * (x + 1) <= n) x++;
    root = x;
    return (x * x == n);
}

int main() {
    const long long B1 = 92;
    const long long B2 = 131;
    const long long B3 = 229;
    const long long B4 = 45697;
    for (long long k1 = 0; k1 <= B1; ++k1) {
        long long k2_start = (k1 == 0) ? 0 : -B2;
        for (long long k2 = k2_start; k2 <= B2; ++k2) {
            long long k3_start = (k1 == 0 && k2 == 0) ? 0 : -B3;
            for (long long k3 = k3_start; k3 <= B3; ++k3) {
                if (k1 == 0 && k2 == 0 && k3 == 0) {
                    std::cout << "PT 0 0 0 1\n";
                    continue;
                }
                long long g123 = my_gcd(k1, my_gcd(k2, k3));
                __int128 A = eval_A(k1, k2, k3);
                __int128 B = eval_B(k1, k2, k3);
                __int128 C = eval_C(k1, k2, k3);
                auto check_k4 = [&](__int128 k4_128) {
                    if (k4_128 < -B4 || k4_128 > B4) return;
                    long long k4 = (long long)k4_128;
                    if (my_gcd(g123, k4) != 1) return;
                    std::cout << "PT " << k1 << " " << k2 << " " << k3 << " " << k4 << "\n";
                };
                if (A == 0) {
                    if (B != 0 && (-C) % B == 0) check_k4((-C) / B);
                } else {
                    __int128 disc = B * B - 4 * A * C;
                    __int128 rt = 0;
                    if (isqrt128(disc, rt)) {
                        __int128 den = 2 * A;
                        if ((-B + rt) % den == 0) check_k4((-B + rt) / den);
                        if (rt != 0 && (-B - rt) % den == 0) check_k4((-B - rt) / den);
                    }
                }
            }
        }
    }
    return 0;
}
