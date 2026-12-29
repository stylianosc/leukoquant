// [leukoquant] bamos_logf (_bamos_logf.h) against the C library's logf for all 2^32 inputs. With glibc >= 2.27 on a CPU with
// FMA (such as the Debian 12 container) they are the same algorithm and every input must agree
// (a NaN matches any NaN); another C library may differ by one ulp. The inputs are split over a few threads.
// Exit code 0 on pass.
#include "_bamos_expf.h"  // BAMOS_EXPF_CLONES
#include "_bamos_logf.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <thread>
#include <vector>
#ifdef __GLIBC__
#include <gnu/libc-version.h>
#endif

struct Tally {
    unsigned long long differ = 0;
    long long max_ulp = 0;
};

BAMOS_EXPF_CLONES static void compare(unsigned first, unsigned long long count, Tally* t) {
    for (unsigned long long k = 0; k < count; ++k) {
        const float x = bamos_bits::float_of(first + (unsigned)k);
        volatile float vx = x;  // the library's function, not a compiler built-in
        const float want = logf(vx), got = bamos_logf(x);
        const unsigned a = bamos_bits::bits_of(want), b = bamos_bits::bits_of(got);
        if (a == b || (std::isnan(want) && std::isnan(got))) continue;
        ++t->differ;
        t->max_ulp = std::max(t->max_ulp, std::llabs((long long)(int)a - (long long)(int)b));
    }
}

int main(int argc, char** argv) {
    bool exact = false;
#ifdef __GLIBC__
    int major = 0, minor = 0;
    std::sscanf(gnu_get_libc_version(), "%d.%d", &major, &minor);
#if defined(__x86_64__)
    exact = major == 2 && minor >= 27 && __builtin_cpu_supports("fma");
#endif
    std::printf("glibc %d.%d, %s comparison\n", major, minor, exact ? "exact" : "one-ulp");
#endif
    const int threads = argc > 1 ? std::atoi(argv[1]) : 1;
    const unsigned long long part = (1ull << 32) / threads;
    std::vector<Tally> tally(threads);
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t)
        // A direct call inside a lambda: compare() exists in several CPU variants (BAMOS_EXPF_CLONES), and older linkers
        // cannot make an executable in which the address of such a function is taken.
        pool.emplace_back([=, &tally] {
            compare((unsigned)(t * part), t + 1 < threads ? part : (1ull << 32) - t * part, &tally[t]);
        });
    for (std::thread& t : pool) t.join();
    unsigned long long differ = 0;
    long long max_ulp = 0;
    for (const Tally& t : tally) {
        differ += t.differ;
        max_ulp = std::max(max_ulp, t.max_ulp);
    }
    std::printf("%llu of 2^32 inputs differ, by at most %lld ulp\n", differ, max_ulp);
    const bool ok = exact ? differ == 0 : max_ulp <= 1;
    std::puts(ok ? "PASS" : "FAIL");
    return ok ? 0 : 1;
}
