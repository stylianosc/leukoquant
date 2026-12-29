// [leukoquant] The expf and logf for CPUs without the fused multiply-add instruction (bamos_expf_split, bamos_logf_split)
// against the fused versions they stand in for, bit for bit, for ALL 2^32 inputs (a NaN matches any NaN).
//
// The two are different formulas that must round to the same float, and an argument about rounding errors is not a proof:
// this test is. Run it on a CPU with FMA, where the fused side is fast; the split side uses only +, - and *, so its result
// does not depend on the CPU. Usage: test_bamos_no_fma [threads]. Exit code 0 when everything is identical.
#include "_bamos_expf.h"
#include "_bamos_logf.h"

#include <cstdio>
#include <cstdlib>
#include <thread>
#include <vector>

// Each loop is a function of its own, so that only the fused ones are compiled for FMA: in a function compiled for FMA, GCC
// would fuse the products and sums of the split versions as well, and the test would not test them.
BAMOS_EXPF_CLONES static void ExpFused(unsigned first, unsigned n, float * out) {
    for (unsigned k = 0; k < n; k++) out[k] = bamos_expf_host(bamos_bits::float_of(first + k));
}
BAMOS_EXPF_CLONES static void LogFused(unsigned first, unsigned n, float * out) {
    for (unsigned k = 0; k < n; k++) out[k] = bamos_logf(bamos_bits::float_of(first + k));
}
static void ExpSplit(unsigned first, unsigned n, float * out) {
    for (unsigned k = 0; k < n; k++) out[k] = bamos_expf_split(bamos_bits::float_of(first + k));
}
static void LogSplit(unsigned first, unsigned n, float * out) {
    for (unsigned k = 0; k < n; k++) out[k] = bamos_logf_split(bamos_bits::float_of(first + k));
}

struct Tally {
    unsigned long long exp_differ = 0, log_differ = 0;
    unsigned exp_first = 0, log_first = 0;  // one input that differs, to look at
};

static unsigned long long Count(const std::vector<float> & a, const std::vector<float> & b, unsigned first, unsigned * where) {
    unsigned long long differ = 0;
    for (size_t k = 0; k < a.size(); k++) {
        if (bamos_bits::bits_of(a[k]) == bamos_bits::bits_of(b[k]) || (a[k] != a[k] && b[k] != b[k])) continue;
        differ++;
        *where = first + (unsigned)k;
    }
    return differ;
}

int main(int argc, char ** argv) {
    const int threads = argc > 1 ? std::atoi(argv[1]) : 1;
    const unsigned block = 1u << 16, blocks = 1u << 16;  // together all 2^32 inputs
    std::vector<Tally> tally(threads);
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; t++) {
        pool.emplace_back([=, &tally] {
            std::vector<float> fused(block), split(block);
            for (unsigned b = t; b < blocks; b += threads) {
                const unsigned first = b * block;
                ExpFused(first, block, fused.data());
                ExpSplit(first, block, split.data());
                tally[t].exp_differ += Count(fused, split, first, &tally[t].exp_first);
                LogFused(first, block, fused.data());
                LogSplit(first, block, split.data());
                tally[t].log_differ += Count(fused, split, first, &tally[t].log_first);
            }
        });
    }
    for (std::thread & t : pool) t.join();
    Tally all;
    for (const Tally & t : tally) {
        all.exp_differ += t.exp_differ; if (t.exp_differ) all.exp_first = t.exp_first;
        all.log_differ += t.log_differ; if (t.log_differ) all.log_first = t.log_first;
    }
    std::printf("expf: %llu of 2^32 inputs differ (e.g. 0x%08x)\n", all.exp_differ, all.exp_first);
    std::printf("logf: %llu of 2^32 inputs differ (e.g. 0x%08x)\n", all.log_differ, all.log_first);
    const bool ok = all.exp_differ == 0 && all.log_differ == 0;
    std::puts(ok ? "ALL IDENTICAL" : "DIFFERENCES FOUND");
    return ok ? 0 : 1;
}
