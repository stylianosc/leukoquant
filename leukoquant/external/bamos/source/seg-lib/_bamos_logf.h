// [leukoquant] logf that gives the same bits on every machine (as _bamos_expf.h for expf).
//
// WHY  The log-likelihood adds logf(density) over ~2e6 voxels and decides when an EM run stops and which split is kept.
//      The C library's logf is not one function: glibc 2.27 replaced the algorithm, and it chooses at run time between a
//      variant with fused operations (CPUs with FMA) and one without. Each is accurate, but they differ in the last bit of
//      some values.
//
// WHAT The algorithm of glibc >= 2.27 (ARM optimized-routines logf) with the fused operations of its FMA variant written
//      out: the bits of the container (Debian 12, glibc 2.36) on every CPU with FMA, which is what produced the reference
//      results. x = 2^k * z; the table gives invc ~ 1/c and logc = log(c) for a c near z; then
//      log(x) = k*ln2 + logc + log1p(z*invc - 1), in double, rounded to float once.
// HOW  On a CPU without FMA each fused operation is a slow software routine; bamos_logf_split gives the same bits there with
//      ordinary products and sums (as bamos_expf_split, _bamos_expf.h). test_bamos_no_fma compares the two for all inputs.
// test_bamos_logf compares it with the C library for all 2^32 inputs (to be run in the Debian 12 container).
//
//   Copyright (c) 2017-2018, Arm Limited. SPDX-License-Identifier: MIT (as published in ARM optimized-routines)
#ifndef BAMOS_LOGF_H
#define BAMOS_LOGF_H

#include "_bamos_float_bits.h"  // bits_of, float_of, double_of

#include <cmath>

// On the host always inlined, so that inside a function compiled for FMA (BAMOS_EXPF_CLONES) the fused operations are
// single instructions; elsewhere they are the C library's exact but slow fma(), so use bamos_logf_split there.
#define BAMOS_LOGF_HD static inline __attribute__((always_inline))

namespace bamos_logf_detail {

// {invc, logc} of the 16 intervals, as bit patterns.
#define BAMOS_LOGF_TABLE static const unsigned long long
#define BAMOS_LOGF_TABLE_VALUES \
    0x3ff661ec79f8f3beull, 0xbfd57bf7808caadeull, 0x3ff571ed4aaf883dull, 0xbfd2bef0a7c06ddbull, \
    0x3ff49539f0f010b0ull, 0xbfd01eae7f513a67ull, 0x3ff3c995b0b80385ull, 0xbfcb31d8a68224e9ull, \
    0x3ff30d190c8864a5ull, 0xbfc6574f0ac07758ull, 0x3ff25e227b0b8ea0ull, 0xbfc1aa2bc79c8100ull, \
    0x3ff1bb4a4a1a343full, 0xbfba4e76ce8c0e5eull, 0x3ff12358f08ae5baull, 0xbfb1973c5a611cccull, \
    0x3ff0953f419900a7ull, 0xbfa252f438e10c1eull, 0x3ff0000000000000ull, 0x0000000000000000ull, \
    0x3fee608cfd9a47acull, 0x3faaa5aa5df25984ull, 0x3feca4b31f026aa0ull, 0x3fbc5e53aa362eb4ull, \
    0x3feb2036576afce6ull, 0x3fc526e57720db08ull, 0x3fe9c2d163a1aa2dull, 0x3fcbc2860d224770ull, \
    0x3fe886e6037841edull, 0x3fd1058bc8a07ee1ull, 0x3fe767dcf5534862ull, 0x3fd4043057b6ee09ull
BAMOS_LOGF_TABLE kTable[32] = {BAMOS_LOGF_TABLE_VALUES};

BAMOS_LOGF_HD double table(int i) {
    return bamos_bits::double_of(kTable[i]);
}

BAMOS_LOGF_HD double fused(double a, double b, double c) {
    return std::fma(a, b, c);
}

// The value cut to its upper 29 significant bits; what is cut off is exact as well.
BAMOS_LOGF_HD double upper29(double a) { return bamos_bits::double_of(bamos_bits::bits_of(a) & ~0xffffffull); }

}  // namespace bamos_logf_detail

// Everything before the polynomial: false and the result in *y for the inputs that need none, otherwise x = 2^k * z with z in
// [0.7, 1.4) and the interval i of z.
BAMOS_LOGF_HD bool bamos_logf_reduce(float x, float* y, int* i, int* k, double* z) {
    using bamos_bits::bits_of;
    using bamos_bits::float_of;
    unsigned ix = bits_of(x);
    if (ix == 0x3f800000u) { *y = 0.0f; return false; }  // log(1) = +0
    if (ix - 0x00800000u >= 0x7f800000u - 0x00800000u) {  // zero, denormal, negative, inf or nan
        if ((ix << 1) == 0u) { *y = float_of(0xff800000u); return false; }  // log(+-0) = -inf
        if (ix == 0x7f800000u) { *y = x; return false; }                    // log(inf) = inf
        if ((ix >> 31) != 0u || (ix << 1) >= 0xff000000u) { *y = float_of(0x7fc00000u); return false; }  // nan
        ix = bits_of(x * 8388608.0f) - (23u << 23);  // denormal: scaled by 2^23
    }
    const unsigned tmp = ix - 0x3f330000u;
    *i = (int)((tmp >> 19) & 15u);
    *k = (int)tmp >> 23;
    *z = (double)float_of(ix - (tmp & 0xff800000u));
    return true;
}

// Bit patterns of ln(2) and the polynomial's coefficients
#define BAMOS_LOGF_LN2 0x3fe62e42fefa39efull
#define BAMOS_LOGF_A0 0xbfd00ea348b88334ull
#define BAMOS_LOGF_A1 0x3fd5575b0be00b6aull
#define BAMOS_LOGF_A2 0xbfdffffef20a4123ull

BAMOS_LOGF_HD float bamos_logf(float x) {
    using namespace bamos_logf_detail;
    using bamos_bits::double_of;
    float special;
    int i, k;
    double z;
    if (!bamos_logf_reduce(x, &special, &i, &k, &z)) return special;
    const double r = fused(z, table(2 * i), -1.0);
    const double y0 = fused((double)k, double_of(BAMOS_LOGF_LN2), table(2 * i + 1));
    const double r2 = r * r;
    double y = fused(double_of(BAMOS_LOGF_A1), r, double_of(BAMOS_LOGF_A2));
    y = fused(double_of(BAMOS_LOGF_A0), r2, y);
    y = fused(y, r2, y0 + r);
    return (float)y;
}

// The same bits without fused operations, for host CPUs that lack them. r and y0 need the exact product, so invc and ln(2)
// are split into their upper 29 bits and the rest: z has 24 bits and k 8, so all four products are exact. The remaining steps
// tolerate the extra rounding (test_bamos_no_fma: every input gives the same float).
BAMOS_LOGF_HD float bamos_logf_split(float x) {
    using namespace bamos_logf_detail;
    using bamos_bits::double_of;
    float special;
    int i, k;
    double z;
    if (!bamos_logf_reduce(x, &special, &i, &k, &z)) return special;
    const double invc = table(2 * i), logc = table(2 * i + 1), ln2 = double_of(BAMOS_LOGF_LN2);
    const double invc_upper = upper29(invc), ln2_upper = upper29(ln2);
    const double r = (z * invc_upper - 1.0) + z * (invc - invc_upper);
    // k*ln2 + logc: the rounding error of the first sum (Knuth's two-sum) goes into the second
    const double upper = k * ln2_upper, sum = upper + logc;
    const double rest = sum - upper;
    const double error = (upper - (sum - rest)) + (logc - rest);
    const double y0 = sum + (error + k * (ln2 - ln2_upper));
    const double r2 = r * r;
    double y = double_of(BAMOS_LOGF_A1) * r + double_of(BAMOS_LOGF_A2);
    y = double_of(BAMOS_LOGF_A0) * r2 + y;
    y = y * r2 + (y0 + r);
    return (float)y;
}

#endif  // BAMOS_LOGF_H
