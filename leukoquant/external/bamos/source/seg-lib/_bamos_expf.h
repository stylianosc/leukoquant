// [leukoquant] expf that behaves the same on every machine.
//
// glibc chooses its expf at run time: on a CPU with FMA and AVX2 the fused variant, otherwise the plain one, and
// before glibc 2.28 another algorithm altogether. The results therefore depended on the node and on the C library. This is the algorithm of glibc 2.36 (ARM optimized-
// routines expf, licence below) with the fused operations of the
// FMA variant written explicitly as fma(), so the result is the same on any CPU and any glibc: the bits that
// glibc 2.36 gives on a Haswell-or-newer node.
//
//   Copyright (c) 2017-2018, Arm Limited. SPDX-License-Identifier: MIT (as published in ARM optimized-routines)
//
// Speed: fma() is one instruction on a CPU with FMA (Intel Haswell, 2013, and later). Elsewhere it is a software routine of
// the C library, exact but so slow that Seg_BiASM needed about ten times as long. bamos_expf_split therefore gives the same
// bits with ordinary products and sums only, for those CPUs.
// test_bamos_expf checks all 2^32 inputs against the C library's expf (in the Debian 12 container), test_bamos_no_fma all
// 2^32 inputs of bamos_expf_split against bamos_expf_host.
#ifndef _BAMOS_EXPF_H
#define _BAMOS_EXPF_H

#include <cmath>
#include <cstdint>
#include <cstring>

#if defined(__GNUC__) && defined(__x86_64__) && !defined(__clang__)
#define BAMOS_EXPF_CLONES __attribute__((target_clones("arch=haswell","default")))
#else
#define BAMOS_EXPF_CLONES
#endif

namespace bamos_expf_host_detail {

static const uint64_t kTab[32] = {
    0x3ff0000000000000ull, 0x3fefd9b0d3158574ull, 0x3fefb5586cf9890full, 0x3fef9301d0125b51ull,
    0x3fef72b83c7d517bull, 0x3fef54873168b9aaull, 0x3fef387a6e756238ull, 0x3fef1e9df51fdee1ull,
    0x3fef06fe0a31b715ull, 0x3feef1a7373aa9cbull, 0x3feedea64c123422ull, 0x3feece086061892dull,
    0x3feebfdad5362a27ull, 0x3feeb42b569d4f82ull, 0x3feeab07dd485429ull, 0x3feea47eb03a5585ull,
    0x3feea09e667f3bcdull, 0x3fee9f75e8ec5f74ull, 0x3feea11473eb0187ull, 0x3feea589994cce13ull,
    0x3feeace5422aa0dbull, 0x3feeb737b0cdc5e5ull, 0x3feec49182a3f090ull, 0x3feed503b23e255dull,
    0x3feee89f995ad3adull, 0x3feeff76f2fb5e47ull, 0x3fef199bdd85529cull, 0x3fef3720dcef9069ull,
    0x3fef5818dcfba487ull, 0x3fef7c97337b9b5full, 0x3fefa4afa2a490daull, 0x3fefd0765b6e4540ull,
};

// Bit patterns of the constants: 32/ln(2), its upper 29 bits, 1.5*2^52 (adding it rounds to an integer), the polynomial
static const uint64_t kInvLn2N=0x40471547652b82feull, kInvLn2NUpper=0x4047154765000000ull, kShift=0x4338000000000000ull;
static const uint64_t kC0=0x3ebc6af84b912394ull, kC1=0x3f2ebfce50fac4f3ull, kC2=0x3f962e42ff0c52d6ull;

static inline uint32_t FloatBits(float x) { uint32_t u; std::memcpy(&u,&x,4); return u; }
static inline float BitsFloat(uint32_t u) { float x; std::memcpy(&x,&u,4); return x; }
static inline uint64_t DoubleBits(double x) { uint64_t u; std::memcpy(&u,&x,8); return u; }
static inline double BitsDouble(uint64_t u) { double x; std::memcpy(&x,&u,8); return x; }

}  // namespace bamos_expf_host_detail

// The inputs that need no polynomial, |x| >= 88 or nan: true and the result in *y (the special cases of glibc's __expf).
static inline __attribute__((always_inline)) bool bamos_expf_special(float x, float * y) {
    using namespace bamos_expf_host_detail;
    const uint32_t ix=FloatBits(x);
    const uint32_t abstop=(ix>>20)&0x7ff;
    if (abstop<(0x42b00000u>>20)) return false;
    if (ix==0xff800000u) { *y=0.0f; return true; }
    if (abstop>=(0x7f800000u>>20)) { *y=x+x; return true; }
    if (x>BitsFloat(0x42b17217u)) { *y=BitsFloat(0x7f800000u); return true; }
    if (x<BitsFloat(0xc2cff1b4u)) { *y=0.0f; return true; }
    if (x<BitsFloat(0xc2ce8ecfu)) { *y=BitsFloat(0x00000001u); return true; }
    return false;
}

// Always inlined, so that inside a function compiled for FMA the fma() calls become instructions.
static inline __attribute__((always_inline)) float bamos_expf_host(float x) {
    using namespace bamos_expf_host_detail;
    float Special;
    if (bamos_expf_special(x,&Special)) return Special;
    const double InvLn2N=BitsDouble(kInvLn2N);
    const double Shift=BitsDouble(kShift);
    const double xd=(double)x;
    double kd=std::fma(InvLn2N,xd,Shift);
    const uint64_t ki=DoubleBits(kd);
    kd=kd-Shift;
    const double r=std::fma(InvLn2N,xd,-kd);
    uint64_t t=kTab[ki%32];
    t+=ki<<(52-5);
    const double s=BitsDouble(t);
    const double z=std::fma(BitsDouble(kC0),r,BitsDouble(kC1));
    const double r2=r*r;
    double y=std::fma(BitsDouble(kC2),r,1.0);
    y=std::fma(z,r2,y);
    y=y*s;
    return (float)y;
}

// The same bits without fma(), for CPUs that lack the instruction. Only r = InvLn2N*x - k, where most digits cancel, needs
// the exact product. InvLn2N is therefore split into its upper 29 bits and the rest: x has 24 bits, so both products fit a
// double exactly, the first difference is exact as well, and r is rounded once, as in the fused operation. In the other
// steps the extra rounding is far below half a float ulp of the result; that it never changes the float is what
// test_bamos_no_fma shows for every input.
static inline __attribute__((always_inline)) float bamos_expf_split(float x) {
    using namespace bamos_expf_host_detail;
    float Special;
    if (bamos_expf_special(x,&Special)) return Special;
    const double Shift=BitsDouble(kShift);
    const double xd=(double)x;
    const double Upper=BitsDouble(kInvLn2NUpper)*xd;
    const double Lower=(BitsDouble(kInvLn2N)-BitsDouble(kInvLn2NUpper))*xd;
    double kd=(Upper+Lower)+Shift;
    const uint64_t ki=DoubleBits(kd);
    kd=kd-Shift;
    const double r=(Upper-kd)+Lower;
    uint64_t t=kTab[ki%32];
    t+=ki<<(52-5);
    const double s=BitsDouble(t);
    const double z=BitsDouble(kC0)*r+BitsDouble(kC1);
    const double r2=r*r;
    double y=BitsDouble(kC2)*r+1.0;
    y=z*r2+y;
    y=y*s;
    return (float)y;
}

#endif
