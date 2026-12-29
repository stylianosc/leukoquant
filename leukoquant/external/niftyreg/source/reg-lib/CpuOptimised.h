/** @file CpuOptimised.h
 * [leukoquant] Switch between the optimised CPU code and the original. Both do the same arithmetic on the same numbers in the
 * same order, so the results are the same bit for bit; the optimised code does several independent sums side by side (SIMD) and
 * leaves out work whose result is not used.
 */
#pragma once

namespace NiftyReg::Cpu {
/// true (default): optimised; false: the original code.
void SetOptimised(bool optimised);
bool IsOptimised();
}

/// Compile a function for AVX2 and AVX as well as for the oldest supported processor; the program picks one when it starts. They
/// bring wider registers but, without fused multiply-add, the same rounding, so the choice does not change any result.
/// Running totals in the innermost loops of such functions are separate variables, not arrays: gcc keeps an array that is
/// indexed by a loop in memory, and an addition that waits for the previous one to reach memory takes three times as long.
#if defined(__GNUC__) && !defined(__clang__) && defined(__x86_64__)
#define NR_CPU_CLONES __attribute__((target_clones("avx2", "avx", "default")))
#else
#define NR_CPU_CLONES
#endif

#if defined(__GNUC__)
namespace NiftyReg::Cpu {
/// Eight values side by side, computed together in one register of AVX, or in two of the oldest processors
typedef float Lanes __attribute__((vector_size(32)));
/// The same anywhere in an array of floats. Not memcpy into Lanes: gcc 9 takes that through the stack.
typedef float UnalignedLanes __attribute__((vector_size(32), aligned(4), may_alias));

inline __attribute__((always_inline)) Lanes Load(const float *from) { return *reinterpret_cast<const UnalignedLanes*>(from); }
inline __attribute__((always_inline)) void Store(float *to, const Lanes lanes) { *reinterpret_cast<UnalignedLanes*>(to) = lanes; }
}
#endif
