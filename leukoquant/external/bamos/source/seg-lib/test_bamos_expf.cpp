// [leukoquant] Exhaustive test: bamos_expf_host (_bamos_expf.h) against the expf of the C library this program runs
// with, for ALL 2^32 float bit patterns. Run it in the Debian 12 container (glibc 2.36) on a node with FMA: there the
// two must agree on every input (a NaN matches any NaN). With another glibc (the bare nodes have 2.17, a different
// algorithm) the comparison is informational and the exit code is 0.
// Build: g++ -O2 -fopenmp -I. test_bamos_expf.cpp -o test_bamos_expf
#include "_bamos_expf.h"

#include <gnu/libc-version.h>

#include <cstdio>
#include <cstdlib>

BAMOS_EXPF_CLONES
static long long CountMismatches(uint32_t Begin, uint32_t End, uint32_t * First, int MaxFirst, int * NumFirst) {
    long long Bad=0;
    for (uint64_t u=Begin; u<End; u++) {
        const float x=bamos_expf_host_detail::BitsFloat((uint32_t)u);
        const float a=bamos_expf_host(x);
        const float b=expf(x);
        const uint32_t ua=bamos_expf_host_detail::FloatBits(a), ub=bamos_expf_host_detail::FloatBits(b);
        const bool BothNan=(a!=a)&&(b!=b);
        if (ua!=ub && !BothNan) {
            if (*NumFirst<MaxFirst) First[(*NumFirst)++]=(uint32_t)u;
            Bad++;
        }
    }
    return Bad;
}

int main() {
    const char * Version=gnu_get_libc_version();
    long long Total=0;
    uint32_t First[10]; int NumFirst=0;
    const int Chunks=256;
    for (int c=0; c<Chunks; c++) {
        const uint32_t Begin=(uint32_t)((uint64_t)c<<24), End=(uint32_t)(((uint64_t)(c+1)<<24)-0);
        Total+=CountMismatches(Begin, (c==Chunks-1)?0xffffffffu:End, First, 10, &NumFirst);
    }
    // the last input, 0xffffffff, is a NaN: both are NaN
    printf("glibc %s: %lld mismatches of 2^32 inputs\n", Version, Total);
    for (int i=0; i<NumFirst; i++) {
        const float x=bamos_expf_host_detail::BitsFloat(First[i]);
        printf("  x=%a (0x%08x)  host=%a  libm=%a\n", x, First[i], bamos_expf_host(x), expf(x));
    }
    int Major=0, Minor=0;
    sscanf(Version, "%d.%d", &Major, &Minor);
    if (Major<2 || (Major==2 && Minor<28)) {
        printf("glibc older than 2.28: its expf is another algorithm; informational only, run in the container\n");
        return 0;
    }
    return Total==0 ? 0 : 1;
}
