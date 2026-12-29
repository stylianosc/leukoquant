// [leukoquant] The bit patterns of floats and doubles, read and written without breaking the aliasing rules.
#ifndef BAMOS_FLOAT_BITS_H
#define BAMOS_FLOAT_BITS_H

#include <cstring>

namespace bamos_bits {

inline unsigned bits_of(float x) {
    unsigned u;
    std::memcpy(&u, &x, 4);
    return u;
}
inline float float_of(unsigned u) {
    float x;
    std::memcpy(&x, &u, 4);
    return x;
}
inline unsigned long long bits_of(double x) {
    unsigned long long u;
    std::memcpy(&u, &x, 8);
    return u;
}
inline double double_of(unsigned long long u) {
    double x;
    std::memcpy(&x, &u, 8);
    return x;
}

}  // namespace bamos_bits

#endif  // BAMOS_FLOAT_BITS_H
