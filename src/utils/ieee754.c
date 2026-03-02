/**
 * IEEE 754 Floating-Point Utilities
 * 
 * Low-level utilities for IEEE 754 manipulation and analysis.
 * Used for handling special values and ensuring strict compliance.
 */

#include "fbr_export.h"
#include <math.h>

/**
 * Check if a double is NaN
 */
FBR_EXPORT int fb_isnan(double x) {
    return isnan(x);
}

/**
 * Check if a double is infinite
 */
FBR_EXPORT int fb_isinf(double x) {
    return isinf(x);
}

/**
 * Check if a double is denormalized
 */
FBR_EXPORT int fb_isdenormal(double x) {
    // Denormal numbers have exponent == 0 and mantissa != 0
    if (x == 0.0) return 0;  // Zero is not denormal
    return fabs(x) < 2.2250738585072014e-308;  // Smallest normal double
}

/**
 * Get the next representable double (towards +infinity)
 */
FBR_EXPORT double fb_nextafter(double x, int direction) {
    unsigned char *bits = (unsigned char *)&x;
    unsigned long long *u64 = (unsigned long long *)bits;
    
    if (isnan(x)) return x;
    if (x == 0.0) return direction > 0 ? 5e-324 : -5e-324;  // Smallest denormal
    
    if (direction > 0) {
        (*u64)++;
    } else {
        (*u64)--;
    }
    
    return x;
}

/**
 * Additional IEEE 754 utility functions
 */

FBR_EXPORT int fb_isfinite(double x) {
    return isfinite(x);
}

FBR_EXPORT int fb_isnormal(double x) {
    return isnormal(x);
}

FBR_EXPORT double fb_copysign(double x, double y) {
    return copysign(x, y);
}

