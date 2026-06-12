/* slarnd - Generate a random number from a uniform or normal distribution */
#include <blas_reference.h>

#include <math.h>

extern float slaran_(int *iseed);

LAPACK_AUX FBR_EXPORT float slarnd_(int *idist, int *iseed) {
    const float two_pi = 6.2831853071795864769F;
    const float t1 = slaran_(iseed);

    if (*idist == 1) {
        return t1;
    }
    if (*idist == 2) {
        return 2.0F * t1 - 1.0F;
    }
    if (*idist == 3) {
        const float t2 = slaran_(iseed);
        return sqrtf(-2.0F * logf(t1)) * cosf(two_pi * t2);
    }
    return 0.0F;
}
