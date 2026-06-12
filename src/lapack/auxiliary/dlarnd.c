/* dlarnd - Generate a random number from a uniform or normal distribution */
#include <blas_reference.h>

#include <math.h>

extern double dlaran_(int *iseed);

LAPACK_AUX FBR_EXPORT double dlarnd_(int *idist, int *iseed) {
    const double two_pi = 6.28318530717958647692528676655900576839;
    const double t1 = dlaran_(iseed);

    if (*idist == 1) {
        return t1;
    }
    if (*idist == 2) {
        return 2.0 * t1 - 1.0;
    }
    if (*idist == 3) {
        const double t2 = dlaran_(iseed);
        return sqrt(-2.0 * log(t1)) * cos(two_pi * t2);
    }
    return 0.0;
}
