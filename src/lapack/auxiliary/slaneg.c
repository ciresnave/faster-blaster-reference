/* slaneg - Count negative eigenvalues */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT int slaneg_(const int *n, const float *d, const float *lld, const float *sigma,
                                  const float *pivmin, const int *r) {
    (void)lld;
    (void)pivmin;
    (void)r;
    if (*n < 0) {
        return 0;
    }
    int count = 0;
    for (int i = 0; i < *n; i++) {
        float pivot = d[i] - *sigma;
        if (pivot < 0.0F) {
            count++;
        }
    }
    return count;
}
