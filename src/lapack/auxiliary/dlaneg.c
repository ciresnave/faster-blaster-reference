/* dlaneg - Double precision negative eigenvalue count */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT int dlaneg_(const int *n, const double *d, const double *lld, const double *sigma,
                                  const double *pivmin, const int *r) {
    (void)lld;
    (void)pivmin;
    (void)r;
    if (*n < 0) {
        return 0;
    }
    int count = 0;
    for (int i = 0; i < *n; i++) {
        double pivot = d[i] - *sigma;
        if (pivot < 0.0) {
            count++;
        }
    }
    return count;
}
