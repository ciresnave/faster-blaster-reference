/* cggbal */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void cggbal_(const char *job, const int *n, float _Complex *a, const int *lda,
                                      float _Complex *b, const int *ldb, int *ilo, int *ihi, float *lscale,
                                      float *rscale, float *work, int *info) {
    (void)job;
    (void)a;
    (void)b;
    (void)work;

    *info = 0;
    if (job[0] != 'N' && job[0] != 'P' && job[0] != 'S' && job[0] != 'B') {
        *info = -1;
        return;
    }
    if (*n < 0) {
        *info = -2;
        return;
    }
    if (*lda < *n) {
        *info = -4;
        return;
    }
    if (*ldb < *n) {
        *info = -6;
        return;
    }

    *ilo = 1;
    *ihi = *n;
    for (int i = 0; i < *n; ++i) {
        lscale[i] = 1.0F;
        rscale[i] = 1.0F;
    }
}
