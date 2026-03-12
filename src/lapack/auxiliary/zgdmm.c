#include "blas_attributes.h"
#include <fbr_export.h>
#include "blas_complex.h"
/* zgdmm - General diagonal matrix multiply (double_complex) */

LAPACK_AUX
FBR_EXPORT void zgdmm_(const char *side, const int *m, const int *n, const double *d, const double *a, const int *lda, double *b,
            const int *ldb) {
    if (!side || !m || !n || !d || !a || !lda || !b || !ldb) {
        return;
    }
    int mm = *m;
    int nn = *n;
    int left = (*side == 'L' || *side == 'l');
    if (left) {
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < mm; i++) {
                int idx_d = 2 * i;
                int idx_a = 2 * (i + j * (*lda));
                int idx_b = 2 * (i + j * (*ldb));
                double d_re = d[idx_d];
                double d_im = d[idx_d + 1];
                double a_re = a[idx_a];
                double a_im = a[idx_a + 1];
                b[idx_b] = d_re * a_re - d_im * a_im;
                b[idx_b + 1] = d_re * a_im + d_im * a_re;
            }
        }
    } else {
        for (int j = 0; j < nn; j++) {
            int idx_d = 2 * j;
            double d_re = d[idx_d];
            double d_im = d[idx_d + 1];
            for (int i = 0; i < mm; i++) {
                int idx_a = 2 * (i + j * (*lda));
                int idx_b = 2 * (i + j * (*ldb));
                double a_re = a[idx_a];
                double a_im = a[idx_a + 1];
                b[idx_b] = a_re * d_re - a_im * d_im;
                b[idx_b + 1] = a_re * d_im + a_im * d_re;
            }
        }
    }
}

