/* slaqps - QR with column pivoting (rank-revealing partial factorization)
 * Computes up to nb columns of A(:,1:n) starting at row offset. */
#include "../laqp_pivot_internal.h"
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void slaqps_(int *m, int *n, int *offset, int *nb, int *kb, float *a, int *lda, int *jpvt,
                                      float *tau, float *vn1, float *vn2, float *auxv, float *f, int *ldf) {
    const int steps = fb_slaqp_panel_qr(*m, *n, *offset, *nb, a, *lda, jpvt, tau, vn1, vn2);
    *kb = steps;
    if (auxv != NULL) {
        fb_laqp_zero_float(auxv, *n);
    }
    if (f != NULL) {
        fb_laqp_zero_float(f, (*ldf > 0 && *nb > 0) ? (*ldf * *nb) : 0);
    }
}
