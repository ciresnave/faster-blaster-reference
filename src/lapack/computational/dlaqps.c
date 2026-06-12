/* Simplified panel factorization with column pivoting (double). */
#include "../laqp_pivot_internal.h"
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void dlaqps_(int *m, int *n, int *offset, int *nb, int *kb, double *a, int *lda, int *jpvt,
                                      double *tau, double *vn1, double *vn2, double *auxv, double *f, int *ldf) {
    const int steps = fb_dlaqp_panel_qr(*m, *n, *offset, *nb, a, *lda, jpvt, tau, vn1, vn2);
    *kb = steps;
    if (auxv != NULL) {
        fb_laqp_zero_double(auxv, *n);
    }
    if (f != NULL) {
        fb_laqp_zero_double(f, (*ldf > 0 && *nb > 0) ? (*ldf * *nb) : 0);
    }
}
