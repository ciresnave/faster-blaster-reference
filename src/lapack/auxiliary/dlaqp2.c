#include "../laqp_pivot_internal.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void dlaqp2_(int *m, int *n, int *offset, double *a, int *lda, int *jpvt, double *tau,
                                   double *vn1, double *vn2, double *work) {
    const int steps =
        fb_dlaqp_panel_qr(*m, *n, *offset, fb_laqp_limit(*m, *n, *offset, *n), a, *lda, jpvt, tau, vn1, vn2);
    if (work != NULL) {
        fb_laqp_zero_double(work, steps > 0 ? steps : 1);
    }
}
