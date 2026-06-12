#include "../laqp_pivot_internal.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void slaqp2_(int *m, int *n, int *offset, float *a, int *lda, int *jpvt, float *tau, float *vn1,
                                   float *vn2, float *work) {
    const int steps =
        fb_slaqp_panel_qr(*m, *n, *offset, fb_laqp_limit(*m, *n, *offset, *n), a, *lda, jpvt, tau, vn1, vn2);
    if (work != NULL) {
        fb_laqp_zero_float(work, steps > 0 ? steps : 1);
    }
}
