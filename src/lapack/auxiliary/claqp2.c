#include "../../../include/complex_math_builtins.h"
#include "../laqp_pivot_internal.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void claqp2_(int *m, int *n, int *offset, float _Complex *a, int *lda, int *jpvt,
                                   float _Complex *tau, float *vn1, float *vn2, float _Complex *work) {
    const int steps =
        fb_claqp_panel_qr(*m, *n, *offset, fb_laqp_limit(*m, *n, *offset, *n), a, *lda, jpvt, tau, vn1, vn2);
    if (work != NULL) {
        fb_laqp_zero_cfloat(work, steps > 0 ? steps : 1);
    }
}
