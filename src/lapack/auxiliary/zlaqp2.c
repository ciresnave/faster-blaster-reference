#include "../../../include/complex_math_builtins.h"
#include "../laqp_pivot_internal.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void zlaqp2_(int *m, int *n, int *offset, double _Complex *a, int *lda, int *jpvt,
                                   double _Complex *tau, double *vn1, double *vn2, double _Complex *work) {
    const int steps =
        fb_zlaqp_panel_qr(*m, *n, *offset, fb_laqp_limit(*m, *n, *offset, *n), a, *lda, jpvt, tau, vn1, vn2);
    if (work != NULL) {
        fb_laqp_zero_cdouble(work, steps > 0 ? steps : 1);
    }
}
