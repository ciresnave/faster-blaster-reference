#include "../../../include/complex_math_builtins.h"
#include "../laqp_pivot_internal.h"
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zlaqps_(int *m, int *n, int *offset, int *nb, int *kb, double _Complex *a, int *lda,
                                      int *jpvt, double _Complex *tau, double *vn1, double *vn2, double _Complex *auxv,
                                      double _Complex *f, int *ldf) {
    const int steps = fb_zlaqp_panel_qr(*m, *n, *offset, *nb, a, *lda, jpvt, tau, vn1, vn2);
    *kb = steps;
    if (auxv != NULL) {
        fb_laqp_zero_cdouble(auxv, *n);
    }
    if (f != NULL) {
        fb_laqp_zero_cdouble(f, (*ldf > 0 && *nb > 0) ? (*ldf * *nb) : 0);
    }
}
