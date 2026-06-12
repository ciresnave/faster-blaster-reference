#include "../../../include/complex_math_builtins.h"
#include "../laqp_pivot_internal.h"
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void claqps_(int *m, int *n, int *offset, int *nb, int *kb, float _Complex *a, int *lda,
                                      int *jpvt, float _Complex *tau, float *vn1, float *vn2, float _Complex *auxv,
                                      float _Complex *f, int *ldf) {
    const int steps = fb_claqp_panel_qr(*m, *n, *offset, *nb, a, *lda, jpvt, tau, vn1, vn2);
    *kb = steps;
    if (auxv != NULL) {
        fb_laqp_zero_cfloat(auxv, *n);
    }
    if (f != NULL) {
        fb_laqp_zero_cfloat(f, (*ldf > 0 && *nb > 0) ? (*ldf * *nb) : 0);
    }
}
