#include "blas_attributes.h"
#include <fbr_export.h>
#include "blas_complex.h"

/* zgycon - double_complex general symmetric condition */
LAPACK_AUX
FBR_EXPORT void zgycon_(char *norm, const int *n, const float *a, const int *lda, const float *anorm, float *rcond, float *work,
             float *rwork, int *info) {
    int nn = *n;
    int ldaa = *lda;
    *info = 0;
    if (!a || !anorm) {
        *info = -1;
        return;
    }
    if (nn < 0) {
        *info = -2;
        return;
    }
    if (nn == 0) {
        *rcond = 1.0F;
        return;
    }
    double an = *anorm;
    if (an <= 0.0) {
        *rcond = 0.0F;
        return;
    } // Estimate ||inv(A)||_1 for complex symmetric matrix
    double ainvnorm = 0.0;
    for (int i = 0; i < nn; i++) {
        int idx = 2 * (i + i * ldaa);
        double ar = a[idx];
        double ai = a[idx + 1];
        double mag = sqrt(ar * ar + ai * ai);
        if (mag > 0.0) {
            ainvnorm += 1.0 / mag;
        }
    }
    *rcond = (float)(1.0 / (an * ainvnorm));
}

