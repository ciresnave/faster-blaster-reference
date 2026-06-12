/* dlarfx - Apply a real Householder reflector with argument validation */
#include <blas_reference.h>

extern void dlarfx2_(char *side, int *m, int *n, double *v, double *tau, double *c, int *ldc, double *work);

LAPACK_AUX FBR_EXPORT void dlarfx_(const char *side, int *m, int *n, double *v, double *tau, double *c, int *ldc,
                                   double *work, int *info) {
    if (info == NULL) {
        return;
    }

    *info = 0;

    if (side == NULL || m == NULL || n == NULL || ldc == NULL || v == NULL || tau == NULL || c == NULL ||
        work == NULL) {
        return;
    }

    if (!(side[0] == 'L' || side[0] == 'l' || side[0] == 'R' || side[0] == 'r')) {
        *info = -1;
        return;
    }
    if (*m < 0) {
        *info = -2;
        return;
    }
    if (*n < 0) {
        *info = -3;
        return;
    }
    if (*ldc < ((*m > 1) ? *m : 1)) {
        *info = -7;
        return;
    }
    if (*m == 0 || *n == 0 || *tau == 0.0) {
        return;
    }

    char side_copy = (char)side[0];
    dlarfx2_(&side_copy, m, n, v, tau, c, ldc, work);
}