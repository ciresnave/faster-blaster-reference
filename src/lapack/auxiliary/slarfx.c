/* slarfx - Apply a real Householder reflector with argument validation */
#include <blas_reference.h>

extern void slarfx2_(char *side, int *m, int *n, float *v, float *tau, float *c, int *ldc, float *work);

LAPACK_AUX FBR_EXPORT void slarfx_(const char *side, int *m, int *n, float *v, float *tau, float *c, int *ldc,
                                   float *work, int *info) {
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
    if (*m == 0 || *n == 0 || *tau == 0.0F) {
        return;
    }

    char side_copy = (char)side[0];
    slarfx2_(&side_copy, m, n, v, tau, c, ldc, work);
}