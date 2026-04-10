/* slarfx */
#include <blas_reference.h>

extern void slarf_(const char *side, const int *m, const int *n, const float *v, const int *incv, const float *tau,
                   float *c, const int *ldc, float *work);

LAPACK_KERNEL FBR_EXPORT void slarfx_(const char *side, int *m, int *n, float *v, float *tau, float *c, int *ldc,
                                      float *work, int *info) {
    int incv = 1;

    if (info == NULL) {
        return;
    }

    *info = 0;
    if (side == NULL || m == NULL || n == NULL || ldc == NULL) {
        return;
    }

    if (side[0] != 'L' && side[0] != 'l' && side[0] != 'R' && side[0] != 'r') {
        *info = -1;
    } else if (*m < 0) {
        *info = -2;
    } else if (*n < 0) {
        *info = -3;
    } else if (*ldc < ((*m > 0) ? *m : 1)) {
        *info = -7;
    }

    if (*info != 0 || *m == 0 || *n == 0 || v == NULL || tau == NULL || c == NULL || work == NULL) {
        return;
    }

    slarf_(side, m, n, v, &incv, tau, c, ldc, work);
}
