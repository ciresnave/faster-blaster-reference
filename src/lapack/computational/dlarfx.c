/* dlarfx */
#include "../../../include/blas_attributes.h"
#include <blas_reference.h>


extern void dlarf_(const char *side, const int *m, const int *n, const double *v, const int *incv, const double *tau,
                   double *c, const int *ldc, double *work);

LAPACK_KERNEL FBR_EXPORT void dlarfx_(const char *side, int *m, int *n, double *v, double *tau, double *c, int *ldc,
                                      double *work, int *info) {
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

    dlarf_(side, m, n, v, &incv, tau, c, ldc, work);
}
