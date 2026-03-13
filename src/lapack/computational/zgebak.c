/**
 * @file zgebak.c
 * @brief Reference implementation of ZGEBAK (Complex double backward balance transform)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zgebak_(char *job, char *side, int *n, int *ilo, int *ihi,
    double *scale, int *m, double _Complex *v, int *ldv, int *info) {
    *info = 0;
    int nn = *n, mm = *m;
    (void)nn;
    if (*m <= 0 || *n <= 0) return;
    if (*job == 'N' || *job == 'n') return;
    int ilo_0 = *ilo - 1, ihi_0 = *ihi - 1;
    if (*side == 'R' || *side == 'r') {
        for (int i = ilo_0; i <= ihi_0; i++) {
            double s = scale[i];
            for (int j = 0; j < mm; j++) v[i + j * *ldv] *= (double _Complex)s;
        }
    } else {
        for (int i = ilo_0; i <= ihi_0; i++) {
            double s = scale[i];
            for (int j = 0; j < mm; j++) v[i + j * *ldv] /= (double _Complex)s;
        }
    }
}

/* zgebak: C alias for Fortran-convention zgebak_ */
FBR_EXPORT void zgebak(char *job, char *side, int *n, int *ilo, int *ihi,
    double *scale, int *m, double _Complex *v, int *ldv, int *info) {
    zgebak_(job, side, n, ilo, ihi, scale, m, v, ldv, info);
}

