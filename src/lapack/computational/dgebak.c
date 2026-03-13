/**
 * @file dgebak.c
 * @brief Reference implementation of DGEBAK (Double backward balance transform)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void dgebak_(char *job, char *side, int *n, int *ilo, int *ihi,
    double *scale, int *m, double *v, int *ldv, int *info) {
    *info = 0;
    int nn = *n, mm = *m;
    if (nn <= 0 || mm <= 0) return;
    if (*job == 'N' || *job == 'n') return;
    int ilo_0 = *ilo - 1, ihi_0 = *ihi - 1;
    /* Apply inverse scaling to eigenvectors */
    if (*side == 'R' || *side == 'r') {
        for (int i = ilo_0; i <= ihi_0; i++) {
            double s = scale[i];
            for (int j = 0; j < mm; j++) v[i + j * *ldv] *= s;
        }
    } else {
        for (int i = ilo_0; i <= ihi_0; i++) {
            double s = scale[i];
            for (int j = 0; j < mm; j++) v[i + j * *ldv] /= s;
        }
    }
}

/* dgebak: C alias for Fortran-convention dgebak_ */
FBR_EXPORT void dgebak(char *job, char *side, int *n, int *ilo, int *ihi,
    double *scale, int *m, double *v, int *ldv, int *info) {
    dgebak_(job, side, n, ilo, ihi, scale, m, v, ldv, info);
}

