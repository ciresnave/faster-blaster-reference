/**
 * @file zgebal.c
 * @brief Reference implementation of ZGEBAL (Complex double matrix balance)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void zgebal_(char *job, int *n, double _Complex *a, int *lda,
    int *ilo, int *ihi, double *scale, int *info) {
    int nn = *n;
    *info = 0;
    *ilo = 1;
    *ihi = nn;
    if (nn <= 0) return;
    for (int i = 0; i < nn; i++) scale[i] = (double)1;
    if (*job == 'N' || *job == 'n') return;
    if (*job == 'S' || *job == 's' || *job == 'B' || *job == 'b') {
        for (int j = 0; j < nn; j++) {
            double rowsum = 0, colsum = 0;
            for (int i = 0; i < nn; i++) if (i != j) rowsum += (double)cabs(a[i + j * *lda]);
            for (int k = 0; k < nn; k++) if (k != j) colsum += (double)cabs(a[j + k * *lda]);
            if (rowsum > 0 && colsum > 0) {
                scale[j] = (double)sqrt((double)colsum / (double)rowsum);
                for (int k = 0; k < nn; k++) a[j + k * *lda] *= (double _Complex)scale[j];
                for (int i = 0; i < nn; i++) a[i + j * *lda] /= (double _Complex)scale[j];
            }
        }
    }
}


/* zgebal: C alias for Fortran-convention zgebal_ */
FBR_EXPORT void zgebal(char *job, int *n, double _Complex *a, int *lda,
    int *ilo, int *ihi, double *scale, int *info) {
    zgebal_(job, n, a, lda, ilo, ihi, scale, info);
}

