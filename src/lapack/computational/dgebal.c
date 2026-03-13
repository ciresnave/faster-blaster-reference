/**
 * @file dgebal.c
 * @brief Reference implementation of DGEBAL (Double matrix balance)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void dgebal_(char *job, int *n, double *a, int *lda,
    int *ilo, int *ihi, double *scale, int *info) {
    int nn = *n;
    *info = 0;
    *ilo = 1;
    *ihi = nn;
    if (nn <= 0) return;
    for (int i = 0; i < nn; i++) scale[i] = (double)1;
    if (*job == 'N' || *job == 'n') return;

    /* Simplified reference: just compute row/col norms and scale by their geometric mean */
    if (*job == 'S' || *job == 's' || *job == 'B' || *job == 'b') {
        for (int j = 0; j < nn; j++) {
            double rowsum = 0, colsum = 0;
            for (int i = 0; i < nn; i++) if (i != j) rowsum += (double)fabs((double)a[i + j * *lda]);
            for (int k = 0; k < nn; k++) if (k != j) colsum += (double)fabs((double)a[j + k * *lda]);
            if (rowsum > 0 && colsum > 0) {
                scale[j] = (double)sqrt((double)colsum / (double)rowsum);
                /* Apply scaling: row j scales by 1/scale, col j by scale */
                for (int k = 0; k < nn; k++) a[j + k * *lda] *= scale[j];
                for (int i = 0; i < nn; i++) a[i + j * *lda] /= scale[j];
            }
        }
    }
}

/* dgebal: C alias for Fortran-convention dgebal_ */
FBR_EXPORT void dgebal(char *job, int *n, double *a, int *lda,
    int *ilo, int *ihi, double *scale, int *info) {
    dgebal_(job, n, a, lda, ilo, ihi, scale, info);
}

