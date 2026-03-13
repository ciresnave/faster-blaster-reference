/**
 * @file cgebal.c
 * @brief Reference implementation of CGEBAL (Complex single matrix balance)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void cgebal_(char *job, int *n, float _Complex *a, int *lda,
    int *ilo, int *ihi, float *scale, int *info) {
    int nn = *n;
    *info = 0;
    *ilo = 1;
    *ihi = nn;
    if (nn <= 0) return;
    for (int i = 0; i < nn; i++) scale[i] = (float)1;
    if (*job == 'N' || *job == 'n') return;
    if (*job == 'S' || *job == 's' || *job == 'B' || *job == 'b') {
        for (int j = 0; j < nn; j++) {
            float rowsum = 0, colsum = 0;
            for (int i = 0; i < nn; i++) if (i != j) rowsum += (float)cabsf(a[i + j * *lda]);
            for (int k = 0; k < nn; k++) if (k != j) colsum += (float)cabsf(a[j + k * *lda]);
            if (rowsum > 0 && colsum > 0) {
                scale[j] = (float)sqrt((double)colsum / (double)rowsum);
                for (int k = 0; k < nn; k++) a[j + k * *lda] *= (float _Complex)scale[j];
                for (int i = 0; i < nn; i++) a[i + j * *lda] /= (float _Complex)scale[j];
            }
        }
    }
}


/* cgebal: C alias for Fortran-convention cgebal_ */
FBR_EXPORT void cgebal(char *job, int *n, float _Complex *a, int *lda,
    int *ilo, int *ihi, float *scale, int *info) {
    cgebal_(job, n, a, lda, ilo, ihi, scale, info);
}

