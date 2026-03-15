#include <blas_reference.h>

/**
 * @brief SLAQSB - Scale a symmetric banded float matrix A by row/column scaling.
 * Treated as dense with lda. Sets A(i,j) := s(i)*A(i,j)*s(j) when scond < thresh.
 */
LAPACK_AUX FBR_EXPORT void slaqsb_(char *uplo, int *n, float *a, int *lda, float *s, float *scond, float *amax, char *equed) {
    float thresh = 0.1f;
    int nn = *n;
    int lda_v = *lda;
    *equed = 'N';
    if (*amax == 0.0f || *scond >= thresh)
        return;
    *equed = 'Y';
    if (*uplo == 'U' || *uplo == 'u') {
        for (int j = 0; j < nn; j++)
            for (int i = 0; i <= j; i++)
                a[i + j * lda_v] *= s[i] * s[j];
    } else {
        for (int j = 0; j < nn; j++)
            for (int i = j; i < nn; i++)
                a[i + j * lda_v] *= s[i] * s[j];
    }
}

/* slaqsb: no-underscore C alias for Fortran-convention slaqsb_ */
FBR_EXPORT void slaqsb(char *uplo, int *n, float *a, int *lda, float *s, float *scond, float *amax, char *equed) {
    slaqsb_(uplo, n, a, lda, s, scond, amax, equed);
}
