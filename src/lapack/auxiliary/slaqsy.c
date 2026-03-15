#include <blas_reference.h>

/**
 * @brief SLAQSY - Scale a symmetric matrix A by row/column scaling factors.
 * Sets A(i,j) := s(i)*A(i,j)*s(j) when scond < thresh, else sets equed='N'.
 */
LAPACK_AUX FBR_EXPORT void slaqsy_(char *uplo, int *n, float *a, int *lda, float *s, float *scond, float *amax, char *equed) {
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

/* slaqsy: no-underscore C alias for Fortran-convention slaqsy_ */
FBR_EXPORT void slaqsy(char *uplo, int *n, float *a, int *lda, float *s, float *scond, float *amax, char *equed) {
    slaqsy_(uplo, n, a, lda, s, scond, amax, equed);
}
