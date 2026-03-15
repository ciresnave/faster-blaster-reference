#include <blas_reference.h>

/**
 * @brief SLAQHP - Scale a real symmetric/Hermitian packed float matrix A.
 * Treated as dense with lda. Sets A(i,j) := s(i)*A(i,j)*s(j) when scond < thresh.
 */
LAPACK_AUX FBR_EXPORT void slaqhp_(char *uplo, int *n, float *a, int *lda, float *s, float *scond, float *amax, char *equed) {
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