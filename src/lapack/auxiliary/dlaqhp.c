#include <blas_reference.h>

/**
 * @brief DLAQHP - Scale a real symmetric/Hermitian packed double matrix A.
 */
LAPACK_AUX FBR_EXPORT void dlaqhp_(char *uplo, int *n, double *a, int *lda, double *s, double *scond, double *amax, char *equed) {
    double thresh = 0.1;
    int nn = *n;
    int lda_v = *lda;
    *equed = 'N';
    if (*amax == 0.0 || *scond >= thresh)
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