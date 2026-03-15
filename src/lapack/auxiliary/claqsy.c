#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>

/**
 * @brief CLAQSY - Scale a complex symmetric matrix A by complex scaling factors.
 * Sets A(i,j) := s(i)*A(i,j)*s(j) when |scond| < thresh.
 */
LAPACK_AUX FBR_EXPORT void claqsy_(char *uplo, int *n, float _Complex *a, int *lda, float _Complex *s, float _Complex *scond,
                        float _Complex *amax, char *equed) {
    float thresh = 0.1f;
    int nn = *n;
    int lda_v = *lda;
    *equed = 'N';
    if (cabsf(*amax) == 0.0f || cabsf(*scond) >= thresh)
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

/* claqsy: no-underscore C alias for Fortran-convention claqsy_ */
FBR_EXPORT void claqsy(char *uplo, int *n, float _Complex *a, int *lda, float _Complex *s, float _Complex *scond,
                        float _Complex *amax, char *equed) {
    claqsy_(uplo, n, a, lda, s, scond, amax, equed);
}
