#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>

/**
 * @brief ZLAQHP - Scale a complex double Hermitian packed matrix A by complex scaling.
 */
LAPACK_AUX FBR_EXPORT void zlaqhp_(char *uplo, int *n, double _Complex *a, int *lda, double _Complex *s, double _Complex *scond,
                        double _Complex *amax, char *equed) {
    double thresh = 0.1;
    int nn = *n;
    int lda_v = *lda;
    *equed = 'N';
    if (cabs(*amax) == 0.0 || cabs(*scond) >= thresh)
        return;
    *equed = 'Y';
    if (*uplo == 'U' || *uplo == 'u') {
        for (int j = 0; j < nn; j++)
            for (int i = 0; i <= j; i++)
                a[i + j * lda_v] *= s[i] * conj(s[j]);
    } else {
        for (int j = 0; j < nn; j++)
            for (int i = j; i < nn; i++)
                a[i + j * lda_v] *= s[i] * conj(s[j]);
    }
}

/* zlaqhp: no-underscore C alias for Fortran-convention zlaqhp_ */
FBR_EXPORT void zlaqhp(char *uplo, int *n, double _Complex *a, int *lda, double _Complex *s, double _Complex *scond,
                        double _Complex *amax, char *equed) {
    zlaqhp_(uplo, n, a, lda, s, scond, amax, equed);
}
