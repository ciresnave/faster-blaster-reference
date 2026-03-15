#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>

/**
 * @brief ZLAQSB - Scale a complex double symmetric banded matrix A by complex scaling.
 */
LAPACK_AUX FBR_EXPORT void zlaqsb_(char *uplo, int *n, double _Complex *a, int *lda, double _Complex *s, double _Complex *scond,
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
                a[i + j * lda_v] *= s[i] * s[j];
    } else {
        for (int j = 0; j < nn; j++)
            for (int i = j; i < nn; i++)
                a[i + j * lda_v] *= s[i] * s[j];
    }
}

/* zlaqsb: no-underscore C alias for Fortran-convention zlaqsb_ */
FBR_EXPORT void zlaqsb(char *uplo, int *n, double _Complex *a, int *lda, double _Complex *s, double _Complex *scond,
                        double _Complex *amax, char *equed) {
    zlaqsb_(uplo, n, a, lda, s, scond, amax, equed);
}
