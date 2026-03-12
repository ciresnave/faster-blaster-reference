#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlacrm_(int *m, int *n, double _Complex *a, int *lda, double *b, int *ldb, double _Complex *c,
                        int *ldc) {
    int mm = *m, nn = *n, ldav = *lda, ldbv = *ldb, ldcv = *ldc;

    for (int j = 0; j < nn; j++) {
        for (int i = 0; i < mm; i++) {
            double _Complex sum = 0.0;
            for (int k = 0; k < nn; k++) {
                sum += a[i + k * ldav] * b[k + j * ldbv];
            }
            c[i + j * ldcv] = sum;
        }
    }
}

/* zlacrm: no-underscore C alias for Fortran-convention zlacrm_ */
FBR_EXPORT void zlacrm(int *m, int *n, double _Complex *a, int *lda, double *b, int *ldb, double _Complex *c,
                        int *ldc) {
    zlacrm_(m, n, a, lda, b, ldb, c, ldc);
}
