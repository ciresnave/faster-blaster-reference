#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void clacrm_(int *m, int *n, float _Complex *a, int *lda, float *b, int *ldb, float _Complex *c, int *ldc) {
    int mm = *m, nn = *n, ldav = *lda, ldbv = *ldb, ldcv = *ldc;

    if (mm <= 0 || nn <= 0) {
        return;
    }

    for (int j = 0; j < nn; j++) {
        for (int i = 0; i < mm; i++) {
            float _Complex sum = 0.0f;
            for (int k = 0; k < nn; k++) {
                sum += a[i + k * ldav] * b[k + j * ldbv];
            }
            c[i + j * ldcv] = sum;
        }
    }
}

