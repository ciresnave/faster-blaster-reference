#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void clacrm_(int *m, int *n, float _Complex *a, int *lda, float *b, int *ldb, float _Complex *c, int *ldc) {
    int mm = *m, nn = *n, ldav = *lda, ldbv = *ldb, ldcv = *ldc;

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
