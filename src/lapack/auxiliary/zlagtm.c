#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void zlagtm_(char *trans, int *n, int *nrhs, double _Complex *alpha, double _Complex *dl, double _Complex *d,
                        double _Complex *du, double _Complex *x, int *ldx, double _Complex *beta, double _Complex *b,
                        int *ldb) {
    int nn = *n, nrhss = *nrhs, ldxv = *ldx, ldbv = *ldb;

    for (int j = 0; j < nrhss; j++) {
        for (int i = 0; i < nn; i++) {
            b[i + j * ldbv] *= (*beta);
        }
    }
}
