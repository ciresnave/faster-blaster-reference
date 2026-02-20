#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"
#include <math.h>

extern void zlauu2_(char *, int *, double _Complex *, int *, int *);

LAPACK_AUX void zlauum_(char *uplo, int *n, double _Complex *a, int *lda, int *info) {
    zlauu2_(uplo, n, a, lda, info);
}
