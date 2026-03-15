#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

extern void zlauu2_(char *, int *, double _Complex *, int *, int *);

LAPACK_AUX FBR_EXPORT void zlauum_(char *uplo, int *n, double _Complex *a, int *lda, int *info) {
    zlauu2_(uplo, n, a, lda, info);
}

/* zlauum: no-underscore C alias for Fortran-convention zlauum_ */
FBR_EXPORT void zlauum(char *uplo, int *n, double _Complex *a, int *lda, int *info) {
    zlauum_(uplo, n, a, lda, info);
}
