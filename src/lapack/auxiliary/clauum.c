#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

extern void clauu2_(char *, int *, float _Complex *, int *, int *);

LAPACK_AUX FBR_EXPORT void clauum_(char *uplo, int *n, float _Complex *a, int *lda, int *info) {
    clauu2_(uplo, n, a, lda, info);
}

/* clauum: no-underscore C alias for Fortran-convention clauum_ */
FBR_EXPORT void clauum(char *uplo, int *n, float _Complex *a, int *lda, int *info) {
    clauum_(uplo, n, a, lda, info);
}
