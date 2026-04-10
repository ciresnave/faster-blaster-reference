#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlaqps_(char *uplo, int *n, double _Complex *a, int *lda, double _Complex *s, double _Complex *scond,
                        double _Complex *amax, char *equed) {
    *equed = 'N';
}

