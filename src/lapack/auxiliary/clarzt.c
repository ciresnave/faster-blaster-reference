#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void clarzt_(char *side, char *trans, int *m, int *n, int *l, float _Complex *a, int *lda,
                        float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork) {
}

/* clarzt: no-underscore C alias for Fortran-convention clarzt_ */
FBR_EXPORT void clarzt(char *side, char *trans, int *m, int *n, int *l, float _Complex *a, int *lda,
                        float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork) {
    clarzt_(side, trans, m, n, l, a, lda, tau, c, ldc, work, lwork);
}
