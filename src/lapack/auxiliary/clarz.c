#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void clarz_(char *side, char *trans, int *m, int *n, int *l, float _Complex *a, int *lda,
                       float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork) {
}

/* clarz: no-underscore C alias for Fortran-convention clarz_ */
FBR_EXPORT void clarz(char *side, char *trans, int *m, int *n, int *l, float _Complex *a, int *lda,
                       float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork) {
    clarz_(side, trans, m, n, l, a, lda, tau, c, ldc, work, lwork);
}
