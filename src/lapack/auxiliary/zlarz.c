#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlarz_(char *side, char *trans, int *m, int *n, int *l, double _Complex *a, int *lda,
                       double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork) {
}

/* zlarz: no-underscore C alias for Fortran-convention zlarz_ */
FBR_EXPORT void zlarz(char *side, char *trans, int *m, int *n, int *l, double _Complex *a, int *lda,
                       double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork) {
    zlarz_(side, trans, m, n, l, a, lda, tau, c, ldc, work, lwork);
}
