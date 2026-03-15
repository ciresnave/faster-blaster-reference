#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlarzb_(char *side, char *trans, int *m, int *n, int *l, double _Complex *a, int *lda,
                        double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork) {
}

/* zlarzb: no-underscore C alias for Fortran-convention zlarzb_ */
FBR_EXPORT void zlarzb(char *side, char *trans, int *m, int *n, int *l, double _Complex *a, int *lda,
                        double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork) {
    zlarzb_(side, trans, m, n, l, a, lda, tau, c, ldc, work, lwork);
}
