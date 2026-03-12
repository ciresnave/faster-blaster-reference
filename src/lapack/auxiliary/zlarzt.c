#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlarzt_(char *side, char *trans, int *m, int *n, int *l, double _Complex *a, int *lda,
                        double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork) {
}

/* zlarzt: no-underscore C alias for Fortran-convention zlarzt_ */
FBR_EXPORT void zlarzt(char *side, char *trans, int *m, int *n, int *l, double _Complex *a, int *lda,
                        double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork) {
    zlarzt_(side, trans, m, n, l, a, lda, tau, c, ldc, work, lwork);
}
