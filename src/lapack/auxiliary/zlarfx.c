#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlarfx_(char *side, char *trans, int *m, int *n, int *k, double _Complex *v, int *incv,
                        double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work) {
}

/* zlarfx: no-underscore C alias for Fortran-convention zlarfx_ */
FBR_EXPORT void zlarfx(char *side, char *trans, int *m, int *n, int *k, double _Complex *v, int *incv,
                        double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work) {
    zlarfx_(side, trans, m, n, k, v, incv, tau, c, ldc, work);
}
