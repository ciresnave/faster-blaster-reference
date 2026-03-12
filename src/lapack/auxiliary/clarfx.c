#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void clarfx_(char *side, char *trans, int *m, int *n, int *k, float _Complex *v, int *incv,
                        float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work) {
}

/* clarfx: no-underscore C alias for Fortran-convention clarfx_ */
FBR_EXPORT void clarfx(char *side, char *trans, int *m, int *n, int *k, float _Complex *v, int *incv,
                        float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work) {
    clarfx_(side, trans, m, n, k, v, incv, tau, c, ldc, work);
}
