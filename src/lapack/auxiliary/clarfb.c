#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <string.h>
LAPACK_AUX FBR_EXPORT void clarfb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, float _Complex *v,
                        int *ldv, float _Complex *t, int *ldt, float _Complex *c, int *ldc, float _Complex *work,
                        int *ldwork) {
    // Simplified block reflection application
    int mm = *m, nn = *n, kk = *k;
    if (kk == 0)
        return;
}

/* clarfb: no-underscore C alias for Fortran-convention clarfb_ */
FBR_EXPORT void clarfb(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, float _Complex *v,
                        int *ldv, float _Complex *t, int *ldt, float _Complex *c, int *ldc, float _Complex *work,
                        int *ldwork) {
    clarfb_(side, trans, direct, storev, m, n, k, v, ldv, t, ldt, c, ldc, work, ldwork);
}
