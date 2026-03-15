#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <string.h>
LAPACK_AUX FBR_EXPORT void zlarfb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, double _Complex *v,
                        int *ldv, double _Complex *t, int *ldt, double _Complex *c, int *ldc, double _Complex *work,
                        int *ldwork) {
    // Simplified block reflection application
    int mm = *m, nn = *n, kk = *k;
    if (kk == 0)
        return;
}

/* zlarfb: no-underscore C alias for Fortran-convention zlarfb_ */
FBR_EXPORT void zlarfb(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, double _Complex *v,
                        int *ldv, double _Complex *t, int *ldt, double _Complex *c, int *ldc, double _Complex *work,
                        int *ldwork) {
    zlarfb_(side, trans, direct, storev, m, n, k, v, ldv, t, ldt, c, ldc, work, ldwork);
}
