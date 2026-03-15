#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <string.h>
LAPACK_AUX FBR_EXPORT void zlascl_(char *type, int *kl, int *ku, double _Complex *cfrom, double _Complex *cto, int *m, int *n,
                        double _Complex *a, int *lda, int *info) {
    *info = 0;
    int mm = *m, nn = *n, ldav = *lda;
    double mul = (*cto) / (*cfrom);

    if (mm <= 0 || nn <= 0)
        return;

    for (int j = 0; j < nn; j++) {
        for (int i = 0; i < mm; i++) {
            a[i + j * ldav] *= mul;
        }
    }
}

/* zlascl: no-underscore C alias for Fortran-convention zlascl_ */
FBR_EXPORT void zlascl(char *type, int *kl, int *ku, double _Complex *cfrom, double _Complex *cto, int *m, int *n,
                        double _Complex *a, int *lda, int *info) {
    zlascl_(type, kl, ku, cfrom, cto, m, n, a, lda, info);
}
