#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <string.h>
LAPACK_AUX FBR_EXPORT void clascl_(char *type, int *kl, int *ku, float _Complex *cfrom, float _Complex *cto, int *m, int *n,
                        float _Complex *a, int *lda, int *info) {
    *info = 0;
    int mm = *m, nn = *n, ldav = *lda;
    float mul = (*cto) / (*cfrom);

    if (mm <= 0 || nn <= 0)
        return;

    for (int j = 0; j < nn; j++) {
        for (int i = 0; i < mm; i++) {
            a[i + j * ldav] *= mul;
        }
    }
}

/* clascl: no-underscore C alias for Fortran-convention clascl_ */
FBR_EXPORT void clascl(char *type, int *kl, int *ku, float _Complex *cfrom, float _Complex *cto, int *m, int *n,
                        float _Complex *a, int *lda, int *info) {
    clascl_(type, kl, ku, cfrom, cto, m, n, a, lda, info);
}
