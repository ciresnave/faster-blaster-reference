#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void claqge_(int *m, int *n, float _Complex *a, int *lda, float *r, float *c, float *rowcnd, float *colcnd,
                        float *amax, char *equed) {
    int mm = *m, nn = *n, ldav = *lda;
    float thresh = 0.1f;

    *equed = 'N';
    if (*rowcnd >= thresh && *colcnd >= thresh)
        return;

    if (*rowcnd < thresh && *colcnd >= thresh) {
        *equed = 'R';
        for (int i = 0; i < mm; i++) {
            for (int j = 0; j < nn; j++) {
                a[i + j * ldav] *= r[i];
            }
        }
    } else if (*rowcnd >= thresh && *colcnd < thresh) {
        *equed = 'C';
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < mm; i++) {
                a[i + j * ldav] *= c[j];
            }
        }
    } else {
        *equed = 'B';
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < mm; i++) {
                a[i + j * ldav] *= r[i] * c[j];
            }
        }
    }
}

/* claqge: no-underscore C alias for Fortran-convention claqge_ */
FBR_EXPORT void claqge(int *m, int *n, float _Complex *a, int *lda, float *r, float *c, float *rowcnd, float *colcnd,
                        float *amax, char *equed) {
    claqge_(m, n, a, lda, r, c, rowcnd, colcnd, amax, equed);
}
