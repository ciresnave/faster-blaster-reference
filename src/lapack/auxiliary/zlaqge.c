#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlaqge_(int *m, int *n, double _Complex *a, int *lda, double *r, double *c, double *rowcnd,
                        double *colcnd, double *amax, char *equed) {
    int mm = *m, nn = *n, ldav = *lda;
    double thresh = 0.1;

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

/* zlaqge: no-underscore C alias for Fortran-convention zlaqge_ */
FBR_EXPORT void zlaqge(int *m, int *n, double _Complex *a, int *lda, double *r, double *c, double *rowcnd,
                        double *colcnd, double *amax, char *equed) {
    zlaqge_(m, n, a, lda, r, c, rowcnd, colcnd, amax, equed);
}
