#include "blas_complex.h"

double zlantr_(char *norm, char *uplo, char *diag, int *m, int *n, double _Complex *a, int *lda, double *work) {
    int mm = *m, nn = *n, ldav = *lda;
    double value = 0.0;
    
    if (mm == 0 || nn == 0) return 0.0;
    
    if (*norm == 'M' || *norm == 'm') {
        if (*uplo == 'U' || *uplo == 'u') {
            for (int j = 0; j < nn; j++) {
                int imax = (j < mm) ? j : mm - 1;
                for (int i = 0; i <= imax; i++) {
                    double temp = cabs(a[i + j * ldav]);
                    if (temp > value) value = temp;
                }
            }
        } else {
            for (int j = 0; j < nn; j++) {
                for (int i = j; i < mm; i++) {
                    double temp = cabs(a[i + j * ldav]);
                    if (temp > value) value = temp;
                }
            }
        }
    }
    
    return value;
}

/* zlantr: no-underscore C alias for Fortran-convention zlantr_ */
double zlantr(char *norm, char *uplo, char *diag, int *m, int *n, double _Complex *a, int *lda, double *work) {
    return zlantr_(norm, uplo, diag, m, n, a, lda, work);
}
