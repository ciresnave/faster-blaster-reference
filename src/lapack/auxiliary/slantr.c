#include "../include/complex_math_builtins.h"
float slantr_(char *norm, char *uplo, char *diag, int *m, int *n, float *a, int *lda, float *work) {
    int mm = *m, nn = *n, ldav = *lda;
    float value = 0.0f;
    
    if (mm == 0 || nn == 0) return 0.0f;
    
    if (*norm == 'M' || *norm == 'm') {
        if (*uplo == 'U' || *uplo == 'u') {
            for (int j = 0; j < nn; j++) {
                int imax = (j < mm) ? j : mm - 1;
                for (int i = 0; i <= imax; i++) {
                    float temp = fabsf(a[i + j * ldav]);
                    if (temp > value) value = temp;
                }
            }
        } else {
            for (int j = 0; j < nn; j++) {
                for (int i = j; i < mm; i++) {
                    float temp = fabsf(a[i + j * ldav]);
                    if (temp > value) value = temp;
                }
            }
        }
    }
    
    return value;
}

/* slantr: no-underscore C alias for Fortran-convention slantr_ */
float slantr(char *norm, char *uplo, char *diag, int *m, int *n, float *a, int *lda, float *work) {
    return slantr_(norm, uplo, diag, m, n, a, lda, work);
}
