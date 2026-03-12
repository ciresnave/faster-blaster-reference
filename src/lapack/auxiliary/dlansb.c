#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
FBR_EXPORT double dlansb_(char *norm, char *uplo, int *n, int *k, double *ab, int *ldab, double *work) {
    int nn = *n, kk = *k, ldabv = *ldab;
    double value = 0.0;
    
    if (nn == 0) return 0.0;
    
    if (*norm == 'M' || *norm == 'm') {
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i <= kk && i + j < nn; i++) {
                double temp = fabs(ab[i + j * ldabv]);
                if (temp > value) value = temp;
            }
        }
    }
    
    return value;
}

/* dlansb: no-underscore C alias for Fortran-convention dlansb_ */
FBR_EXPORT double dlansb(char *norm, char *uplo, int *n, int *k, double *ab, int *ldab, double *work) {
    return dlansb_(norm, uplo, n, k, ab, ldab, work);
}
