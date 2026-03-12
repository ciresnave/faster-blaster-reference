#include "blas_complex.h"
#include <fbr_export.h>

FBR_EXPORT double zlansb_(char *norm, char *uplo, int *n, int *k, double _Complex *ab, int *ldab, double *work) {
    int nn = *n, kk = *k, ldabv = *ldab;
    double value = 0.0;
    
    if (nn == 0) return 0.0;
    
    if (*norm == 'M' || *norm == 'm') {
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i <= kk && i + j < nn; i++) {
                double temp = cabs(ab[i + j * ldabv]);
                if (temp > value) value = temp;
            }
        }
    }
    
    return value;
}

/* zlansb: no-underscore C alias for Fortran-convention zlansb_ */
FBR_EXPORT double zlansb(char *norm, char *uplo, int *n, int *k, double _Complex *ab, int *ldab, double *work) {
    return zlansb_(norm, uplo, n, k, ab, ldab, work);
}
