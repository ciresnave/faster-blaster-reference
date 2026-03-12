#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
FBR_EXPORT float slansb_(char *norm, char *uplo, int *n, int *k, float *ab, int *ldab, float *work) {
    int nn = *n, kk = *k, ldabv = *ldab;
    float value = 0.0f;
    
    if (nn == 0) return 0.0f;
    
    if (*norm == 'M' || *norm == 'm') {
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i <= kk && i + j < nn; i++) {
                float temp = fabsf(ab[i + j * ldabv]);
                if (temp > value) value = temp;
            }
        }
    }
    
    return value;
}

/* slansb: no-underscore C alias for Fortran-convention slansb_ */
FBR_EXPORT float slansb(char *norm, char *uplo, int *n, int *k, float *ab, int *ldab, float *work) {
    return slansb_(norm, uplo, n, k, ab, ldab, work);
}
