#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
FBR_EXPORT float slansp_(char *norm, char *uplo, int *n, float *ap, float *work) {
    int nn = *n;
    float value = 0.0f;
    
    if (nn == 0) return 0.0f;
    
    if (*norm == 'M' || *norm == 'm') {
        int k = 0;
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i <= j; i++) {
                float temp = fabsf(ap[k++]);
                if (temp > value) value = temp;
            }
        }
    } else if (*norm == 'F' || *norm == 'E' || *norm == 'f' || *norm == 'e') {
        float scale = 0.0f, sum = 1.0f;
        int k = 0;
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i <= j; i++) {
                float absa = fabsf(ap[k++]);
                if (absa > 0.0f) {
                    if (scale < absa) {
                        sum = 1.0f + sum * (scale / absa) * (scale / absa);
                        scale = absa;
                    } else {
                        sum += (absa / scale) * (absa / scale);
                    }
                }
            }
        }
        value = scale * sqrtf(sum);
    }
    
    return value;
}

/* slansp: no-underscore C alias for Fortran-convention slansp_ */
FBR_EXPORT float slansp(char *norm, char *uplo, int *n, float *ap, float *work) {
    return slansp_(norm, uplo, n, ap, work);
}
