#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
FBR_EXPORT double dlansp_(char *norm, char *uplo, int *n, double *ap, double *work) {
    int nn = *n;
    double value = 0.0;
    
    if (nn == 0) return 0.0;
    
    if (*norm == 'M' || *norm == 'm') {
        int k = 0;
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i <= j; i++) {
                double temp = fabs(ap[k++]);
                if (temp > value) value = temp;
            }
        }
    } else if (*norm == 'F' || *norm == 'E' || *norm == 'f' || *norm == 'e') {
        double scale = 0.0, sum = 1.0;
        int k = 0;
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i <= j; i++) {
                double absa = fabs(ap[k++]);
                if (absa > 0.0) {
                    if (scale < absa) {
                        sum = 1.0 + sum * (scale / absa) * (scale / absa);
                        scale = absa;
                    } else {
                        sum += (absa / scale) * (absa / scale);
                    }
                }
            }
        }
        value = scale * sqrt(sum);
    }
    
    return value;
}

/* dlansp: no-underscore C alias for Fortran-convention dlansp_ */
FBR_EXPORT double dlansp(char *norm, char *uplo, int *n, double *ap, double *work) {
    return dlansp_(norm, uplo, n, ap, work);
}
