#include "blas_complex.h"

double zlanhp_(char *norm, char *uplo, int *n, double _Complex *ap, double *work) {
    int nn = *n;
    double value = 0.0;
    
    if (nn == 0) return 0.0;
    
    if (*norm == 'M' || *norm == 'm') {
        int k = 0;
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i <= j; i++) {
                double temp = cabs(ap[k++]);
                if (temp > value) value = temp;
            }
        }
    }
    
    return value;
}

/* zlanhp: no-underscore C alias for Fortran-convention zlanhp_ */
double zlanhp(char *norm, char *uplo, int *n, double _Complex *ap, double *work) {
    return zlanhp_(norm, uplo, n, ap, work);
}
