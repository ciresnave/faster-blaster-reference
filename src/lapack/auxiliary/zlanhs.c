#include "blas_complex.h"

double zlanhs_(char *norm, int *n, double _Complex *a, int *lda, double *work) {
    int nn = *n, ldav = *lda;
    double value = 0.0;
    
    if (nn == 0) return 0.0;
    
    if (*norm == 'M' || *norm == 'm') {
        for (int j = 0; j < nn; j++) {
            int imax = (j + 1 < nn) ? j + 1 : nn - 1;
            for (int i = 0; i <= imax; i++) {
                double temp = cabs(a[i + j * ldav]);
                if (temp > value) value = temp;
            }
        }
    }
    
    return value;
}

/* zlanhs: no-underscore C alias for Fortran-convention zlanhs_ */
double zlanhs(char *norm, int *n, double _Complex *a, int *lda, double *work) {
    return zlanhs_(norm, n, a, lda, work);
}
