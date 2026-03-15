/* zlanhs — Compute the norm of an upper Hessenberg matrix (complex double) */
#include <blas_reference.h>
#include <math.h>

/*
 * Upper Hessenberg: H(i,j) = 0 for i > j+1
 * Valid elements per column j: rows 0..min(j+1, n-1)
 */
LAPACK_AUX FBR_EXPORT double zlanhs_(char *norm, int *n, double _Complex *a, int *lda, double *work) {
    int nn = *n;
    int ldav = *lda;
    double value = 0.0;

    if (nn == 0) return 0.0;

    char c = (*norm == 'M' || *norm == 'm')                   ? 'M'
             : (*norm == '1' || *norm == 'O' || *norm == 'o') ? '1'
             : (*norm == 'I' || *norm == 'i')                 ? 'I'
                                                              : 'F';

    if (c == 'M') {
        for (int j = 0; j < nn; j++) {
            int imax = (j + 1 < nn) ? j + 1 : nn - 1;
            for (int i = 0; i <= imax; i++) {
                double tmp = cabs(a[i + j * ldav]);
                if (tmp > value)
                    value = tmp;
            }
        }
    } else if (c == '1') {
        for (int j = 0; j < nn; j++) {
            int imax = (j + 1 < nn) ? j + 1 : nn - 1;
            double colsum = 0.0;
            for (int i = 0; i <= imax; i++)
                colsum += cabs(a[i + j * ldav]);
            if (colsum > value)
                value = colsum;
        }
    } else if (c == 'I') {
        for (int i = 0; i < nn; i++)
            work[i] = 0.0;
        for (int j = 0; j < nn; j++) {
            int imax = (j + 1 < nn) ? j + 1 : nn - 1;
            for (int i = 0; i <= imax; i++)
                work[i] += cabs(a[i + j * ldav]);
        }
        for (int i = 0; i < nn; i++)
            if (work[i] > value)
                value = work[i];
    } else {
        /* Frobenius with scaled accumulation */
        double scale = 0.0, sumsq = 1.0;
        for (int j = 0; j < nn; j++) {
            int imax = (j + 1 < nn) ? j + 1 : nn - 1;
            for (int i = 0; i <= imax; i++) {
                double re = creal(a[i + j * ldav]);
                double im = cimag(a[i + j * ldav]);
                if (re != 0.0) {
                    double absr = fabs(re);
                    if (scale < absr) {
                        sumsq = 1.0 + sumsq * (scale / absr) * (scale / absr);
                        scale = absr;
                    } else
                        sumsq += (absr / scale) * (absr / scale);
                }
                if (im != 0.0) {
                    double absi = fabs(im);
                    if (scale < absi) {
                        sumsq = 1.0 + sumsq * (scale / absi) * (scale / absi);
                        scale = absi;
                    } else
                        sumsq += (absi / scale) * (absi / scale);
                }
            }
        }
        value = scale * sqrt(sumsq);
    }
    return value;
}

/* zlanhs: no-underscore C alias for Fortran-convention zlanhs_ */
double zlanhs(char *norm, int *n, double _Complex *a, int *lda, double *work) {
    return zlanhs_(norm, n, a, lda, work);
}
