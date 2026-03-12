/* dlanhs — Compute the norm of an upper Hessenberg matrix (double precision) */
#include <blas_reference.h>
#include <math.h>

FBR_EXPORT void dlanhs_(const char *norm, int *n, double *a, int *lda, double *work, double *result) {
    int nn = *n;
    int ldav = *lda;
    double value = 0.0;

    if (nn == 0) {
        *result = 0.0;
        return;
    }

    char c = (*norm == 'M' || *norm == 'm')                   ? 'M'
             : (*norm == '1' || *norm == 'O' || *norm == 'o') ? '1'
             : (*norm == 'I' || *norm == 'i')                 ? 'I'
                                                              : 'F';

    if (c == 'M') {
        for (int j = 0; j < nn; j++) {
            int imax = (j + 1 < nn) ? j + 1 : nn - 1;
            for (int i = 0; i <= imax; i++) {
                double tmp = fabs(a[i + j * ldav]);
                if (tmp > value) {
                    value = tmp;
                }
            }
        }
    } else if (c == '1') {
        for (int j = 0; j < nn; j++) {
            int imax = (j + 1 < nn) ? j + 1 : nn - 1;
            double colsum = 0.0;
            for (int i = 0; i <= imax; i++) {
                colsum += fabs(a[i + j * ldav]);
            }
            if (colsum > value) {
                value = colsum;
            }
        }
    } else if (c == 'I') {
        for (int i = 0; i < nn; i++) {
            work[i] = 0.0;
        }
        for (int j = 0; j < nn; j++) {
            int imax = (j + 1 < nn) ? j + 1 : nn - 1;
            for (int i = 0; i <= imax; i++) {
                work[i] += fabs(a[i + j * ldav]);
            }
        }
        for (int i = 0; i < nn; i++) {
            if (work[i] > value) {
                value = work[i];
            }
        }
    } else {
        double scale = 0.0;
        double sumsq = 1.0;
        for (int j = 0; j < nn; j++) {
            int imax = (j + 1 < nn) ? j + 1 : nn - 1;
            for (int i = 0; i <= imax; i++) {
                double absa = fabs(a[i + j * ldav]);
                if (absa > 0.0) {
                    if (scale < absa) {
                        sumsq = 1.0 + sumsq * ((scale / absa) * (scale / absa));
                        scale = absa;
                    } else {
                        sumsq += (absa / scale) * (absa / scale);
                    }
                }
            }
        }
        value = scale * sqrt(sumsq);
    }
    *result = value;
}

FBR_EXPORT void dlanhs(const char *norm, int *n, double *a, int *lda, double *work, double *result) {
    dlanhs_(norm, n, a, lda, work, result);
}
