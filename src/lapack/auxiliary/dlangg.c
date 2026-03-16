/* dlangg - Combined norm of two n×n general matrices A and B (double) */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT double dlangg_(char *norm, int *n, double *a, int *lda, double *b, int *ldb) {
    int nn = *n, la = *lda, lb = *ldb;
    double result = 0.0;
    if (nn <= 0) return 0.0;
    char nc = norm[0];
    if (nc == 'F' || nc == 'f' || nc == 'E' || nc == 'e') {
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < nn; i++) {
                double va = a[i + j*la], vb = b[i + j*lb];
                result += va*va + vb*vb;
            }
        }
        return sqrt(result);
    }
    if (nc == 'M' || nc == 'm') {
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < nn; i++) {
                double va = fabs(a[i + j*la]);
                double vb = fabs(b[i + j*lb]);
                double v = va > vb ? va : vb;
                if (v > result) result = v;
            }
        }
        return result;
    }
    if (nc == 'I' || nc == 'i') {
        for (int i = 0; i < nn; i++) {
            double rowsum = 0.0;
            for (int j = 0; j < nn; j++) rowsum += fabs(a[i + j*la]) + fabs(b[i + j*lb]);
            if (rowsum > result) result = rowsum;
        }
        return result;
    }
    for (int j = 0; j < nn; j++) {
        double colsum = 0.0;
        for (int i = 0; i < nn; i++) colsum += fabs(a[i + j*la]) + fabs(b[i + j*lb]);
        if (colsum > result) result = colsum;
    }
    return result;
}

