#include <blas_reference.h>
#include "../../../include/blas_attributes.h"

LAPACK_KERNEL FBR_EXPORT void dgetrs_(const char *trans, const int *n, const int *nrhs, const double *a, const int *lda,
                                      const int *ipiv, double *b, const int *ldb, int *info) {
    int i;
    int j;
    int k;
    int ipiv_i;
    double sum;
    double temp;
    int is_notrans;

    if (!trans || !n || !nrhs || !lda || !ldb || !info) {
        return;
    }

    *info = 0;
    is_notrans = (trans[0] == 'N' || trans[0] == 'n');
    if (!(is_notrans || trans[0] == 'T' || trans[0] == 't' || trans[0] == 'C' || trans[0] == 'c')) {
        *info = -1;
        return;
    }
    if (*n < 0) {
        *info = -2;
        return;
    }
    if (*nrhs < 0) {
        *info = -3;
        return;
    }
    if (*lda < ((*n > 0) ? *n : 1)) {
        *info = -5;
        return;
    }
    if (*ldb < ((*n > 0) ? *n : 1)) {
        *info = -8;
        return;
    }
    if (*n == 0 || *nrhs == 0) {
        return;
    }
    if (!a || !ipiv || !b) {
        return;
    }

    if (is_notrans) {
        for (j = 0; j < *nrhs; ++j) {
            double *rhs = &b[j * (*ldb)];

            for (i = 0; i < *n; ++i) {
                ipiv_i = ipiv[i] - 1;
                if (ipiv_i != i) {
                    temp = rhs[i];
                    rhs[i] = rhs[ipiv_i];
                    rhs[ipiv_i] = temp;
                }
            }
        }

        for (j = 0; j < *nrhs; ++j) {
            double *rhs = &b[j * (*ldb)];

            for (i = 0; i < *n; ++i) {
                sum = rhs[i];
                for (k = 0; k < i; ++k) {
                    sum -= a[i + (k * (*lda))] * rhs[k];
                }
                rhs[i] = sum;
            }

            for (i = *n - 1; i >= 0; --i) {
                sum = rhs[i];
                for (k = i + 1; k < *n; ++k) {
                    sum -= a[i + (k * (*lda))] * rhs[k];
                }
                rhs[i] = sum / a[i + (i * (*lda))];
            }
        }
        return;
    }

    for (j = 0; j < *nrhs; ++j) {
        double *rhs = &b[j * (*ldb)];

        for (i = 0; i < *n; ++i) {
            sum = rhs[i];
            for (k = 0; k < i; ++k) {
                sum -= a[k + (i * (*lda))] * rhs[k];
            }
            rhs[i] = sum / a[i + (i * (*lda))];
        }

        for (i = *n - 2; i >= 0; --i) {
            sum = rhs[i];
            for (k = i + 1; k < *n; ++k) {
                sum -= a[k + (i * (*lda))] * rhs[k];
            }
            rhs[i] = sum;
        }
    }

    for (i = *n - 1; i >= 0; --i) {
        ipiv_i = ipiv[i] - 1;
        if (ipiv_i != i) {
            for (j = 0; j < *nrhs; ++j) {
                double *rhs = &b[j * (*ldb)];

                temp = rhs[i];
                rhs[i] = rhs[ipiv_i];
                rhs[ipiv_i] = temp;
            }
        }
    }
}
