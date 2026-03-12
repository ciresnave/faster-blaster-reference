#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void slaswp_(const int *n, float *A, const int *lda, const int *k1, const int *k2, const int *ipiv,
                        const int *incx) {
    {
        if (*n <= 0)
            return;

        int ix = (*incx > 0) ? *k1 - 1 : *k2 - 1;
        int inc_p = (*incx > 0) ? 1 : -1;

        for (int i = 0; i < (*k2 - *k1 + 1); i++) {
            {
                int ip = ipiv[ix] - 1;
                if (ip != i + *k1 - 1) {
                    {
                        // Swap rows i+k1-1 and ip
                        for (int j = 0; j < *n; j++) {
                            {
                                float temp = A[(i + *k1 - 1) + j * *lda];
                                A[(i + *k1 - 1) + j * *lda] = A[ip + j * *lda];
                                A[ip + j * *lda] = temp;
                            }
                        }
                    }
                }
                ix += inc_p;
            }
        }
    }
}

LAPACK_AUX FBR_EXPORT void dlaswp_(const int *n, double *A, const int *lda, const int *k1, const int *k2, const int *ipiv,
                        const int *incx) {
    {
        if (*n <= 0)
            return;

        int ix = (*incx > 0) ? *k1 - 1 : *k2 - 1;
        int inc_p = (*incx > 0) ? 1 : -1;

        for (int i = 0; i < (*k2 - *k1 + 1); i++) {
            {
                int ip = ipiv[ix] - 1;
                if (ip != i + *k1 - 1) {
                    {
                        for (int j = 0; j < *n; j++) {
                            {
                                double temp = A[(i + *k1 - 1) + j * *lda];
                                A[(i + *k1 - 1) + j * *lda] = A[ip + j * *lda];
                                A[ip + j * *lda] = temp;
                            }
                        }
                    }
                }
                ix += inc_p;
            }
        }
    }
}

/* dlaswp: no-underscore C alias for Fortran-convention dlaswp_ */
FBR_EXPORT void dlaswp(const int *n, double *A, const int *lda, const int *k1, const int *k2, const int *ipiv,
                        const int *incx) {
    dlaswp_(n, A, lda, k1, k2, ipiv, incx);
}

/* slaswp: no-underscore C alias for Fortran-convention slaswp_ */
FBR_EXPORT void slaswp(const int *n, float *A, const int *lda, const int *k1, const int *k2, const int *ipiv,
                        const int *incx) {
    slaswp_(n, A, lda, k1, k2, ipiv, incx);
}
