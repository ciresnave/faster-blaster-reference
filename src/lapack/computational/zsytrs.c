#include <blas_reference.h>
extern int zsytrs_ref(const char *uplo, int n, int nrhs, const double _Complex *a, int lda, const int *ipiv,
                      double _Complex *b, int ldb, int *info);

/* ZSYTRS - Solve with complex double symmetric factorization. */
LAPACK_KERNEL FBR_EXPORT void zsytrs_(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda,
    int *ipiv, double _Complex *b, int *ldb, int *info) {
    if (!info || !n || !nrhs || !uplo || !a || !lda || !ipiv || !b || !ldb) {
        return;
    }

    *info = 0;
    if (*n == 0 || *nrhs == 0) {
        return;
    }

    (void)zsytrs_ref(uplo, *n, *nrhs, a, *lda, ipiv, b, *ldb, info);
}
