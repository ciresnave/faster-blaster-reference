#include <blas_reference.h>
extern int csytrs_ref(const char *uplo, int n, int nrhs, const float _Complex *a, int lda, const int *ipiv,
                      float _Complex *b, int ldb, int *info);

/* CSYTRS - Solve with complex symmetric factorization. */
LAPACK_KERNEL FBR_EXPORT void csytrs_(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda,
    int *ipiv, float _Complex *b, int *ldb, int *info) {
    if (!info || !n || !nrhs || !uplo || !a || !lda || !ipiv || !b || !ldb) {
        return;
    }

    *info = 0;
    if (*n == 0 || *nrhs == 0) {
        return;
    }

    (void)csytrs_ref(uplo, *n, *nrhs, a, *lda, ipiv, b, *ldb, info);
}
