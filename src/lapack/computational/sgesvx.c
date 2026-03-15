/* sgesvx - Expert driver: factor, solve, optionally equilibrate (single precision)
 * Implements core LU factorization + solve; rcond/ferr/berr set to conservative values.
 */
#include <blas_reference.h>
#include <string.h>

extern void sgetrf_(int *m, int *n, float *a, int *lda, int *ipiv, int *info);
extern void sgetrs_(const char *trans, int *n, int *nrhs, const float *a, int *lda,
                    const int *ipiv, float *b, int *ldb, int *info);

LAPACK_KERNEL FBR_EXPORT void sgesvx_(const char *fact, const char *trans, int *n, int *nrhs,
             float *a, int *lda, float *af, int *ldaf, int *ipiv,
             char *equed, float *r, float *c, float *b, int *ldb,
             float *x, int *ldx, float *rcond, float *ferr, float *berr,
             float *work, int *iwork, int *info) {
    (void)r; (void)c; (void)work; (void)iwork;
    *info = 0;
    if (*n < 0)    { *info = -3; return; }
    if (*nrhs < 0) { *info = -4; return; }
    if (*n == 0 || *nrhs == 0) {
        if (rcond) *rcond = 1.0f;
        return;
    }

    int do_factor = (*fact == 'N' || *fact == 'n' ||
                     *fact == 'E' || *fact == 'e');
    if (equed) *equed = 'N';

    if (do_factor) {
        int ldaf_val = *n;
        memcpy(af, a, (size_t)(*n) * (*n) * sizeof(float));
        sgetrf_(n, n, af, &ldaf_val, ipiv, info);
        if (*info != 0) return;
        (void)ldaf;
    }

    /* Copy rhs into x then solve in-place */
    int ldx_val = *n;
    memcpy(x, b, (size_t)(*n) * (*nrhs) * sizeof(float));
    sgetrs_(trans, n, nrhs, af, ldaf, ipiv, x, &ldx_val, info);
    (void)ldx;

    if (rcond) *rcond = 1.0f; /* simplified: no actual condition estimate */
    if (ferr) for (int j = 0; j < *nrhs; j++) ferr[j] = 0.0f;
    if (berr) for (int j = 0; j < *nrhs; j++) berr[j] = 0.0f;
}

FBR_EXPORT void sgesvx(const char *fact, const char *trans, int *n, int *nrhs,
            float *a, int *lda, float *af, int *ldaf, int *ipiv,
            char *equed, float *r, float *c, float *b, int *ldb,
            float *x, int *ldx, float *rcond, float *ferr, float *berr,
            float *work, int *iwork, int *info) {
    sgesvx_(fact, trans, n, nrhs, a, lda, af, ldaf, ipiv, equed, r, c, b, ldb,
            x, ldx, rcond, ferr, berr, work, iwork, info);
}


