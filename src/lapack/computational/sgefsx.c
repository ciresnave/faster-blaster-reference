/* sgefsx - General linear system with expert error bounds */
#include <blas_reference.h>

extern void sgesvx_(const char *fact, const char *trans, int *n, int *nrhs, float *a, int *lda, float *af,
                    int *ldaf, int *ipiv, char *equed, float *r, float *c, float *b, int *ldb, float *x, int *ldx,
                    float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info);

LAPACK_KERNEL FBR_EXPORT void sgefsx_(char *fact, char *trans, int *n, int *nrhs, float *a, int *lda, float *af,
                                      int *ldaf, int *ipiv, char *equed, float *r, float *c, float *b, int *ldb,
                                      float *x, int *ldx, float *rcond, float *ferr, float *berr, float *work,
                                      int *lwork, int *iwork, int *info) {
    (void)lwork;
    sgesvx_(fact, trans, n, nrhs, a, lda, af, ldaf, ipiv, equed, r, c, b, ldb, x, ldx, rcond, ferr, berr, work,
            iwork, info);
}
