/* dgefsx - General linear system with expert error bounds */
#include <blas_reference.h>
#include "../../../include/blas_attributes.h"

extern void dgesvx_(const char *fact, const char *trans, int *n, int *nrhs, double *a, int *lda, double *af,
                    int *ldaf, int *ipiv, char *equed, double *r, double *c, double *b, int *ldb, double *x,
                    int *ldx, double *rcond, double *ferr, double *berr, double *work, int *iwork, int *info);

LAPACK_KERNEL FBR_EXPORT void dgefsx_(char *fact, char *trans, int *n, int *nrhs, double *a, int *lda, double *af,
                                      int *ldaf, int *ipiv, char *equed, double *r, double *c, double *b, int *ldb,
                                      double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work,
                                      int *lwork, int *iwork, int *info) {
    (void)lwork;
    dgesvx_(fact, trans, n, nrhs, a, lda, af, ldaf, ipiv, equed, r, c, b, ldb, x, ldx, rcond, ferr, berr, work,
            iwork, info);
}
