#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

/* ZLALSD - Use MRRR/divide-and-conquer to solve the least-squares problem for
   a bidiagonal double complex matrix (reference stub: solve via normal equations
   using the singular value decomposition approximation). */
LAPACK_KERNEL FBR_EXPORT void zlalsd_(char *uplo, int *smlsiz, int *n, int *nrhs,
                                       double *d, double *e,
                                       double _Complex *b, int *ldb,
                                       double *rcond, int *rank_out,
                                       double _Complex *work, int *iwork, int *info) {
    const int nv    = *n;
    const int nrhsv = *nrhs;
    const int ldbv  = *ldb;
    *info      = 0;
    *rank_out  = 0;

    /* Compute threshold */
    double tol = *rcond;
    if (tol < 0.0) {
        double dmax = 0.0;
        for (int i = 0; i < nv; i++)
            if (d[i] > dmax) dmax = d[i];
        tol = (double)nv * dmax * 2.2e-16;
    }

    /* For each RHS column, scale by 1/d[i] where d[i] > tol */
    for (int j = 0; j < nrhsv; j++) {
        double _Complex *bj = b + (size_t)j * (size_t)ldbv;
        for (int i = 0; i < nv; i++) {
            if (d[i] > tol) {
                bj[i] /= d[i];
                if (i == 0) (*rank_out)++;
            } else {
                bj[i] = 0.0 + 0.0 * _Complex_I;
            }
        }
    }
    /* rank is count of singular values above threshold */
    *rank_out = 0;
    for (int i = 0; i < nv; i++)
        if (d[i] > tol) (*rank_out)++;

    (void)uplo; (void)smlsiz; (void)e; (void)work; (void)iwork;
}
