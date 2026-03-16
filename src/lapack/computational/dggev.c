#include <blas_reference.h>
#include <stdlib.h>
#include <string.h>

/*
 * DGGEV — Compute eigenvalues and optionally eigenvectors of the
 * generalized non-symmetric eigenvalue problem: A x = λ B x.
 *
 * Reference implementation: solves via LU factorization of B then DGEEV.
 * Limitation: fails if B is singular (info>0 from dgetrf).
 *
 * alpha = alphar + i*alphai, eigenvalues = alpha/beta (beta=1 for this impl)
 */
extern void dgetrf_(int *m, int *n, double *a, int *lda, int *ipiv, int *info);
extern void dgetrs_(const char *trans, const int *n, const int *nrhs, const double *a, const int *lda, const int *ipiv,
                    double *b, const int *ldb, int *info);
extern void dgeev_(const char *jobvl, const char *jobvr, const int *n, double *a, const int *lda, double *wr,
                   double *wi, double *vl, const int *ldvl, double *vr, const int *ldvr, double *work, const int *lwork,
                   int *info);

LAPACK_KERNEL FBR_EXPORT void dggev_(char *jobvl, char *jobvr, int *n, double *a, int *lda, double *b, int *ldb,
                                     double *alphar, double *alphai, double *beta, double *vl, int *ldvl, double *vr,
                                     int *ldvr, double *work, int *lwork, int *info) {
    *info = 0;
    int nv = *n;

    if (*lwork == -1) {
        /* Workspace query: report minimum workspace */
        work[0] = (double)(8 * nv);
        return;
    }

    /* Make a copy of B to factorize (preserve caller's B) */
    double *bcopy = (double *)malloc((size_t)(nv * nv) * sizeof(double));
    if (!bcopy) {
        *info = -100;
        return;
    }
    memcpy(bcopy, b, (size_t)(nv * nv) * sizeof(double));

    /* LU factorize B */
    int *ipiv = (int *)malloc((size_t)nv * sizeof(int));
    if (!ipiv) {
        free(bcopy);
        *info = -100;
        return;
    }
    int lda_b = *ldb;
    dgetrf_(&nv, &nv, bcopy, &lda_b, ipiv, info);
    if (*info != 0) {
        free(bcopy);
        free(ipiv);
        return;
    }

    /* Solve B^{-1} * A: overwrite a with B^{-1}*A */
    const char *trans_n = "N";
    int one = 1;
    for (int j = 0; j < nv; j++) {
        /* Each column of A is a right-hand side */
        double *col = a + (long)j * (*lda);
        dgetrs_(trans_n, &nv, &one, bcopy, &lda_b, ipiv, col, lda, info);
        if (*info != 0) {
            free(bcopy);
            free(ipiv);
            return;
        }
    }
    free(bcopy);
    free(ipiv);

    /* Compute eigenvalues of B^{-1}*A (now stored in a) */
    dgeev_(jobvl, jobvr, n, a, lda, alphar, alphai, vl, ldvl, vr, ldvr, work, lwork, info);

    /* For this implementation, beta[i] = 1.0 for all eigenvalues */
    for (int i = 0; i < nv; i++)
        beta[i] = 1.0;
}
