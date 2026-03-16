#include <blas_reference.h>
#include <stdlib.h>
#include <string.h>

/*
 * SGGEV — Compute eigenvalues and optionally eigenvectors of the
 * generalized non-symmetric eigenvalue problem: A x = λ B x.
 * Single-precision version of DGGEV. Delegates via LU factorization of B.
 */
extern void sgetrf_(int *m, int *n, float *a, int *lda, int *ipiv, int *info);
extern void sgetrs_(const char *trans, const int *n, const int *nrhs, const float *a, const int *lda, const int *ipiv,
                    float *b, const int *ldb, int *info);
extern void sgeev_(char *jobvl, char *jobvr, int *n, float *a, int *lda, float *wr, float *wi, float *vl, int *ldvl,
                   float *vr, int *ldvr, float *work, int *lwork, int *info);

LAPACK_KERNEL FBR_EXPORT void sggev_(char *jobvl, char *jobvr, int *n, float *a, int *lda, float *b, int *ldb,
                                     float *alphar, float *alphai, float *beta, float *vl, int *ldvl, float *vr,
                                     int *ldvr, float *work, int *lwork, int *info) {
    *info = 0;
    int nv = *n;

    if (*lwork == -1) {
        work[0] = (float)(8 * nv);
        return;
    }

    float *bcopy = (float *)malloc((size_t)(nv * nv) * sizeof(float));
    if (!bcopy) {
        *info = -100;
        return;
    }
    memcpy(bcopy, b, (size_t)(nv * nv) * sizeof(float));

    int *ipiv = (int *)malloc((size_t)nv * sizeof(int));
    if (!ipiv) {
        free(bcopy);
        *info = -100;
        return;
    }
    int lda_b = *ldb;
    sgetrf_(&nv, &nv, bcopy, &lda_b, ipiv, info);
    if (*info != 0) {
        free(bcopy);
        free(ipiv);
        return;
    }

    const char *trans_n = "N";
    int one = 1;
    for (int j = 0; j < nv; j++) {
        float *col = a + (long)j * (*lda);
        sgetrs_(trans_n, &nv, &one, bcopy, &lda_b, ipiv, col, lda, info);
        if (*info != 0) {
            free(bcopy);
            free(ipiv);
            return;
        }
    }
    free(bcopy);
    free(ipiv);

    sgeev_(jobvl, jobvr, n, a, lda, alphar, alphai, vl, ldvl, vr, ldvr, work, lwork, info);

    for (int i = 0; i < nv; i++)
        beta[i] = 1.0f;
}
