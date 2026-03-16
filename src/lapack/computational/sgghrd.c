#include <blas_reference.h>
#include <math.h>

/* SGGHRD - Reduce (A,B) to Hessenberg-triangular form using Givens rotations.
   Q^T * A * Z = H (upper Hessenberg), Q^T * B * Z = T (upper triangular).
   Algorithm: for each column jcol from ilo to ihi-2, apply Givens rotations
   to zero sub-Hessenberg elements of A while restoring B's upper triangular form. */
LAPACK_KERNEL FBR_EXPORT void sgghrd_(char *compq, char *compz, int *n_ptr, int *ilo_ptr, int *ihi_ptr, float *A,
                                      int *lda_ptr, float *B, int *ldb_ptr, float *Q, int *ldq_ptr, float *Z,
                                      int *ldz_ptr, int *info) {
    if (!n_ptr || !info)
        return;
    int n = *n_ptr;
    *info = 0;
    if (n < 0) {
        *info = -3;
        return;
    }
    if (!ilo_ptr || !ihi_ptr || !lda_ptr || !ldb_ptr)
        return;
    int ilo = *ilo_ptr - 1; /* Convert to 0-indexed */
    int ihi = *ihi_ptr;
    int lda = *lda_ptr, ldb = *ldb_ptr;
    int ldq = ldq_ptr ? *ldq_ptr : n;
    int ldz = ldz_ptr ? *ldz_ptr : n;

    if (n == 0)
        return;

    int wantq = (*compq == 'V' || *compq == 'v' || *compq == 'I' || *compq == 'i');
    int wantz = (*compz == 'V' || *compz == 'v' || *compz == 'I' || *compz == 'i');
    int initq = (*compq == 'I' || *compq == 'i');
    int initz = (*compz == 'I' || *compz == 'i');

    /* Initialize Q, Z to identity if requested */
    if (initq && Q) {
        for (int j = 0; j < n; j++)
            for (int i = 0; i < n; i++)
                Q[i + j * ldq] = (i == j) ? 1.0f : 0.0f;
    }
    if (initz && Z) {
        for (int j = 0; j < n; j++)
            for (int i = 0; i < n; i++)
                Z[i + j * ldz] = (i == j) ? 1.0f : 0.0f;
    }

    /* Main Hessenberg-triangular reduction using Givens rotations */
    for (int jcol = ilo; jcol <= ihi - 2; jcol++) {
        for (int jrow = ihi - 1; jrow >= jcol + 2; jrow--) {
            /* Step 1: Zero A[jrow,jcol] via left Givens rotation on rows jrow-1, jrow */
            float a1 = A[(jrow - 1) + jcol * lda];
            float a2 = A[jrow + jcol * lda];
            float r = sqrtf(a1 * a1 + a2 * a2);
            float c, s;
            if (r == 0.0f) {
                c = 1.0f;
                s = 0.0f;
            } else {
                c = a1 / r;
                s = a2 / r;
            }
            A[(jrow - 1) + jcol * lda] = r;
            A[jrow + jcol * lda] = 0.0f;
            for (int jc = jcol + 1; jc < n; jc++) {
                float t1 = A[(jrow - 1) + jc * lda], t2 = A[jrow + jc * lda];
                A[(jrow - 1) + jc * lda] = c * t1 + s * t2;
                A[jrow + jc * lda] = c * t2 - s * t1;
            }
            for (int jc = jrow - 1; jc < n; jc++) {
                float t1 = B[(jrow - 1) + jc * ldb], t2 = B[jrow + jc * ldb];
                B[(jrow - 1) + jc * ldb] = c * t1 + s * t2;
                B[jrow + jc * ldb] = c * t2 - s * t1;
            }
            if (wantq && Q) {
                for (int i = 0; i < n; i++) {
                    float t1 = Q[i + (jrow - 1) * ldq], t2 = Q[i + jrow * ldq];
                    Q[i + (jrow - 1) * ldq] = c * t1 + s * t2;
                    Q[i + jrow * ldq] = c * t2 - s * t1;
                }
            }

            /* Step 2: Zero B[jrow,jrow-1] via right Givens rotation on cols jrow, jrow-1 */
            float b1 = B[jrow + jrow * ldb];
            float b2 = B[jrow + (jrow - 1) * ldb];
            r = sqrtf(b1 * b1 + b2 * b2);
            if (r == 0.0f) {
                c = 1.0f;
                s = 0.0f;
            } else {
                c = b1 / r;
                s = b2 / r;
            }
            B[jrow + jrow * ldb] = r;
            B[jrow + (jrow - 1) * ldb] = 0.0f;
            for (int i = 0; i < jrow; i++) {
                float t1 = B[i + jrow * ldb], t2 = B[i + (jrow - 1) * ldb];
                B[i + jrow * ldb] = c * t1 + s * t2;
                B[i + (jrow - 1) * ldb] = c * t2 - s * t1;
            }
            for (int i = 0; i < n; i++) {
                float t1 = A[i + jrow * lda], t2 = A[i + (jrow - 1) * lda];
                A[i + jrow * lda] = c * t1 + s * t2;
                A[i + (jrow - 1) * lda] = c * t2 - s * t1;
            }
            if (wantz && Z) {
                for (int i = 0; i < n; i++) {
                    float t1 = Z[i + jrow * ldz], t2 = Z[i + (jrow - 1) * ldz];
                    Z[i + jrow * ldz] = c * t1 + s * t2;
                    Z[i + (jrow - 1) * ldz] = c * t2 - s * t1;
                }
            }
        }
    }
}

FBR_EXPORT void sgghrd(char *compq, char *compz, int *n, int *ilo, int *ihi,
    float *A, int *lda, float *B, int *ldb, float *Q, int *ldq, float *Z, int *ldz,
    int *info) {
    sgghrd_(compq, compz, n, ilo, ihi, A, lda, B, ldb, Q, ldq, Z, ldz, info);
}
