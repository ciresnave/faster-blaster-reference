#include <blas_reference.h>
#include <math.h>

/* DGGHRD - Reduce (A,B) to Hessenberg-triangular form using Givens rotations.
   Q^T * A * Z = H (upper Hessenberg), Q^T * B * Z = T (upper triangular). */
LAPACK_KERNEL FBR_EXPORT void dgghrd_(char *compq, char *compz, int *n_ptr, int *ilo_ptr, int *ihi_ptr, double *A,
                                      int *lda_ptr, double *B, int *ldb_ptr, double *Q, int *ldq_ptr, double *Z,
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
    int ilo = *ilo_ptr - 1;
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

    if (initq && Q) {
        for (int j = 0; j < n; j++)
            for (int i = 0; i < n; i++)
                Q[i + j * ldq] = (i == j) ? 1.0 : 0.0;
    }
    if (initz && Z) {
        for (int j = 0; j < n; j++)
            for (int i = 0; i < n; i++)
                Z[i + j * ldz] = (i == j) ? 1.0 : 0.0;
    }

    for (int jcol = ilo; jcol <= ihi - 2; jcol++) {
        for (int jrow = ihi - 1; jrow >= jcol + 2; jrow--) {
            double a1 = A[(jrow - 1) + jcol * lda];
            double a2 = A[jrow + jcol * lda];
            double r = sqrt(a1 * a1 + a2 * a2);
            double c, s;
            if (r == 0.0) {
                c = 1.0;
                s = 0.0;
            } else {
                c = a1 / r;
                s = a2 / r;
            }
            A[(jrow - 1) + jcol * lda] = r;
            A[jrow + jcol * lda] = 0.0;
            for (int jc = jcol + 1; jc < n; jc++) {
                double t1 = A[(jrow - 1) + jc * lda], t2 = A[jrow + jc * lda];
                A[(jrow - 1) + jc * lda] = c * t1 + s * t2;
                A[jrow + jc * lda] = c * t2 - s * t1;
            }
            for (int jc = jrow - 1; jc < n; jc++) {
                double t1 = B[(jrow - 1) + jc * ldb], t2 = B[jrow + jc * ldb];
                B[(jrow - 1) + jc * ldb] = c * t1 + s * t2;
                B[jrow + jc * ldb] = c * t2 - s * t1;
            }
            if (wantq && Q) {
                for (int i = 0; i < n; i++) {
                    double t1 = Q[i + (jrow - 1) * ldq], t2 = Q[i + jrow * ldq];
                    Q[i + (jrow - 1) * ldq] = c * t1 + s * t2;
                    Q[i + jrow * ldq] = c * t2 - s * t1;
                }
            }

            double b1 = B[jrow + jrow * ldb];
            double b2 = B[jrow + (jrow - 1) * ldb];
            r = sqrt(b1 * b1 + b2 * b2);
            if (r == 0.0) {
                c = 1.0;
                s = 0.0;
            } else {
                c = b1 / r;
                s = b2 / r;
            }
            B[jrow + jrow * ldb] = r;
            B[jrow + (jrow - 1) * ldb] = 0.0;
            for (int i = 0; i < jrow; i++) {
                double t1 = B[i + jrow * ldb], t2 = B[i + (jrow - 1) * ldb];
                B[i + jrow * ldb] = c * t1 + s * t2;
                B[i + (jrow - 1) * ldb] = c * t2 - s * t1;
            }
            for (int i = 0; i < n; i++) {
                double t1 = A[i + jrow * lda], t2 = A[i + (jrow - 1) * lda];
                A[i + jrow * lda] = c * t1 + s * t2;
                A[i + (jrow - 1) * lda] = c * t2 - s * t1;
            }
            if (wantz && Z) {
                for (int i = 0; i < n; i++) {
                    double t1 = Z[i + jrow * ldz], t2 = Z[i + (jrow - 1) * ldz];
                    Z[i + jrow * ldz] = c * t1 + s * t2;
                    Z[i + (jrow - 1) * ldz] = c * t2 - s * t1;
                }
            }
        }
    }
}

FBR_EXPORT void dgghrd(char *compq, char *compz, int *n, int *ilo, int *ihi,
    double *A, int *lda, double *B, int *ldb, double *Q, int *ldq, double *Z, int *ldz,
    int *info) {
    dgghrd_(compq, compz, n, ilo, ihi, A, lda, B, ldb, Q, ldq, Z, ldz, info);
}
