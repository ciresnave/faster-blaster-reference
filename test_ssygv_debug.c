/* Direct test for ssygv_ref and sgesdd_ref */
#include <stdio.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>

/* Declarations */
int ssygv_ref(int itype, char jobz, char uplo, int n, float *a, int lda, float *b,
              int ldb, float *w, float *work, int lwork, int *info);
int sgesdd_ref(char jobz, int m, int n, float *a, int lda, float *s, float *u,
               int ldu, float *vt, int ldvt,
               float *work, int lwork, int *iwork, int *info);

static void test_sgesdd_3x3(void) {
    printf("=== sgesdd_ref 3x3 test ===\n");
    /* A = [[3,2,2],[2,3,-2]] — 2x3 matrix, minmn=2 */
    int m=2, n=3, lda=3, minmn=2;
    float a[] = {3,2,2, 2,3,-2};
    float s[2], u[2*2], vt[2*3];
    float work[100]; int iwork[16]; int info=0;
    int lda_u = m;   /* ldu = m = 2, U is m*minmn = 2*2 */
    int ldvt_v = minmn; /* ldvt = minmn = 2, VT is minmn*n = 2*3 */

    int r = sgesdd_ref('A', m, n, a, lda, s, u, lda_u, vt, ldvt_v, work, 100, iwork, &info);
    printf("info=%d, ret=%d\n", info, r);
    printf("Singular values: %f %f\n", s[0], s[1]);
    printf("Expected approx: 5.0, 3.0\n");

    /* Check reconstruction: U * diag(s) * VT ≈ A_orig */
    float a_orig[] = {3,2,2, 2,3,-2};
    float recon[2*3] = {0};
    for (int i=0; i<m; i++) {
        for (int j=0; j<n; j++) {
            double sum = 0.0;
            for (int k=0; k<minmn; k++) {
                sum += u[i*minmn+k] * s[k] * vt[k*n+j];
            }
            recon[i*n+j] = (float)sum;
        }
    }
    double max_err = 0;
    for (int i=0; i<m*n; i++) {
        double err = fabs(recon[i] - a_orig[i]);
        if (err > max_err) max_err = err;
    }
    printf("Max reconstruction error: %e\n", max_err);
    printf("sgesdd_ref 2x3 test: %s\n\n", max_err < 1e-4 ? "PASS" : "FAIL");
}

static void test_sgesdd_3x3_square(void) {
    printf("=== sgesdd_ref 3x3 square test ===\n");
    int m=3, n=3, minmn=3;
    float a[] = {1,2,3, 4,5,6, 7,8,9};
    float s[3], u[3*3], vt[3*3];
    float work[100]; int iwork[16]; int info=0;

    int r = sgesdd_ref('A', m, n, a, n, s, u, m, vt, minmn, work, 100, iwork, &info);
    printf("info=%d, ret=%d\n", info, r);
    printf("Singular values: %f %f %f\n", s[0], s[1], s[2]);

    float a_orig[] = {1,2,3, 4,5,6, 7,8,9};
    float recon[3*3] = {0};
    for (int i=0; i<m; i++) {
        for (int j=0; j<n; j++) {
            double sum = 0.0;
            for (int k=0; k<minmn; k++) {
                sum += u[i*minmn+k] * s[k] * vt[k*n+j];
            }
            recon[i*n+j] = (float)sum;
        }
    }
    double max_err = 0;
    for (int i=0; i<m*n; i++) {
        double err = fabs(recon[i] - a_orig[i]);
        if (err > max_err) max_err = err;
    }
    printf("Max reconstruction error: %e\n", max_err);
    printf("sgesdd_ref 3x3 square test: %s\n\n", max_err < 1e-4 ? "PASS" : "FAIL");
}

static void test_ssygv_2x2(void) {
    printf("=== ssygv_ref 2x2 test ===\n");
    /* A = [[2,1],[1,2]], B = I  -> eigenvalues = 1, 3, eigenvectors symmetric */
    int n=2, lda=2, ldb=2;
    float a[] = {2,1, 1,2};  /* upper triangular part used for uplo='U' */
    float b[] = {1,0, 0,1};
    float w[2];
    float work[100]; int info=0;

    int r = ssygv_ref(1, 'V', 'U', n, a, lda, b, ldb, w, work, 100, &info);
    printf("info=%d, ret=%d\n", info, r);
    printf("Eigenvalues: %f %f\n", w[0], w[1]);
    printf("Expected: 1.0 3.0 (or 3.0 1.0)\n");

    /* Check: A * z_i = lambda_i * z_i (B=I, so A*z = lambda*z) */
    float a_orig[] = {2,1, 1,2};
    double max_err = 0;
    for (int j=0; j<n; j++) {
        for (int i=0; i<n; i++) {
            /* Row i of (A * z_j) */
            double az = 0;
            for (int k=0; k<n; k++)
                az += a_orig[i*lda+k] * a[k*lda+j];  /* a now holds Z */
            double lz = w[j] * a[i*lda+j];
            double err = fabs(az - lz);
            if (err > max_err) max_err = err;
        }
    }
    printf("Max eigenvector residual: %e\n", max_err);
    printf("ssygv_ref test: %s\n\n", max_err < 1e-4 ? "PASS" : "FAIL");
}

static void test_ssygv_3x3(void) {
    printf("=== ssygv_ref 3x3 test ===\n");
    /* A diagonal: [[3,0,0],[0,2,0],[0,0,1]], B = I */
    int n=3, lda=3, ldb=3;
    float a[] = {3,0,0, 0,2,0, 0,0,1};
    float b[] = {1,0,0, 0,1,0, 0,0,1};
    float w[3];
    float work[100]; int info=0;

    int r = ssygv_ref(1, 'V', 'U', n, a, lda, b, ldb, w, work, 100, &info);
    printf("info=%d, ret=%d\n", info, r);
    printf("Eigenvalues: %f %f %f\n", w[0], w[1], w[2]);
    printf("Expected (some order): 1.0 2.0 3.0\n");
    printf("ssygv_ref 3x3 test: %s\n\n", info == 0 ? "PASS (no error)" : "FAIL");
}

int main(void) {
    printf("=== Direct LAPACK reference tests ===\n\n");
    test_sgesdd_3x3();
    test_sgesdd_3x3_square();
    test_ssygv_2x2();
    test_ssygv_3x3();
    printf("Done.\n");
    return 0;
}
