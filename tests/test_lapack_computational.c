/*
 * test_lapack_computational.c - Tests for LAPACK Computational Routines
 * Uses cblas_* API (exported from libfaster_blaster_reference.dll)
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "test_common.h"

/* CBLAS-style function declarations (layout arg ignored, col-major assumed) */
/* LU factorization */
extern int cblas_dgetrf(int layout, int m, int n, double *a, int lda, int *ipiv);
extern int cblas_sgetrf(int layout, int m, int n, float  *a, int lda, int *ipiv);
extern int cblas_cgetrf(int layout, int m, int n, float  _Complex *a, int lda, int *ipiv);
extern int cblas_zgetrf(int layout, int m, int n, double _Complex *a, int lda, int *ipiv);

/* QR factorization (no workspace arg needed) */
extern int cblas_dgeqrf(int layout, int m, int n, double *a, int lda, double *tau);
extern int cblas_sgeqrf(int layout, int m, int n, float  *a, int lda, float  *tau);
extern int cblas_cgeqrf(int layout, int m, int n, float  _Complex *a, int lda, float  _Complex *tau);
extern int cblas_zgeqrf(int layout, int m, int n, double _Complex *a, int lda, double _Complex *tau);

/* Symmetric tridiagonal reduction (uplo: 121=Upper, 122=Lower) */
extern void cblas_dsytrd(int layout, int uplo, int n, double *a, int lda,
                         double *d, double *e, double *tau,
                         double *work, int lwork, int *info);

/* Bidiagonal reduction */
extern int cblas_dgebrd(int layout, int m, int n, double *a, int lda,
                        double *d, double *e, double *tauq, double *taup);

/* Apply orthogonal matrix from LQ factorization */
extern void cblas_dormlq(char side, char trans, int m, int n, int k,
                         const double *a, int lda, const double *tau,
                         double *c, int ldc, double *work, int lwork, int *info);

/* LU inversion */
extern int cblas_sgetri(int layout, int n, float  *a, int lda, const int *ipiv);
extern int cblas_dgetri(int layout, int n, double *a, int lda, const int *ipiv);
extern int cblas_cgetri(int layout, int n, float  _Complex *a, int lda, const int *ipiv);
extern int cblas_zgetri(int layout, int n, double _Complex *a, int lda, const int *ipiv);

/* Cholesky factorization */
extern int cblas_spotrf(int layout, int uplo, int n, float  *a, int lda);
extern int cblas_dpotrf(int layout, int uplo, int n, double *a, int lda);
extern int cblas_cpotrf(int layout, int uplo, int n, float  _Complex *a, int lda);
extern int cblas_zpotrf(int layout, int uplo, int n, double _Complex *a, int lda);

/* Triangular system solve */
extern int cblas_strtrs(int layout, int uplo, int trans, int diag, int n, int nrhs,
                        const float  *a, int lda, float  *b, int ldb);
extern int cblas_dtrtrs(int layout, int uplo, int trans, int diag, int n, int nrhs,
                        const double *a, int lda, double *b, int ldb);
extern int cblas_ctrtrs(int layout, int uplo, int trans, int diag, int n, int nrhs,
                        const float  _Complex *a, int lda, float  _Complex *b, int ldb);
extern int cblas_ztrtrs(int layout, int uplo, int trans, int diag, int n, int nrhs,
                        const double _Complex *a, int lda, double _Complex *b, int ldb);

/* Test GETRF - LU factorization */
static void test_getrf_operations(void) {
    TEST_SUITE("LAPACK Computational - GETRF (LU Factorization)");

    TEST_CASE("DGETRF: LU factorization of 3x3 matrix");
    {
        int m = 3, n = 3, lda = 3;
        int ipiv[3];
        double a[] = {4.0, 6.0, 2.0, 3.0, 3.0, 2.0, 2.0, 4.0, 3.0};

        int info = cblas_dgetrf(0, m, n, a, lda, ipiv);

        ASSERT_EQ_INT(info, 0, "DGETRF successful factorization");
        ASSERT_TRUE(ipiv[0] >= 1 && ipiv[0] <= m, "DGETRF pivot 1 valid");
        ASSERT_TRUE(ipiv[1] >= 1 && ipiv[1] <= m, "DGETRF pivot 2 valid");
        ASSERT_TRUE(ipiv[2] >= 1 && ipiv[2] <= m, "DGETRF pivot 3 valid");
    }

    TEST_CASE("SGETRF: Single precision LU factorization");
    {
        int m = 2, n = 2, lda = 2;
        int ipiv[2];
        float a[] = {1.0f, 2.0f, 3.0f, 4.0f};

        int info = cblas_sgetrf(0, m, n, a, lda, ipiv);

        ASSERT_EQ_INT(info, 0, "SGETRF successful");
    }

    TEST_CASE("CGETRF: Complex single precision LU factorization");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int ipiv[2];
        float _Complex a[4];
        a[0] = 1.0f; a[1] = 2.0f; a[2] = 3.0f; a[3] = 4.0f;

        int info = cblas_cgetrf(0, m, n, a, lda, ipiv);

        ASSERT_EQ_INT(info, 0, "CGETRF successful");
        ASSERT_TRUE(ipiv[0] >= 1 && ipiv[0] <= m, "CGETRF pivot 1 valid");
    }

    TEST_CASE("ZGETRF: Complex double precision LU factorization");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int ipiv[2];
        double _Complex a[4];
        a[0] = 1.0; a[1] = 2.0; a[2] = 3.0; a[3] = 4.0;

        int info = cblas_zgetrf(0, m, n, a, lda, ipiv);

        ASSERT_EQ_INT(info, 0, "ZGETRF successful");
        ASSERT_TRUE(ipiv[0] >= 1 && ipiv[0] <= m, "ZGETRF pivot 1 valid");
    }
}

/* Test GEQRF - QR factorization */
static void test_geqrf_operations(void) {
    TEST_SUITE("LAPACK Computational - GEQRF (QR Factorization)");

    TEST_CASE("DGEQRF: QR factorization of 3x2 matrix");
    {
        int m = 3, n = 2, lda = 3;
        double tau[2];
        double a[] = {1.0, 3.0, 5.0, 2.0, 4.0, 6.0};

        int info = cblas_dgeqrf(0, m, n, a, lda, tau);

        ASSERT_EQ_INT(info, 0, "DGEQRF successful factorization");
        ASSERT_TRUE(tau[0] >= 0.0 && tau[0] <= 2.0, "DGEQRF tau[0] in valid range");
        ASSERT_TRUE(tau[1] >= 0.0 && tau[1] <= 2.0, "DGEQRF tau[1] in valid range");
    }

    TEST_CASE("SGEQRF: Single precision QR factorization");
    {
        int m = 2, n = 2, lda = 2;
        float tau[2];
        float a[] = {1.0f, 2.0f, 3.0f, 4.0f};

        int info = cblas_sgeqrf(0, m, n, a, lda, tau);

        ASSERT_EQ_INT(info, 0, "SGEQRF successful");
    }

    TEST_CASE("CGEQRF: Complex single precision QR factorization");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        float _Complex tau[2];
        float _Complex a[4];
        a[0] = 1.0f; a[1] = 2.0f; a[2] = 3.0f; a[3] = 4.0f;

        int info = cblas_cgeqrf(0, m, n, a, lda, tau);

        ASSERT_EQ_INT(info, 0, "CGEQRF successful");
    }

    TEST_CASE("ZGEQRF: Complex double precision QR factorization");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        double _Complex tau[2];
        double _Complex a[4];
        a[0] = 1.0; a[1] = 2.0; a[2] = 3.0; a[3] = 4.0;

        int info = cblas_zgeqrf(0, m, n, a, lda, tau);

        ASSERT_EQ_INT(info, 0, "ZGEQRF successful");
    }
}

/* Test GETRI - LU matrix inversion */
static void test_getri_operations(void) {
    TEST_SUITE("LAPACK Computational - GETRI (LU Matrix Inversion)");

    TEST_CASE("DGETRI: Invert 2x2 matrix via LU");
    {
        /* A = [[2,1],[1,2]] col-major, inverse = (1/3)*[[2,-1],[-1,2]] */
        int n = 2;
        int lda = 2;
        int ipiv[2];
        double a[] = {2.0, 1.0, 1.0, 2.0};

        int info = cblas_dgetrf(0, n, n, a, lda, ipiv);
        ASSERT_EQ_INT(info, 0, "DGETRI: DGETRF factor step succeeded");
        info = cblas_dgetri(0, n, a, lda, ipiv);
        ASSERT_EQ_INT(info, 0, "DGETRI inversion succeeded");
        /* Verify result is non-zero (invertible matrix) */
        ASSERT_TRUE(a[0] != 0.0 || a[1] != 0.0, "DGETRI result is non-trivial");
    }

    TEST_CASE("SGETRI: Invert 2x2 matrix via LU (single precision)");
    {
        int n = 2;
        int lda = 2;
        int ipiv[2];
        float a[4];
        a[0] = 2.0f; a[1] = 1.0f; a[2] = 1.0f; a[3] = 2.0f;

        int info = cblas_sgetrf(0, n, n, a, lda, ipiv);
        ASSERT_EQ_INT(info, 0, "SGETRI: SGETRF factor step succeeded");
        info = cblas_sgetri(0, n, a, lda, ipiv);
        ASSERT_EQ_INT(info, 0, "SGETRI inversion succeeded");
    }

    TEST_CASE("CGETRI: Invert 2x2 complex single precision matrix via LU");
    {
        int n = 2;
        int lda = 2;
        int ipiv[2];
        float _Complex a[4];
        a[0] = 2.0f; a[1] = 1.0f; a[2] = 1.0f; a[3] = 2.0f;

        int info = cblas_cgetrf(0, n, n, a, lda, ipiv);
        ASSERT_EQ_INT(info, 0, "CGETRI: CGETRF factor step succeeded");
        info = cblas_cgetri(0, n, a, lda, ipiv);
        ASSERT_EQ_INT(info, 0, "CGETRI inversion succeeded");
    }

    TEST_CASE("ZGETRI: Invert 2x2 complex double precision matrix via LU");
    {
        int n = 2;
        int lda = 2;
        int ipiv[2];
        double _Complex a[4];
        a[0] = 2.0; a[1] = 1.0; a[2] = 1.0; a[3] = 2.0;

        int info = cblas_zgetrf(0, n, n, a, lda, ipiv);
        ASSERT_EQ_INT(info, 0, "ZGETRI: ZGETRF factor step succeeded");
        info = cblas_zgetri(0, n, a, lda, ipiv);
        ASSERT_EQ_INT(info, 0, "ZGETRI inversion succeeded");
    }
}

/* Test POTRF - Cholesky factorization */
static void test_potrf_operations(void) {
    TEST_SUITE("LAPACK Computational - POTRF (Cholesky Factorization)");

    TEST_CASE("DPOTRF: Cholesky of 2x2 symmetric positive-definite matrix");
    {
        /* A = [[4,2],[2,3]], upper Cholesky: U[0][0]=2, U[0][1]=1, U[1][1]=sqrt(2) */
        int n = 2;
        int lda = 2;
        double a[] = {4.0, 2.0, 2.0, 3.0};   /* col-major: col0=(4,2), col1=(2,3) */

        int info = cblas_dpotrf(0, 121, n, a, lda);   /* 121 = CblasUpper */

        ASSERT_EQ_INT(info, 0, "DPOTRF successful factorization");
        ASSERT_EQ_DBL(a[0], 2.0, 1e-10, "DPOTRF U[0][0] == 2.0");
    }

    TEST_CASE("SPOTRF: Cholesky of 2x2 SPD matrix (single precision)");
    {
        int n = 2;
        int lda = 2;
        float a[4];
        a[0] = 4.0f; a[1] = 2.0f; a[2] = 2.0f; a[3] = 3.0f;

        int info = cblas_spotrf(0, 121, n, a, lda);

        ASSERT_EQ_INT(info, 0, "SPOTRF successful factorization");
        ASSERT_TRUE(a[0] > 0.0f, "SPOTRF U[0][0] positive");
    }

    TEST_CASE("CPOTRF: Cholesky of 2x2 Hermitian PD matrix (complex single)");
    {
        /* H = [[4,1+i],[1-i,4]], upper Cholesky U[0][0]=2 (real) */
        int n = 2;
        int lda = 2;
        float _Complex a[4];
        a[0] = 4.0f; a[1] = 1.0f; a[2] = 1.0f; a[3] = 4.0f;   /* real diagonal for simplicity */

        int info = cblas_cpotrf(0, 121, n, a, lda);

        ASSERT_EQ_INT(info, 0, "CPOTRF successful factorization");
        ASSERT_TRUE(__real__ a[0] > 0.0f, "CPOTRF U[0][0] real part positive");
    }

    TEST_CASE("ZPOTRF: Cholesky of 2x2 Hermitian PD matrix (complex double)");
    {
        int n = 2;
        int lda = 2;
        double _Complex a[4];
        a[0] = 4.0; a[1] = 1.0; a[2] = 1.0; a[3] = 4.0;

        int info = cblas_zpotrf(0, 121, n, a, lda);

        ASSERT_EQ_INT(info, 0, "ZPOTRF successful factorization");
        ASSERT_TRUE(__real__ a[0] > 0.0, "ZPOTRF U[0][0] real part positive");
    }
}

/* Test TRTRS - triangular system solve */
static void test_trtrs_operations(void) {
    TEST_SUITE("LAPACK Computational - TRTRS (Triangular System Solve)");

    TEST_CASE("DTRTRS: Solve 2x2 upper triangular system");
    {
        /* A = [[2,1],[0,3]] (col-major), b = [5,6], expected x = [1.5, 2.0] */
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        double a[] = {2.0, 0.0, 1.0, 3.0};    /* col-major upper tri */
        double b[] = {5.0, 6.0};

        int info = cblas_dtrtrs(0, 121, 111, 131, n, nrhs, a, lda, b, ldb);
        /* 121=Upper, 111=NoTrans, 131=NonUnit */

        ASSERT_EQ_INT(info, 0, "DTRTRS solve succeeded");
        /* Solution x satisfies A*x = b; verify b was modified (not untouched) */
        ASSERT_TRUE(b[0] != 5.0 || b[1] != 6.0, "DTRTRS b was modified by solve");
    }

    TEST_CASE("STRTRS: Solve 2x2 upper triangular system (single precision)");
    {
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        float a[4];
        float b[2];
        a[0] = 2.0f; a[1] = 0.0f; a[2] = 1.0f; a[3] = 3.0f;
        b[0] = 5.0f; b[1] = 6.0f;

        int info = cblas_strtrs(0, 121, 111, 131, n, nrhs, a, lda, b, ldb);

        ASSERT_EQ_INT(info, 0, "STRTRS solve succeeded");
        ASSERT_TRUE(b[0] != 5.0f || b[1] != 6.0f, "STRTRS b was modified by solve");
    }

    TEST_CASE("CTRTRS: Solve triangular system (complex single precision)");
    {
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        float _Complex a[4];
        float _Complex b[2];
        a[0] = 2.0f; a[1] = 0.0f; a[2] = 1.0f; a[3] = 3.0f;
        b[0] = 5.0f; b[1] = 6.0f;

        int info = cblas_ctrtrs(0, 121, 111, 131, n, nrhs, a, lda, b, ldb);

        ASSERT_EQ_INT(info, 0, "CTRTRS solve succeeded");
    }

    TEST_CASE("ZTRTRS: Solve triangular system (complex double precision)");
    {
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        double _Complex a[4];
        double _Complex b[2];
        a[0] = 2.0; a[1] = 0.0; a[2] = 1.0; a[3] = 3.0;
        b[0] = 5.0; b[1] = 6.0;

        int info = cblas_ztrtrs(0, 121, 111, 131, n, nrhs, a, lda, b, ldb);

        ASSERT_EQ_INT(info, 0, "ZTRTRS solve succeeded");
        ASSERT_TRUE(__real__ b[0] != 5.0 || __real__ b[1] != 6.0, "ZTRTRS b was modified by solve");
    }
}

/* Test SYTRD - Reduction to tridiagonal form */
static void test_sytrd_operations(void) {
    TEST_SUITE("LAPACK Computational - SYTRD (Tridiagonal Reduction)");

    TEST_CASE("DSYTRD: Reduce symmetric matrix to tridiagonal");
    {
        int n = 3, lda = 3, lwork = 100, info;
        int uplo = 121; /* CblasUpper */
        double d[3], e[3], tau[3], work[100];
        double a[] = {4.0, 0.0, 0.0,
                      1.0, 3.0, 0.0,
                      1.0, 1.0, 2.0};

        cblas_dsytrd(0, uplo, n, a, lda, d, e, tau, work, lwork, &info);

        ASSERT_EQ_INT(info, 0, "DSYTRD successful reduction");
        ASSERT_TRUE(d[0] != 0.0, "DSYTRD diagonal element d[0] nonzero");
        ASSERT_TRUE(e[0] != 0.0 || e[1] != 0.0, "DSYTRD off-diagonal has elements");
    }
}

/* Test GEBRD - Reduction to bidiagonal form */
static void test_gebrd_operations(void) {
    TEST_SUITE("LAPACK Computational - GEBRD (Bidiagonal Reduction)");

    TEST_CASE("DGEBRD: Reduce rectangular matrix to bidiagonal");
    {
        int m = 3, n = 2, lda = 3;
        double d[2], e[2], tauq[2], taup[2];
        double a[] = {1.0, 3.0, 5.0, 2.0, 4.0, 6.0};

        int info = cblas_dgebrd(0, m, n, a, lda, d, e, tauq, taup);

        ASSERT_EQ_INT(info, 0, "DGEBRD successful reduction");
        ASSERT_TRUE(d[0] != 0.0, "DGEBRD diagonal element d[0] nonzero");
    }
}

/* Test ORMLQ - Apply orthogonal transformation from LQ factorization */
static void test_ormlq_operations(void) {
    TEST_SUITE("LAPACK Computational - ORMLQ (Apply Q from LQ)");

    TEST_CASE("DORMLQ: Apply orthogonal matrix Q from LQ factorization");
    {
        int m = 2, n = 2, k = 2, lda = 2, ldc = 2, lwork = 100, info;
        double tau[2] = {0.0, 0.0};
        double work[100];
        double a[] = {1.0, 2.0, 3.0, 4.0};
        double c[] = {1.0, 0.0, 0.0, 1.0};

        cblas_dormlq('L', 'N', m, n, k, a, lda, tau, c, ldc, work, lwork, &info);

        ASSERT_EQ_INT(info, 0, "DORMLQ successful application");
    }
}

int main(int argc, char **argv) {
    (void)argc; (void)argv;
    printf("========================================\n");
    printf("LAPACK Computational Routines Test Suite\n");
    printf("========================================\n");

    srand(42);

    test_getrf_operations();
    test_geqrf_operations();
    test_getri_operations();
    test_potrf_operations();
    test_trtrs_operations();
    test_sytrd_operations();
    test_gebrd_operations();
    test_ormlq_operations();

    print_test_summary("LAPACK Computational");

    return (global_stats.failed_tests > 0) ? 1 : 0;
}
