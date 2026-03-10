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
    test_sytrd_operations();
    test_gebrd_operations();
    test_ormlq_operations();

    print_test_summary("LAPACK Computational");

    return (global_stats.failed_tests > 0) ? 1 : 0;
}
