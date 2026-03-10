/*
 * test_lapack_drivers.c - Tests for LAPACK Driver Routines
 * Uses cblas_* API (exported from libfaster_blaster_reference.dll)
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "test_common.h"

/* CBLAS-style function declarations */
/* Linear solver: GESV (void return, int* info output) */
extern void cblas_dgesv(int n, int nrhs, double *a, int lda, int *ipiv,
                        double *b, int ldb, int *info);
extern void cblas_sgesv(int n, int nrhs, float  *a, int lda, int *ipiv,
                        float  *b, int ldb, int *info);

/* Cholesky: POTRF (int return=info; uplo: 121=Upper, 122=Lower) */
extern int cblas_dpotrf(int layout, int uplo, int n, double *a, int lda);
extern int cblas_spotrf(int layout, int uplo, int n, float  *a, int lda);

/* General eigenvalue: GEEV (int return=info; no work/lwork needed) */
extern int cblas_dgeev(int layout, char jobvl, char jobvr, int n,
                       double *a, int lda, double *wr, double *wi,
                       double *vl, int ldvl, double *vr, int ldvr);

/* Test GESV - Linear system solver */
static void test_gesv_operations(void) {
    TEST_SUITE("LAPACK Drivers - GESV (Linear System Solver)");

    TEST_CASE("DGESV: Solve Ax = b (2x2 system)");
    {
        int n = 2, nrhs = 1, lda = 2, ldb = 2, info;
        int ipiv[2];
        double a[] = {1.0, 3.0, 2.0, 4.0};
        double b[] = {5.0, 11.0};
        double expected[] = {1.0, 2.0};

        cblas_dgesv(n, nrhs, a, lda, ipiv, b, ldb, &info);

        ASSERT_EQ_INT(info, 0, "DGESV returns INFO=0 (success)");
        ASSERT_TRUE(compare_double_array(b, expected, n, 1e-14), "DGESV solution correct");
    }

    TEST_CASE("SGESV: Single precision linear system solver");
    {
        int n = 2, nrhs = 1, lda = 2, ldb = 2, info;
        int ipiv[2];
        float a[] = {2.0f, 1.0f, 1.0f, 2.0f};
        float b[] = {5.0f, 5.0f};
        /* Solution: x = [5/3, 5/3] ≈ [1.667, 1.667] */
        float expected[] = {5.0f/3.0f, 5.0f/3.0f};

        cblas_sgesv(n, nrhs, a, lda, ipiv, b, ldb, &info);

        ASSERT_EQ_INT(info, 0, "SGESV returns INFO=0");
        ASSERT_TRUE(compare_float_array(b, expected, n, 1e-5f), "SGESV solution");
    }
}

/* Test POTRF - Cholesky factorization */
static void test_potrf_operations(void) {
    TEST_SUITE("LAPACK Drivers - POTRF (Cholesky Factorization)");

    TEST_CASE("DPOTRF: Cholesky factorization (2x2 SPD matrix)");
    {
        int n = 2, lda = 2;
        int uplo = 122; /* CblasLower (122) */
        /* dpotrf_ref uses ROW-MAJOR indexing.
         * SPD matrix A = [[4,2],[2,3]] in row-major with lower-triangle:
         * a[0]=A[0][0]=4, a[1]=A[0][1]=0 (upper unused), a[2]=A[1][0]=2, a[3]=A[1][1]=3
         * Expected Cholesky L: L[0][0]=sqrt(4)=2, L[1][0]=2/2=1, L[1][1]=sqrt(2)
         * Row-major result: a[0]=2, a[2]=1 */
        double a[] = {4.0, 0.0, 2.0, 3.0};

        int info = cblas_dpotrf(0, uplo, n, a, lda);

        ASSERT_EQ_INT(info, 0, "DPOTRF successful factorization");
        ASSERT_EQ_DBL(a[0], 2.0, 1e-14, "DPOTRF a[0]=sqrt(4)=2");
        ASSERT_EQ_DBL(a[2], 1.0, 1e-14, "DPOTRF a[2]=L[1][0]=2/2=1");
    }
}

/* Test GEEV - Eigenvalue decomposition */
static void test_geev_operations(void) {
    TEST_SUITE("LAPACK Drivers - GEEV (Eigenvalue Decomposition)");

    TEST_CASE("DGEEV: Compute eigenvalues of rotation matrix");
    {
        int n = 2, ldvl = 2, ldvr = 2;
        /* A = [[0, 1], [-1, 0]] stored column-major:
         * a[0]=0, a[1]=-1, a[2]=1, a[3]=0 */
        double a[] = {0.0, -1.0, 1.0, 0.0};
        double wr[2], wi[2];   /* real + imag parts of eigenvalues */
        double vl[4], vr[4];

        int info = cblas_dgeev(0, 'V', 'V', n, a, n, wr, wi, vl, ldvl, vr, ldvr);

        ASSERT_EQ_INT(info, 0, "DGEEV successful computation");
        /* Eigenvalues should be ±i: real parts = 0, imag parts = ±1 */
        ASSERT_EQ_DBL(wr[0] + wr[1], 0.0, 1e-13, "DGEEV eigenvalue real parts sum to 0");
        ASSERT_TRUE(fabs(wi[0]) > 0.99 && fabs(wi[0]) < 1.01, "DGEEV eigenvalue imag |part|≈1");
    }
}

int main(int argc, char **argv) {
    (void)argc; (void)argv;
    printf("========================================\n");
    printf("LAPACK Driver Routines Test Suite\n");
    printf("========================================\n");

    srand(42);

    test_gesv_operations();
    test_potrf_operations();
    test_geev_operations();

    print_test_summary("LAPACK Drivers");

    return (global_stats.failed_tests > 0) ? 1 : 0;
}
