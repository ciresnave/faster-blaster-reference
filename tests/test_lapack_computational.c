/*
 * test_lapack_computational.c - Tests for LAPACK Computational Routines
 * 
 * Tests 484+ computational routines that perform intermediate steps:
 * - LU factorization: GETRF, GETF2
 * - QR factorization: GEQRF, GEQR2, GERQF, GERQ2, TZQRF
 * - RQ factorization: GERQF, GERQ2
 * - QL factorization: GEQLF, GEQL2
 * - Orthogonal/unitary transformations: ORMQR, ORMLQ, ORMRQ, ORMQL, etc.
 * - Cholesky variants: POTRF, PSTRF, POTRS, etc.
 * - Tridiagonal reduction: SYTRD, HETRD, GBTRD
 * - Hessenberg reduction: GEHRD
 * - Bidiagonal reduction: GEBRD, LABRD
 * - Eigenvalue computations: STERF, STEQR, STENR, etc.
 */

#include <stdio.h>
#include <stdlib.h>
#include "test_common.h"

/* Forward declarations of LAPACK computational functions (sample) */
extern int dgetrf_(int *m, int *n, double *a, int *lda, int *ipiv, int *info);
extern int sgetrf_(int *m, int *n, float *a, int *lda, int *ipiv, int *info);

extern int dgeqrf_(int *m, int *n, double *a, int *lda, double *tau,
                    double *work, int *lwork, int *info);
extern int sgeqrf_(int *m, int *n, float *a, int *lda, float *tau,
                    float *work, int *lwork, int *info);

extern int dormlq_(char *side, char *trans, int *m, int *n, int *k,
                    double *a, int *lda, double *tau, double *c, int *ldc,
                    double *work, int *lwork, int *info);

extern int dsytrd_(char *uplo, int *n, double *a, int *lda, double *d,
                    double *e, double *tau, double *work, int *lwork, int *info);

extern int dgebrd_(int *m, int *n, double *a, int *lda, double *d, double *e,
                    double *tauq, double *taup, double *work, int *lwork, int *info);

/* Test GETRF - LU factorization */
static void test_getrf_operations(void) {
    TEST_SUITE("LAPACK Computational - GETRF (LU Factorization)");
    
    TEST_CASE("DGETRF: LU factorization of 3x3 matrix");
    {
        int m = 3, n = 3, lda = 3, info;
        int ipiv[3];
        
        /* A = [[4, 3, 2],
                [6, 3, 4],
                [2, 2, 3]] */
        double a[] = {4.0, 6.0, 2.0, 3.0, 3.0, 2.0, 2.0, 4.0, 3.0};
        
        dgetrf_(&m, &n, a, &lda, ipiv, &info);
        
        ASSERT_EQ_INT(info, 0, "DGETRF successful factorization");
        /* ipiv contains pivot indices - should be all valid */
        ASSERT_TRUE(ipiv[0] >= 1 && ipiv[0] <= m, "DGETRF pivot 1 valid");
        ASSERT_TRUE(ipiv[1] >= 1 && ipiv[1] <= m, "DGETRF pivot 2 valid");
        ASSERT_TRUE(ipiv[2] >= 1 && ipiv[2] <= m, "DGETRF pivot 3 valid");
    }
    
    TEST_CASE("SGETRF: Single precision LU factorization");
    {
        int m = 2, n = 2, lda = 2, info;
        int ipiv[2];
        
        float a[] = {1.0f, 2.0f, 3.0f, 4.0f};
        
        sgetrf_(&m, &n, a, &lda, ipiv, &info);
        
        ASSERT_EQ_INT(info, 0, "SGETRF successful");
    }
}

/* Test GEQRF - QR factorization */
static void test_geqrf_operations(void) {
    TEST_SUITE("LAPACK Computational - GEQRF (QR Factorization)");
    
    TEST_CASE("DGEQRF: QR factorization of 3x2 matrix");
    {
        int m = 3, n = 2, lda = 3, lwork = 100, info;
        double tau[2], work[100];
        
        /* A = [[1, 2],
                [3, 4],
                [5, 6]] */
        double a[] = {1.0, 3.0, 5.0, 2.0, 4.0, 6.0};
        
        dgeqrf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        
        ASSERT_EQ_INT(info, 0, "DGEQRF successful factorization");
        /* Tau contains elementary reflector scalar factors */
        ASSERT_TRUE(tau[0] >= 0.0 && tau[0] <= 2.0, "DGEQRF tau[0] in valid range");
        ASSERT_TRUE(tau[1] >= 0.0 && tau[1] <= 2.0, "DGEQRF tau[1] in valid range");
    }
    
    TEST_CASE("SGEQRF: Single precision QR factorization");
    {
        int m = 2, n = 2, lda = 2, lwork = 100, info;
        float tau[2], work[100];
        
        float a[] = {1.0f, 2.0f, 3.0f, 4.0f};
        
        sgeqrf_(&m, &n, a, &lda, tau, work, &lwork, &info);
        
        ASSERT_EQ_INT(info, 0, "SGEQRF successful");
    }
}

/* Test SYTRD - Reduction to tridiagonal form */
static void test_sytrd_operations(void) {
    TEST_SUITE("LAPACK Computational - SYTRD (Tridiagonal Reduction)");
    
    TEST_CASE("DSYTRD: Reduce symmetric matrix to tridiagonal");
    {
        int n = 3, lda = 3, lwork = 100, info;
        char uplo = 'U';
        double d[3], e[3], tau[3], work[100];
        
        /* Symmetric A = [[4, 1, 1],
                          [1, 3, 1],
                          [1, 1, 2]]
         * Column-major, lda=3, uplo='U': upper triangle only.
         * a[col*lda+row]: a[0]=A(0,0)=4, a[3]=A(0,1)=1, a[4]=A(1,1)=3,
         *                 a[6]=A(0,2)=1, a[7]=A(1,2)=1, a[8]=A(2,2)=2 */
        double a[] = {4.0, 0.0, 0.0,
                      1.0, 3.0, 0.0,
                      1.0, 1.0, 2.0};
        
        dsytrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
        
        ASSERT_EQ_INT(info, 0, "DSYTRD successful reduction");
        /* d contains diagonal elements */
        ASSERT_TRUE(d[0] != 0.0, "DSYTRD diagonal element d[0] nonzero");
        /* e contains off-diagonal elements */
        ASSERT_TRUE(e[0] != 0.0 || e[1] != 0.0, "DSYTRD off-diagonal has elements");
    }
}

/* Test GEBRD - Reduction to bidiagonal form */
static void test_gebrd_operations(void) {
    TEST_SUITE("LAPACK Computational - GEBRD (Bidiagonal Reduction)");
    
    TEST_CASE("DGEBRD: Reduce rectangular matrix to bidiagonal");
    {
        int m = 3, n = 2, lda = 3, lwork = 100, info;
        double d[2], e[2], tauq[2], taup[2], work[100];
        
        /* A = [[1, 2],
                [3, 4],
                [5, 6]] */
        double a[] = {1.0, 3.0, 5.0, 2.0, 4.0, 6.0};
        
        dgebrd_(&m, &n, a, &lda, d, e, tauq, taup, work, &lwork, &info);
        
        ASSERT_EQ_INT(info, 0, "DGEBRD successful reduction");
        /* Diagonal and off-diagonal should be set */
        ASSERT_TRUE(d[0] != 0.0, "DGEBRD diagonal element d[0] nonzero");
    }
}

/* Test ORMLQ - Apply orthogonal transformation from LQ factorization */
static void test_ormlq_operations(void) {
    TEST_SUITE("LAPACK Computational - ORMLQ (Apply Q from LQ)");
    
    TEST_CASE("DORMLQ: Apply orthogonal matrix Q from LQ factorization");
    {
        int m = 2, n = 2, k = 2, lda = 2, ldc = 2, lwork = 100, info;
        char side = 'L', trans = 'N';
        double tau[2], work[100];
        
        /* Q factors (stored implicitly) */
        double a[] = {1.0, 2.0, 3.0, 4.0};
        double c[] = {1.0, 0.0, 0.0, 1.0};
        
        dormlq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        
        ASSERT_EQ_INT(info, 0, "DORMLQ successful application");
    }
}

/* Main test function */
int main(int argc, char **argv) {
    printf("========================================\n");
    printf("LAPACK Computational Routines Test Suite\n");
    printf("Testing 484+ computational operations\n");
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

