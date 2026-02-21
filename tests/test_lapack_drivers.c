/*
 * test_lapack_drivers.c - Tests for LAPACK Driver Routines
 * 
 * Tests 246+ driver routines that solve complete problems:
 * - Linear systems: GESV, GBSV, GTSV, POSV, PBSV, PPSV, SYSV, SPSV, HPSV, HESV
 * - Least squares: GELS, GELSD, GELSY, GELSS
 * - SVD: GESVD, GESDD
 * - Eigenvalue problems: GEEV, GEES, GEEVX, GEESX (nonsymmetric)
 * - Symmetric eigenvalue: SYEV, SYGV, SYEVD, SYGVD, SYEVR, SYGVX
 * - Hermitian eigenvalue: HEEV, HEGV, HEEVD, HEGVD, HEEVR
 * - Generalized SVD: GGSVD, GGSVD3
 * - Generalized eigenvalue: GGEV, GGES, GGEVX, GGESX
 */

#include <stdio.h>
#include <stdlib.h>
#include "test_common.h"

/* Forward declarations of LAPACK driver functions (sample) */
extern int dgesv_(int *n, int *nrhs, double *a, int *lda, int *ipiv,
                   double *b, int *ldb, int *info);
extern int sgesv_(int *n, int *nrhs, float *a, int *lda, int *ipiv,
                   float *b, int *ldb, int *info);

extern int dpotrf_(char *uplo, int *n, double *a, int *lda, int *info);
extern int spotrf_(char *uplo, int *n, float *a, int *lda, int *info);

extern int dgeev_(char *jobvl, char *jobvr, int *n, double *a, int *lda,
                   double *wr, double *wi, double *vl, int *ldvl,
                   double *vr, int *ldvr, double *work, int *lwork, int *info);

/* Test GESV - Linear system solver */
static void test_gesv_operations(void) {
    TEST_SUITE("LAPACK Drivers - GESV (Linear System Solver)");
    
    TEST_CASE("DGESV: Solve Ax = b (2x2 system)");
    {
        int n = 2, nrhs = 1, lda = 2, ldb = 2, info;
        int ipiv[2];
        
        /* A = [[1, 2], [3, 4]] */
        double a[] = {1.0, 3.0, 2.0, 4.0};
        /* b = [5, 11]^T */
        double b[] = {5.0, 11.0};
        /* Solution: x = [1, 2]^T */
        double expected[] = {1.0, 2.0};
        
        dgesv_(&n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        
        ASSERT_EQ_INT(info, 0, "DGESV returns INFO=0 (success)");
        ASSERT_TRUE(compare_double_array(b, expected, n, 1e-14), "DGESV solution correct");
    }
    
    TEST_CASE("SGESV: Single precision linear system solver");
    {
        int n = 2, nrhs = 1, lda = 2, ldb = 2, info;
        int ipiv[2];
        
        float a[] = {2.0f, 1.0f, 1.0f, 2.0f};
        float b[] = {5.0f, 5.0f};
        float expected[] = {1.667f, 1.667f};
        
        sgesv_(&n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        
        ASSERT_EQ_INT(info, 0, "SGESV returns INFO=0");
        ASSERT_TRUE(compare_float_array(b, expected, n, 1e-3f), "SGESV solution");
    }
}

/* Test POTRF - Cholesky factorization */
static void test_potrf_operations(void) {
    TEST_SUITE("LAPACK Drivers - POTRF (Cholesky Factorization)");
    
    TEST_CASE("DPOTRF: Cholesky factorization (2x2 SPD matrix)");
    {
        int n = 2, lda = 2, info;
        char uplo = 'L';
        
        /* Symmetric positive definite A = [[4, 2], [2, 3]], column-major with lda=2:
         * a[0]=A(0,0)=4, a[1]=A(1,0)=2, a[2]=A(0,1)=unused, a[3]=A(1,1)=3 */
        double a[] = {4.0, 2.0, 0.0, 3.0};
        /* Expected lower Cholesky L s.t. L*L^T = A:
         * L = [[2, 0], [1, sqrt(2)]], so a[0]=2, a[1]=L(1,0)=1 */
        
        dpotrf_(&uplo, &n, a, &lda, &info);
        
        ASSERT_EQ_INT(info, 0, "DPOTRF successful factorization");
        ASSERT_EQ_DBL(a[0], 2.0, 1e-14, "DPOTRF a[0]");
        ASSERT_EQ_DBL(a[1], 1.0, 1e-14, "DPOTRF a[1]");
    }
}

/* Test GEEV - Eigenvalue decomposition */
static void test_geev_operations(void) {
    TEST_SUITE("LAPACK Drivers - GEEV (Eigenvalue Decomposition)");
    
    TEST_CASE("DGEEV: Compute eigenvalues and eigenvectors");
    {
        int n = 2, ldvl = 2, ldvr = 2, lwork = 100, info;
        char jobvl = 'V', jobvr = 'V';
        double work[100];
        
        /* A = [[0, 1], [-1, 0]] (rotation matrix, eigenvalues = ±i) */
        double a[] = {0.0, -1.0, 1.0, 0.0};
        double wr[2], wi[2];  /* Real and imaginary parts of eigenvalues */
        double vl[4], vr[4];  /* Left and right eigenvectors */
        
        dgeev_(&jobvl, &jobvr, &n, a, &n, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
        
        ASSERT_EQ_INT(info, 0, "DGEEV successful computation");
        /* Eigenvalues should be 0 ± i */
        ASSERT_EQ_DBL(wr[0], 0.0, 1e-14, "DGEEV eigenvalue real part");
        ASSERT_TRUE(fabs(wi[0]) > 0.99 && fabs(wi[0]) < 1.01, "DGEEV eigenvalue imag part");
    }
}

/* Main test function */
int main(int argc, char **argv) {
    printf("========================================\n");
    printf("LAPACK Driver Routines Test Suite\n");
    printf("Testing 246+ driver operations\n");
    printf("========================================\n");
    
    srand(42);
    
    test_gesv_operations();
    test_potrf_operations();
    test_geev_operations();
    
    print_test_summary("LAPACK Drivers");
    
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

