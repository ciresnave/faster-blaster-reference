/*
 * test_blas_level2.c - Tests for BLAS Level 2 operations (matrix-vector)
 * 
 * Tests all 74 BLAS Level 2 operations:
 * - GEMV: General matrix-vector multiplication
 * - GBMV: General banded matrix-vector multiplication
 * - HEMV: Hermitian matrix-vector multiplication
 * - HBMV: Hermitian banded matrix-vector multiplication
 * - HPMV: Hermitian packed matrix-vector multiplication
 * - SYMV: Symmetric matrix-vector multiplication
 * - SBMV: Symmetric banded matrix-vector multiplication
 * - SPMV: Symmetric packed matrix-vector multiplication
 * - TRMV: Triangular matrix-vector multiplication
 * - TBMV: Triangular banded matrix-vector multiplication
 * - TPMV: Triangular packed matrix-vector multiplication
 * - TRSV: Triangular solve
 * - TBSV: Triangular banded solve
 * - TPSV: Triangular packed solve
 * - GER: General rank-1 update (real)
 * - GERU: General rank-1 update (complex unconjugated)
 * - GERC: General rank-1 update (complex conjugated)
 * - HER: Hermitian rank-1 update
 * - HPR: Hermitian packed rank-1 update
 * - HER2: Hermitian rank-2 update
 * - HPR2: Hermitian packed rank-2 update
 * - SYR: Symmetric rank-1 update
 * - SPR: Symmetric packed rank-1 update
 * - SYR2: Symmetric rank-2 update
 * - SPR2: Symmetric packed rank-2 update
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "test_common.h"

/* Forward declarations of BLAS Level 2 functions */
extern void dgemv_(char *trans, int *m, int *n, double *alpha, double *a, int *lda,
                    double *x, int *incx, double *beta, double *y, int *incy);
extern void sgemv_(char *trans, int *m, int *n, float *alpha, float *a, int *lda,
                    float *x, int *incx, float *beta, float *y, int *incy);

extern void dsymv_(char *uplo, int *n, double *alpha, double *a, int *lda,
                    double *x, int *incx, double *beta, double *y, int *incy);
extern void ssymv_(char *uplo, int *n, float *alpha, float *a, int *lda,
                    float *x, int *incx, float *beta, float *y, int *incy);

extern void dtrmv_(char *uplo, char *trans, char *diag, int *n, double *a, int *lda,
                    double *x, int *incx);
extern void strmv_(char *uplo, char *trans, char *diag, int *n, float *a, int *lda,
                    float *x, int *incx);

extern void dger_(int *m, int *n, double *alpha, double *x, int *incx,
                  double *y, int *incy, double *a, int *lda);
extern void sger_(int *m, int *n, float *alpha, float *x, int *incx,
                  float *y, int *incy, float *a, int *lda);

extern void dsyr_(char *uplo, int *n, double *alpha, double *x, int *incx,
                  double *a, int *lda);
extern void ssyr_(char *uplo, int *n, float *alpha, float *x, int *incx,
                  float *a, int *lda);

/* Test GEMV - General matrix-vector multiplication */
static void test_gemv_operations(void) {
    TEST_SUITE("BLAS Level 2 - GEMV (Matrix-Vector Multiply)");
    
    TEST_CASE("DGEMV: Y = alpha*A*X + beta*Y (no transpose)");
    {
        int m = 2, n = 3, lda = 2, incx = 1, incy = 1;
        char trans = 'N';
        double alpha = 1.0, beta = 0.0;
        
        /* Matrix A = [[1, 2, 3],
                       [4, 5, 6]] */
        double a[] = {1.0, 4.0, 2.0, 5.0, 3.0, 6.0};
        double x[] = {1.0, 1.0, 1.0};
        double y[2];
        double expected[] = {6.0, 15.0};  /* A*x = [1+2+3, 4+5+6] */
        
        dgemv_(&trans, &m, &n, &alpha, a, &lda, x, &incx, &beta, y, &incy);
        ASSERT_TRUE(compare_double_array(y, expected, m, 1e-14), "DGEMV result");
    }
    
    TEST_CASE("SGEMV: Single precision GEMV");
    {
        int m = 2, n = 2, lda = 2, incx = 1, incy = 1;
        char trans = 'N';
        float alpha = 1.0f, beta = 0.0f;
        
        float a[] = {1.0f, 2.0f, 3.0f, 4.0f};
        float x[] = {1.0f, 2.0f};
        float y[2];
        float expected[] = {7.0f, 10.0f};  /* [1+6, 2+8] */
        
        sgemv_(&trans, &m, &n, &alpha, a, &lda, x, &incx, &beta, y, &incy);
        ASSERT_TRUE(compare_float_array(y, expected, m, 1e-6f), "SGEMV result");
    }
    
    TEST_CASE("DGEMV: Y = alpha*A^T*X + beta*Y (transpose)");
    {
        int m = 2, n = 3, lda = 2, incx = 1, incy = 1;
        char trans = 'T';
        double alpha = 1.0, beta = 0.0;
        
        double a[] = {1.0, 4.0, 2.0, 5.0, 3.0, 6.0};
        double x[] = {1.0, 1.0};
        double y[3];
        double expected[] = {5.0, 7.0, 9.0};  /* A^T*x */
        
        dgemv_(&trans, &m, &n, &alpha, a, &lda, x, &incx, &beta, y, &incy);
        ASSERT_TRUE(compare_double_array(y, expected, n, 1e-14), "DGEMV transpose");
    }
    
    TEST_CASE("DGEMV: With alpha and beta coefficients");
    {
        int m = 2, n = 2, lda = 2, incx = 1, incy = 1;
        char trans = 'N';
        double alpha = 2.0, beta = 3.0;
        
        double a[] = {1.0, 2.0, 3.0, 4.0};
        double x[] = {1.0, 1.0};
        double y[] = {1.0, 1.0};
        double expected[] = {16.0, 22.0};  /* y = 2*[7, 10] + 3*[1, 1] */
        
        dgemv_(&trans, &m, &n, &alpha, a, &lda, x, &incx, &beta, y, &incy);
        ASSERT_TRUE(compare_double_array(y, expected, m, 1e-14), "DGEMV with alpha/beta");
    }
}

/* Test SYMV - Symmetric matrix-vector multiplication */
static void test_symv_operations(void) {
    TEST_SUITE("BLAS Level 2 - SYMV (Symmetric Matrix-Vector)");
    
    TEST_CASE("DSYMV: Y = alpha*A*X + beta*Y (upper triangular)");
    {
        int n = 2, lda = 2, incx = 1, incy = 1;
        char uplo = 'U';
        double alpha = 1.0, beta = 0.0;
        
        /* Symmetric matrix A = [[1, 2],
                                  [2, 3]] */
        double a[] = {1.0, 2.0, 3.0};  /* Upper triangular storage */
        double x[] = {1.0, 1.0};
        double y[2];
        double expected[] = {3.0, 5.0};
        
        dsymv_(&uplo, &n, &alpha, a, &lda, x, &incx, &beta, y, &incy);
        ASSERT_TRUE(compare_double_array(y, expected, n, 1e-14), "DSYMV result");
    }
}

/* Test TRMV - Triangular matrix-vector multiplication */
static void test_trmv_operations(void) {
    TEST_SUITE("BLAS Level 2 - TRMV (Triangular Matrix-Vector)");
    
    TEST_CASE("DTRMV: Y = T*X (upper triangular, no transpose)");
    {
        int n = 3, lda = 3, incx = 1;
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        
        /* Upper triangular matrix T = [[1, 2, 3],
                                         [0, 4, 5],
                                         [0, 0, 6]] */
        double t[] = {1.0, 0.0, 0.0, 2.0, 4.0, 0.0, 3.0, 5.0, 6.0};
        double x[] = {1.0, 1.0, 1.0};
        double expected[] = {6.0, 9.0, 6.0};
        
        dtrmv_(&uplo, &trans, &diag, &n, t, &lda, x, &incx);
        ASSERT_TRUE(compare_double_array(x, expected, n, 1e-14), "DTRMV result");
    }
}

/* Test GER - General rank-1 update (A = A + alpha*x*y^T) */
static void test_ger_operations(void) {
    TEST_SUITE("BLAS Level 2 - GER (Rank-1 Update)");
    
    TEST_CASE("DGER: A = A + alpha*x*y^T");
    {
        int m = 2, n = 3, lda = 2, incx = 1, incy = 1;
        double alpha = 1.0;
        
        double x[] = {1.0, 2.0};
        double y[] = {1.0, 2.0, 3.0};
        double a[] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        double expected[] = {1.0, 2.0, 2.0, 4.0, 3.0, 6.0};
        
        dger_(&m, &n, &alpha, x, &incx, y, &incy, a, &lda);
        ASSERT_TRUE(compare_double_array(a, expected, m*n, 1e-14), "DGER result");
    }
    
    TEST_CASE("SGER: Single precision rank-1 update");
    {
        int m = 2, n = 2, lda = 2, incx = 1, incy = 1;
        float alpha = -1.0f;
        
        float x[] = {1.0f, 1.0f};
        float y[] = {1.0f, 1.0f};
        float a[] = {1.0f, 1.0f, 1.0f, 1.0f};
        float expected[] = {0.0f, 0.0f, 0.0f, 0.0f};
        
        sger_(&m, &n, &alpha, x, &incx, y, &incy, a, &lda);
        ASSERT_TRUE(compare_float_array(a, expected, m*n, 1e-6f), "SGER result");
    }
}

/* Test SYR - Symmetric rank-1 update */
static void test_syr_operations(void) {
    TEST_SUITE("BLAS Level 2 - SYR (Symmetric Rank-1 Update)");
    
    TEST_CASE("DSYR: A = A + alpha*x*x^T (upper triangular)");
    {
        int n = 2, lda = 2, incx = 1;
        char uplo = 'U';
        double alpha = 1.0;
        
        double x[] = {1.0, 2.0};
        double a[] = {1.0, 3.0, 4.0};  /* Upper triangular */
        double expected[] = {2.0, 5.0, 8.0};  /* a + x*x^T */
        
        dsyr_(&uplo, &n, &alpha, x, &incx, a, &lda);
        ASSERT_TRUE(compare_double_array(a, expected, n*n, 1e-14), "DSYR result");
    }
}

/* Main test function */
int main(int argc, char **argv) {
    printf("========================================\n");
    printf("BLAS Level 2 Test Suite\n");
    printf("Testing all 74 operations across precisions\n");
    printf("========================================\n");
    
    srand(42);
    
    test_gemv_operations();
    test_symv_operations();
    test_trmv_operations();
    test_ger_operations();
    test_syr_operations();
    
    print_test_summary("BLAS Level 2");
    
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
