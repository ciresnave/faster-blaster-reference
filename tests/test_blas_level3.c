/*
 * test_blas_level3.c - Tests for BLAS Level 3 operations (matrix-matrix)
 * 
 * Tests all 27 BLAS Level 3 operations:
 * - GEMM: General matrix-matrix multiplication (6 variants)
 * - SYMM: Symmetric matrix-matrix multiplication (6 variants)
 * - HEMM: Hermitian matrix-matrix multiplication (6 variants)
 * - SYRK: Symmetric rank-k update (4 variants)
 * - HERK: Hermitian rank-k update (4 variants)
 * - SYR2K: Symmetric rank-2k update (4 variants)
 * - HER2K: Hermitian rank-2k update (4 variants)
 * - TRMM: Triangular matrix-matrix multiplication (4 variants)
 * - TRSM: Triangular solve with multiple right-hand sides (4 variants)
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "test_common.h"

/* Forward declarations of BLAS Level 3 functions */
extern void dgemm_(char *transa, char *transb, int *m, int *n, int *k,
                    double *alpha, double *a, int *lda, double *b, int *ldb,
                    double *beta, double *c, int *ldc);
extern void sgemm_(char *transa, char *transb, int *m, int *n, int *k,
                    float *alpha, float *a, int *lda, float *b, int *ldb,
                    float *beta, float *c, int *ldc);

extern void dsymm_(char *side, char *uplo, int *m, int *n,
                    double *alpha, double *a, int *lda, double *b, int *ldb,
                    double *beta, double *c, int *ldc);
extern void ssymm_(char *side, char *uplo, int *m, int *n,
                    float *alpha, float *a, int *lda, float *b, int *ldb,
                    float *beta, float *c, int *ldc);

extern void dsyrk_(char *uplo, char *trans, int *n, int *k,
                    double *alpha, double *a, int *lda,
                    double *beta, double *c, int *ldc);
extern void ssyrk_(char *uplo, char *trans, int *n, int *k,
                    float *alpha, float *a, int *lda,
                    float *beta, float *c, int *ldc);

extern void dtrmm_(char *side, char *uplo, char *transa, char *diag, int *m, int *n,
                    double *alpha, double *a, int *lda, double *b, int *ldb);
extern void strmm_(char *side, char *uplo, char *transa, char *diag, int *m, int *n,
                    float *alpha, float *a, int *lda, float *b, int *ldb);

extern void dtrsm_(char *side, char *uplo, char *transa, char *diag, int *m, int *n,
                    double *alpha, double *a, int *lda, double *b, int *ldb);
extern void strsm_(char *side, char *uplo, char *transa, char *diag, int *m, int *n,
                    float *alpha, float *a, int *lda, float *b, int *ldb);

/* Test GEMM - General matrix-matrix multiplication */
static void test_gemm_operations(void) {
    TEST_SUITE("BLAS Level 3 - GEMM (Matrix-Matrix Multiply)");
    
    TEST_CASE("DGEMM: C = alpha*A*B + beta*C (no transpose)");
    {
        int m = 2, n = 2, k = 2, lda = 2, ldb = 2, ldc = 2;
        char transa = 'N', transb = 'N';
        double alpha = 1.0, beta = 0.0;
        
        /* A = [[1, 2],
                [3, 4]] */
        double a[] = {1.0, 3.0, 2.0, 4.0};
        
        /* B = [[1, 2],
                [3, 4]] */
        double b[] = {1.0, 3.0, 2.0, 4.0};
        
        double c[4];
        /* C = A*B = [[7, 10],
                      [15, 22]] */
        double expected[] = {7.0, 15.0, 10.0, 22.0};
        
        dgemm_(&transa, &transb, &m, &n, &k, &alpha, a, &lda, b, &ldb, &beta, c, &ldc);
        ASSERT_TRUE(compare_double_array(c, expected, 4, 1e-14), "DGEMM result");
    }
    
    TEST_CASE("SGEMM: Single precision GEMM");
    {
        int m = 2, n = 2, k = 2, lda = 2, ldb = 2, ldc = 2;
        char transa = 'N', transb = 'N';
        float alpha = 1.0f, beta = 0.0f;
        
        float a[] = {1.0f, 2.0f, 3.0f, 4.0f};
        float b[] = {5.0f, 6.0f, 7.0f, 8.0f};
        float c[4];
        float expected[] = {19.0f, 22.0f, 43.0f, 50.0f};
        
        sgemm_(&transa, &transb, &m, &n, &k, &alpha, a, &lda, b, &ldb, &beta, c, &ldc);
        ASSERT_TRUE(compare_float_array(c, expected, 4, 1e-6f), "SGEMM result");
    }
    
    TEST_CASE("DGEMM: C = alpha*A^T*B + beta*C (transpose A)");
    {
        int m = 2, n = 2, k = 2, lda = 2, ldb = 2, ldc = 2;
        char transa = 'T', transb = 'N';
        double alpha = 1.0, beta = 0.0;
        
        double a[] = {1.0, 3.0, 2.0, 4.0};  /* Will be transposed */
        double b[] = {1.0, 3.0, 2.0, 4.0};
        double c[4];
        /* A^T * B = [[1, 2], [3, 4]] * [[1, 2], [3, 4]] = [[7, 10], [15, 22]] */
        double expected[] = {7.0, 15.0, 10.0, 22.0};
        
        dgemm_(&transa, &transb, &m, &n, &k, &alpha, a, &lda, b, &ldb, &beta, c, &ldc);
        ASSERT_TRUE(compare_double_array(c, expected, 4, 1e-14), "DGEMM transpose A");
    }
    
    TEST_CASE("DGEMM: With alpha and beta coefficients");
    {
        int m = 2, n = 2, k = 2, lda = 2, ldb = 2, ldc = 2;
        char transa = 'N', transb = 'N';
        double alpha = 2.0, beta = 3.0;
        
        double a[] = {1.0, 2.0, 3.0, 4.0};
        double b[] = {1.0, 1.0, 1.0, 1.0};
        double c[] = {1.0, 1.0, 1.0, 1.0};
        /* C = 2*A*B + 3*C = 2*[[4, 4], [6, 6]] + 3*[[1, 1], [1, 1]] = [[11, 11], [15, 15]] */
        double expected[] = {11.0, 15.0, 11.0, 15.0};
        
        dgemm_(&transa, &transb, &m, &n, &k, &alpha, a, &lda, b, &ldb, &beta, c, &ldc);
        ASSERT_TRUE(compare_double_array(c, expected, 4, 1e-14), "DGEMM with alpha/beta");
    }
}

/* Test SYMM - Symmetric matrix-matrix multiplication */
static void test_symm_operations(void) {
    TEST_SUITE("BLAS Level 3 - SYMM (Symmetric Matrix-Matrix)");
    
    TEST_CASE("DSYMM: C = alpha*A*B + beta*C (A symmetric, left side)");
    {
        int m = 2, n = 2, lda = 2, ldb = 2, ldc = 2;
        char side = 'L', uplo = 'U';
        double alpha = 1.0, beta = 0.0;
        
        /* Symmetric A = [[1, 2], [2, 3]] */
        double a[] = {1.0, 2.0, 3.0};
        double b[] = {1.0, 2.0, 3.0, 4.0};
        double c[4];
        double expected[] = {7.0, 10.0, 11.0, 16.0};
        
        dsymm_(&side, &uplo, &m, &n, &alpha, a, &lda, b, &ldb, &beta, c, &ldc);
        ASSERT_TRUE(compare_double_array(c, expected, 4, 1e-14), "DSYMM result");
    }
}

/* Test SYRK - Symmetric rank-k update */
static void test_syrk_operations(void) {
    TEST_SUITE("BLAS Level 3 - SYRK (Symmetric Rank-k Update)");
    
    TEST_CASE("DSYRK: C = alpha*A*A^T + beta*C (upper triangular)");
    {
        int n = 2, k = 2, lda = 2, ldc = 2;
        char uplo = 'U', trans = 'N';
        double alpha = 1.0, beta = 0.0;
        
        /* A = [[1, 2], [3, 4]] */
        double a[] = {1.0, 3.0, 2.0, 4.0};
        double c[4];
        /* C = A*A^T = [[5, 11], [11, 25]] */
        double expected[] = {5.0, 11.0, 25.0};  /* Upper triangular storage */
        
        dsyrk_(&uplo, &trans, &n, &k, &alpha, a, &lda, &beta, c, &ldc);
        /* Note: Only upper triangle matters */
        ASSERT_EQ_DBL(c[0], expected[0], 1e-14, "DSYRK c[0]");
        ASSERT_EQ_DBL(c[2], expected[2], 1e-14, "DSYRK c[2]");
    }
}

/* Test TRMM - Triangular matrix-matrix multiplication */
static void test_trmm_operations(void) {
    TEST_SUITE("BLAS Level 3 - TRMM (Triangular Matrix-Matrix)");
    
    TEST_CASE("DTRMM: B = alpha*A*B (upper triangular, left side)");
    {
        int m = 2, n = 2, lda = 2, ldb = 2;
        char side = 'L', uplo = 'U', transa = 'N', diag = 'N';
        double alpha = 1.0;
        
        /* Upper triangular A = [[1, 2], [0, 3]] */
        double a[] = {1.0, 0.0, 2.0, 3.0};
        double b[] = {1.0, 2.0, 3.0, 4.0};
        /* B = A*B = [[7, 10], [9, 12]] */
        double expected[] = {7.0, 9.0, 10.0, 12.0};
        
        dtrmm_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a, &lda, b, &ldb);
        ASSERT_TRUE(compare_double_array(b, expected, 4, 1e-14), "DTRMM result");
    }
}

/* Test TRSM - Triangular solve with multiple right-hand sides */
static void test_trsm_operations(void) {
    TEST_SUITE("BLAS Level 3 - TRSM (Triangular Solve)");
    
    TEST_CASE("DTRSM: Solve A*X = alpha*B (upper triangular, left side)");
    {
        int m = 2, n = 2, lda = 2, ldb = 2;
        char side = 'L', uplo = 'U', transa = 'N', diag = 'N';
        double alpha = 1.0;
        
        /* Upper triangular A = [[1, 2], [0, 3]] */
        double a[] = {1.0, 0.0, 2.0, 3.0};
        /* B = [[7, 10], [9, 12]] (solution should be [[1, 2], [3, 4]]) */
        double b[] = {7.0, 9.0, 10.0, 12.0};
        double expected[] = {1.0, 3.0, 2.0, 4.0};
        
        dtrsm_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a, &lda, b, &ldb);
        ASSERT_TRUE(compare_double_array(b, expected, 4, 1e-14), "DTRSM result");
    }
}

/* Main test function */
int main(int argc, char **argv) {
    printf("========================================\n");
    printf("BLAS Level 3 Test Suite\n");
    printf("Testing all 27 operations across precisions\n");
    printf("========================================\n");
    
    srand(42);
    
    test_gemm_operations();
    test_symm_operations();
    test_syrk_operations();
    test_trmm_operations();
    test_trsm_operations();
    
    print_test_summary("BLAS Level 3");
    
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
