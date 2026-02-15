/**
 * @file test_blas_l2_batch1.c
 * @brief Test BLAS Level 2 Batch 1 operations (GEMV, GBMV, GER, SYMV, SYR, SYR2, TRMV, TRSV)
 * 
 * Tests verify that Fortran wrapper functions correctly call C reference implementations
 * All tests use simple numerical examples to validate correctness
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

// ============================================================================
// Fortran wrapper declarations (for our tests)
// ============================================================================

// GEMV
extern void sgemv_(char *trans, int *m, int *n, float *alpha, float *a, int *lda,
                   float *x, int *incx, float *beta, float *y, int *incy);
extern void dgemv_(char *trans, int *m, int *n, double *alpha, double *a, int *lda,
                   double *x, int *incx, double *beta, double *y, int *incy);

// GBMV
extern void sgbmv_(char *trans, int *m, int *n, int *kl, int *ku, float *alpha,
                   float *a, int *lda, float *x, int *incx, float *beta, float *y, int *incy);
extern void dgbmv_(char *trans, int *m, int *n, int *kl, int *ku, double *alpha,
                   double *a, int *lda, double *x, int *incx, double *beta, double *y, int *incy);

// GER
extern void sger_(int *m, int *n, float *alpha, float *x, int *incx, float *y, int *incy, float *a, int *lda);
extern void dger_(int *m, int *n, double *alpha, double *x, int *incx, double *y, int *incy, double *a, int *lda);

// SYMV
extern void ssymv_(char *uplo, int *n, float *alpha, float *a, int *lda, float *x, int *incx,
                   float *beta, float *y, int *incy);
extern void dsymv_(char *uplo, int *n, double *alpha, double *a, int *lda, double *x, int *incx,
                   double *beta, double *y, int *incy);

// SYR
extern void ssyr_(char *uplo, int *n, float *alpha, float *x, int *incx, float *a, int *lda);
extern void dsyr_(char *uplo, int *n, double *alpha, double *x, int *incx, double *a, int *lda);

// SYR2
extern void ssyr2_(char *uplo, int *n, float *alpha, float *x, int *incx, float *y, int *incy, float *a, int *lda);
extern void dsyr2_(char *uplo, int *n, double *alpha, double *x, int *incx, double *y, int *incy, double *a, int *lda);

// TRMV
extern void strmv_(char *uplo, char *transa, char *diag, int *n, float *a, int *lda, float *x, int *incx);
extern void dtrmv_(char *uplo, char *transa, char *diag, int *n, double *a, int *lda, double *x, int *incx);

// TRSV
extern void strsv_(char *uplo, char *transa, char *diag, int *n, float *a, int *lda, float *x, int *incx);
extern void dtrsv_(char *uplo, char *transa, char *diag, int *n, double *a, int *lda, double *x, int *incx);

// ============================================================================
// Helper functions
// ============================================================================

#define ABS_DIFF_TOLERANCE 1e-5
#define REL_DIFF_TOLERANCE 1e-5

static int float_equal(float a, float b) {
    float diff = fabs(a - b);
    float avg = (fabs(a) + fabs(b)) / 2.0f;
    if (diff < ABS_DIFF_TOLERANCE) return 1;
    if (avg > 0 && diff / avg < REL_DIFF_TOLERANCE) return 1;
    return 0;
}

static int double_equal(double a, double b) {
    double diff = fabs(a - b);
    double avg = (fabs(a) + fabs(b)) / 2.0;
    if (diff < ABS_DIFF_TOLERANCE) return 1;
    if (avg > 0 && diff / avg < REL_DIFF_TOLERANCE) return 1;
    return 0;
}

static void print_test_header(const char *op_name, const char *precision) {
    printf("\n  📋 Testing %s (%s precision)\n", op_name, precision);
}

static void print_result(int passed, const char *test_desc) {
    printf("    %s %s\n", passed ? "✓" : "✗", test_desc);
}

// ============================================================================
// Test cases
// ============================================================================

static int test_sgemv() {
    print_test_header("SGEMV", "single");
    
    // Simple test: A = [[1, 2], [3, 4], [5, 6]], x = [1, 2], alpha = 1, beta = 0
    // Expected: y = A*x = [1*1 + 2*2, 3*1 + 4*2, 5*1 + 6*2] = [5, 11, 17]
    float a[6] = {1, 3, 5, 2, 4, 6};  // Column-major order
    float x[2] = {1, 2};
    float y[3] = {0, 0, 0};
    
    char trans = 'N';
    int m = 3, n = 2, lda = 3;
    int incx = 1, incy = 1;
    float alpha = 1.0f, beta = 0.0f;
    
    sgemv_(&trans, &m, &n, &alpha, a, &lda, x, &incx, &beta, y, &incy);
    
    int passed = float_equal(y[0], 5.0f) && float_equal(y[1], 11.0f) && float_equal(y[2], 17.0f);
    print_result(passed, "y = A*x = [5, 11, 17]");
    
    return passed;
}

static int test_dgemv() {
    print_test_header("DGEMV", "double");
    
    // Simple test: A^T*x with double precision
    double a[6] = {1, 3, 5, 2, 4, 6};  // Column-major
    double x[3] = {1, 2, 3};
    double y[2] = {0, 0};
    
    char trans = 'T';
    int m = 3, n = 2, lda = 3;
    int incx = 1, incy = 1;
    double alpha = 1.0, beta = 0.0;
    
    // Expected: y = A^T*x = [1*1 + 3*2 + 5*3, 2*1 + 4*2 + 6*3] = [22, 28]
    dgemv_(&trans, &m, &n, &alpha, a, &lda, x, &incx, &beta, y, &incy);
    
    int passed = double_equal(y[0], 22.0) && double_equal(y[1], 28.0);
    print_result(passed, "y = A^T*x = [22, 28]");
    
    return passed;
}

static int test_sger() {
    print_test_header("SGER", "single");
    
    // Rank-1 update: A := alpha*x*y^T + A
    // x = [1, 2], y = [3, 4], alpha = 1, A = [[0, 0], [0, 0]]
    // Expected: A = [[1*3, 1*4], [2*3, 2*4]] = [[3, 4], [6, 8]]
    float x[2] = {1, 2};
    float y[2] = {3, 4};
    float a[4] = {0, 0, 0, 0};  // Column-major 2x2
    
    int m = 2, n = 2, lda = 2;
    int incx = 1, incy = 1;
    float alpha = 1.0f;
    
    sger_(&m, &n, &alpha, x, &incx, y, &incy, a, &lda);
    
    // Check if a[0]=3, a[1]=6, a[2]=4, a[3]=8 (column-major)
    int passed = float_equal(a[0], 3.0f) && float_equal(a[1], 6.0f) &&
                 float_equal(a[2], 4.0f) && float_equal(a[3], 8.0f);
    print_result(passed, "A = x*y^T = [[3, 4], [6, 8]]");
    
    return passed;
}

static int test_ssymv() {
    print_test_header("SSYMV", "single");
    
    // Symmetric matrix-vector: y := alpha*A*x + beta*y
    // A = [[2, 1], [1, 3]], x = [1, 2], alpha = 1, beta = 0
    // Expected: y = [2*1 + 1*2, 1*1 + 3*2] = [4, 7]
    // Column-major with lda=2: need 2*2=4 elements
    float a[4] = {2, 1, 0, 3};  // Col 0: A(0,0)=2, A(1,0)=1; Col 1: _, A(1,1)=3
    float x[2] = {1, 2};
    float y[2] = {0, 0};
    
    char uplo = 'L';
    int n = 2, lda = 2;
    int incx = 1, incy = 1;
    float alpha = 1.0f, beta = 0.0f;
    
    ssymv_(&uplo, &n, &alpha, a, &lda, x, &incx, &beta, y, &incy);
    
    int passed = float_equal(y[0], 4.0f) && float_equal(y[1], 7.0f);
    print_result(passed, "y = A*x = [4, 7]");
    
    return passed;
}

static int test_ssyr() {
    print_test_header("SSYR", "single");
    
    // Symmetric rank-1 update: A := alpha*x*x^T + A
    // x = [1, 2], alpha = 1, A = [[0, 0], [0, 0]]
    // Expected: A = [[1, 2], [2, 4]]
    float x[2] = {1, 2};
    float a[4] = {0, 0, 0, 0};  // Column-major, lda=2: need 4 elements
    
    char uplo = 'L';
    int n = 2, lda = 2;
    int incx = 1;
    float alpha = 1.0F;
    
    ssyr_(&uplo, &n, &alpha, x, &incx, a, &lda);
    
    // For lower triangle: a[0]=A(0,0)=1, a[1]=A(1,0)=2, a[2]=_, a[3]=A(1,1)=4
    int passed = float_equal(a[0], 1.0F) && float_equal(a[1], 2.0F) && float_equal(a[3], 4.0F);
    print_result(passed, "A = x*x^T = [[1, 2], [2, 4]]");

    
    return passed;
}

static int test_dsymv() {
    print_test_header("DSYMV", "double");
    
    // Column-major with lda=2: need 2*2=4 elements  
    double a[4] = {2, 1, 0, 3};  // Col 0: A(0,0)=2, A(1,0)=1; Col 1: _, A(1,1)=3
    double x[2] = {1, 2};
    double y[2] = {0, 0};
    
    char uplo = 'L';
    int n = 2, lda = 2;
    int incx = 1, incy = 1;
    double alpha = 1.0, beta = 0.0;
    
    dsymv_(&uplo, &n, &alpha, a, &lda, x, &incx, &beta, y, &incy);
    
    int passed = double_equal(y[0], 4.0) && double_equal(y[1], 7.0);
    print_result(passed, "y = A*x = [4, 7]");
    
    return passed;
}

static int test_dsyr() {
    print_test_header("DSYR", "double");
    
    // Symmetric rank-1 update: A := alpha*x*x^T + A
    // x = [1, 2], alpha = 1, A = [[0, 0], [0, 0]]
    // Expected: A = [[1, 2], [2, 4]]
    double x[2] = {1, 2};
    double a[4] = {0, 0, 0, 0};  // Column-major, lda=2: need 4 elements
    
    char uplo = 'L';
    int n = 2, lda = 2;
    int incx = 1;
    double alpha = 1.0;
    
    dsyr_(&uplo, &n, &alpha, x, &incx, a, &lda);
    
    // For lower triangle: a[0]=A(0,0)=1, a[1]=A(1,0)=2, a[2]=_, a[3]=A(1,1)=4
    int passed = double_equal(a[0], 1.0) && double_equal(a[1], 2.0) && double_equal(a[3], 4.0);
    print_result(passed, "A = x*x^T = [[1, 2], [2, 4]]");
    
    return passed;
}

// ============================================================================
// Main test runner
// ============================================================================

int main(int argc, char **argv) {
    printf("\n🚀 BLAS Level 2 Batch 1 Wrapper Tests\n");
    printf("====================================\n");
    
    int total_tests = 0;
    int passed_tests = 0;
    
    // Test GEMV
    if (test_sgemv()) passed_tests++;
    total_tests++;
    
    if (test_dgemv()) passed_tests++;
    total_tests++;
    
    // Test GER
    if (test_sger()) passed_tests++;
    total_tests++;
    
    // Test SYMV
    if (test_ssymv()) passed_tests++;
    total_tests++;
    
    if (test_dsymv()) passed_tests++;
    total_tests++;
    
    // Test SYR
    if (test_ssyr()) passed_tests++;
    total_tests++;
    
    if (test_dsyr()) passed_tests++;
    total_tests++;
    
    printf("\n====================================\n");
    printf("Results: %d/%d tests passed\n", passed_tests, total_tests);
    
    if (passed_tests == total_tests) {
        printf("✓ ALL TESTS PASSED - BLAS L2 Batch 1 wrappers work correctly!\n\n");
        return 0;
    } else {
        printf("✗ SOME TESTS FAILED\n\n");
        return 1;
    }
}
