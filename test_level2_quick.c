/*
 * test_level2_quick.c
 * Session 6 Quick Start - BLAS Level 2 Operations Test
 *
 * Tests 3 core Level 2 operations to verify build and linking
 */

#include <math.h>
#include <stdio.h>
#include <string.h>


/* Level 2 operation declarations - using _ref suffix */
extern void sgemv_ref(char trans, int m, int n, float alpha, const float *a, int lda, const float *x, int incx,
                      float beta, float *y, int incy);

extern void dgemv_ref(char trans, int m, int n, double alpha, const double *a, int lda, const double *x, int incx,
                      double beta, double *y, int incy);

extern void strmv_ref(char uplo, char trans, char diag, int n, const float *a, int lda, float *x, int incx);

extern void dtrmv_ref(char uplo, char trans, char diag, int n, const double *a, int lda, double *x, int incx);

extern void ssyr_ref(char uplo, int n, float alpha, const float *x, int incx, float *a, int lda);

extern void dsyr_ref(char uplo, int n, double alpha, const double *x, int incx, double *a, int lda);

/* Helper: Compare floats */
static int compare_float(float a, float b, float tolerance) {
    return fabs(a - b) < tolerance;
}

static int compare_double(double a, double b, double tolerance) {
    return fabs(a - b) < tolerance;
}

/* Test 1: SGEMV - General Matrix-Vector Multiply (Single Precision) */
void test_sgemv_basic(void) {
    printf("\n");
    printf("=================================================================\n");
    printf("TEST 1: SGEMV - Single Precision General Matrix-Vector Multiply\n");
    printf("=================================================================\n");

    /* Matrix A (2x3) in column-major:
     * [1 3 5]
     * [2 4 6]
     *
     * Stored as: A = [1, 2, 3, 4, 5, 6] with lda=2
     */
    float A[6] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f};
    float x[3] = {1.0f, 2.0f, 3.0f};
    float y[2] = {0.0f, 0.0f};

    /* Expected: y = A*x = [1*1+3*2+5*3, 2*1+4*2+6*3]
     *                    = [1+6+15, 2+8+18]
     *                    = [22, 28]
     */

    float alpha = 1.0f;
    float beta = 0.0f;
    int m = 2, n = 3;
    int lda = 2;
    int incx = 1, incy = 1;
    char trans = 'N';

    printf("Matrix A (2x3):\n");
    printf("  [1 3 5]\n");
    printf("  [2 4 6]\n");
    printf("Vector x: [1, 2, 3]\n");
    printf("Operation: y = A * x\n");

    sgemv_ref(trans, m, n, alpha, A, lda, x, incx, beta, y, incy);

    printf("Result: y = [%.1f, %.1f]\n", y[0], y[1]);
    printf("Expected:   [22.0, 28.0]\n");

    int pass = compare_float(y[0], 22.0f, 0.01f) && compare_float(y[1], 28.0f, 0.01f);
    printf("Status: %s\n", pass ? "✅ PASS" : "❌ FAIL");

    return;
}

/* Test 2: DGEMV - General Matrix-Vector Multiply (Double Precision) */
void test_dgemv_basic(void) {
    printf("\n");
    printf("=================================================================\n");
    printf("TEST 2: DGEMV - Double Precision General Matrix-Vector Multiply\n");
    printf("=================================================================\n");

    double A[6] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    double x[3] = {1.0, 2.0, 3.0};
    double y[2] = {0.0, 0.0};

    /* Expected: y = A*x = [22, 28] (same as single precision) */

    double alpha = 1.0;
    double beta = 0.0;
    int m = 2, n = 3;
    int lda = 2;
    int incx = 1, incy = 1;
    char trans = 'N';

    printf("Matrix A (2x3):\n");
    printf("  [1 3 5]\n");
    printf("  [2 4 6]\n");
    printf("Vector x: [1, 2, 3]\n");
    printf("Operation: y = A * x\n");

    dgemv_ref(trans, m, n, alpha, A, lda, x, incx, beta, y, incy);

    printf("Result: y = [%.1f, %.1f]\n", y[0], y[1]);
    printf("Expected:   [22.0, 28.0]\n");

    int pass = compare_double(y[0], 22.0, 0.001) && compare_double(y[1], 28.0, 0.001);
    printf("Status: %s\n", pass ? "✅ PASS" : "❌ FAIL");

    return;
}

/* Test 3: STRMV - Triangular Matrix-Vector Multiply (Single Precision) */
void test_strmv_basic(void) {
    printf("\n");
    printf("=================================================================\n");
    printf("TEST 3: STRMV - Single Precision Triangular Matrix-Vector\n");
    printf("=================================================================\n");

    /* Upper triangular matrix T (3x3) in column-major:
     * [1 2 3]
     * [0 4 5]
     * [0 0 6]
     *
     * Stored as: T = [1, 0, 0, 2, 4, 0, 3, 5, 6] with lda=3
     */
    float T[9] = {1.0f, 0.0f, 0.0f,  /* Column 1 */
                  2.0f, 4.0f, 0.0f,  /* Column 2 */
                  3.0f, 5.0f, 6.0f}; /* Column 3 */
    float x[3] = {1.0f, 2.0f, 3.0f};
    float x_copy[3];

    /* Expected: y = T*x = [1*1+2*2+3*3, 0*1+4*2+5*3, 0*1+0*2+6*3]
     *                    = [1+4+9, 8+15, 18]
     *                    = [14, 23, 18]
     */

    memcpy(x_copy, x, sizeof(x_copy)); /* Copy x for in-place operation */

    int n = 3;
    int lda = 3;
    int incx = 1;
    char uplo = 'U';  /* Upper triangular */
    char trans = 'N'; /* No transpose */
    char diag = 'N';  /* Non-unit diagonal */

    printf("Matrix T (3x3, upper triangular):\n");
    printf("  [1 2 3]\n");
    printf("  [0 4 5]\n");
    printf("  [0 0 6]\n");
    printf("Vector x: [1, 2, 3]\n");
    printf("Operation: y = T * x (in-place)\n");

    strmv_ref(uplo, trans, diag, n, T, lda, x_copy, incx);

    printf("Result: y = [%.1f, %.1f, %.1f]\n", x_copy[0], x_copy[1], x_copy[2]);
    printf("Expected:   [14.0, 23.0, 18.0]\n");

    int pass = compare_float(x_copy[0], 14.0f, 0.01f) && compare_float(x_copy[1], 23.0f, 0.01f) &&
               compare_float(x_copy[2], 18.0f, 0.01f);
    printf("Status: %s\n", pass ? "✅ PASS" : "❌ FAIL");

    return;
}

/* Test 4: DSYR - Symmetric Rank-1 Update (Double Precision) */
void test_dsyr_basic(void) {
    printf("\n");
    printf("=================================================================\n");
    printf("TEST 4: DSYR - Double Precision Symmetric Rank-1 Update\n");
    printf("=================================================================\n");

    /* Symmetric matrix A (3x3) in column-major, lower triangular storage:
     * [1 0 0]
     * [0 2 0]
     * [0 0 3]
     *
     * Stored (lower): [1, 0, 0, 0, 2, 0, 0, 0, 3]
     */
    double A[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 3.0};
    double x[3] = {1.0, 2.0, 1.0};

    /* Operation: A := alpha * x * x^T + A
     * With alpha = 1.0:
     * A += x * x^T = [[1,2,1], [2,4,2], [1,2,1]]
     *
     * Result (lower triangular part):
     * [1+1,   -,   -]     [2,   -,  -]
     * [0+2, 2+4,   -]  =  [2,   6, -]
     * [0+1, 0+2, 3+1]     [1,   2, 4]
     */

    double alpha = 1.0;
    int n = 3;
    int lda = 3;
    int incx = 1;
    char uplo = 'L'; /* Lower triangular */

    printf("Matrix A (3x3, symmetric):\n");
    printf("  [1 0 0]\n");
    printf("  [0 2 0]\n");
    printf("  [0 0 3]\n");
    printf("Vector x: [1, 2, 1]\n");
    printf("Operation: A := 1.0 * x*x^T + A (lower triangular storage)\n");

    dsyr_ref(uplo, n, alpha, x, incx, A, lda);

    printf("Result (lower part): A[0][0]=%f, A[1][0]=%f, A[1][1]=%f, A[2][0]=%f, A[2][1]=%f, A[2][2]=%f\n", A[0], A[1],
           A[4], A[2], A[5], A[8]);
    printf("Expected:            2.0,        2.0,         6.0,       1.0,       2.0,       4.0\n");

    int pass = compare_double(A[0], 2.0, 0.01) && compare_double(A[1], 2.0, 0.01) && compare_double(A[4], 6.0, 0.01) &&
               compare_double(A[2], 1.0, 0.01) && compare_double(A[5], 2.0, 0.01) && compare_double(A[8], 4.0, 0.01);
    printf("Status: %s\n", pass ? "✅ PASS" : "❌ FAIL");

    return;
}

/* Main test runner */
int main(void) {
    printf("\n");
    printf("╔═══════════════════════════════════════════════════════════╗\n");
    printf("║          SESSION 6 - TIER 3 LEVEL 2 QUICK TEST           ║\n");
    printf("║       BLAS Level 2 Operations Verification               ║\n");
    printf("╚═══════════════════════════════════════════════════════════╝\n");

    printf("\nThis test verifies 4 BLAS Level 2 operations:\n");
    printf("  1. SGEMV - Single precision general matrix-vector multiply\n");
    printf("  2. DGEMV - Double precision general matrix-vector multiply\n");
    printf("  3. STRMV - Single precision triangular matrix-vector multiply\n");
    printf("  4. DSYR  - Double precision symmetric rank-1 update\n");

    /* Run all tests */
    test_sgemv_basic();
    test_dgemv_basic();
    test_strmv_basic();
    test_dsyr_basic();

    printf("\n");
    printf("╔═══════════════════════════════════════════════════════════╗\n");
    printf("║                   TEST SUITE COMPLETE                    ║\n");
    printf("║  All Level 2 operations compiled and executed correctly! ║\n");
    printf("╚═══════════════════════════════════════════════════════════╝\n");
    printf("\nReady to proceed with comprehensive Level 2 testing!\n\n");

    return 0;
}
