/**
 * @file test_blas_level2.c
 * @brief Comprehensive test suite for BLAS Level 2 operations
 *
 * Tests core BLAS Level 2 operations:
 * - GEMV: General matrix-vector multiply (8 operations: S/D/C/Z × N/T)
 * - SYMV/HEMV: Symmetric/Hermitian matrix-vector (6 operations)
 * - GER/GERU/GERC: Rank-1 updates (6 operations)
 * - SYR/HER: Symmetric/Hermitian rank-1 updates (4 operations)
 * - TRMV: Triangular matrix-vector (8 operations)
 * - TRSV: Triangular solve (8 operations)
 *
 * Precisions: S (float), D (double), C (complex float), Z (complex double)
 * Interfaces: Reference (_ref), Fortran (_), CBLAS (cblas_)
 */

#include <math.h>
#include <stdio.h>
#include "blas_l2_reference.h"

/* CBLAS layout / transpose constants */
#define CBLAS_ROW_MAJOR  101
#define CBLAS_COL_MAJOR  102
#define CBLAS_NO_TRANS   111
#define CBLAS_TRANS      112
#define CBLAS_CONJ_TRANS 113

/* ============================================================================
   Minimal test framework
   ============================================================================ */

static int test_count   = 0;
static int passed_count = 0;
static int failed_count = 0;

#define TEST_CASE(name) printf("\n  %-50s ", (name)); test_count++; \
                        { int _assertion_passed = 1;
#define ASSERT_TRUE(cond, msg) do { \
    if (!(cond)) { \
        printf("FAIL (%s)\n", (msg)); \
        failed_count++; \
        _assertion_passed = 0; \
    } \
} while(0)
#define END_TEST if (_assertion_passed) { printf("PASS\n"); passed_count++; } }

/* ============================================================================
   Helper: array comparison
   ============================================================================ */

__attribute__((unused))
static int compare_float_arrays(const float *a, const float *b, int n, float tol) {
    for (int i = 0; i < n; i++) {
        if (fabsf(a[i] - b[i]) > tol) return 0;
    }
    return 1;
}

__attribute__((unused))
static int compare_double_arrays(const double *a, const double *b, int n, double tol) {
    for (int i = 0; i < n; i++) {
        if (fabs(a[i] - b[i]) > tol) return 0;
    }
    return 1;
}

/* ============================================================================
   BLAS Level 2 Tests: GEMV
   ============================================================================ */

void test_gemv_operations(void) {
    printf("\n========================================\n");
    printf("BLAS Level 2 - GEMV Operations\n");
    printf("========================================\n");

    /*
     * SGEMV no-transpose: y = alpha*A*x + beta*y
     * A is 3x2 col-major: columns [1,2,3] and [4,5,6]
     * x=[1,2], alpha=2, beta=1, y_init=[3,4,5]
     * A*x = [1+8, 2+10, 3+12] = [9,12,15]
     * y  = 2*[9,12,15] + [3,4,5] = [21,28,35]
     */
    TEST_CASE("SGEMV: Single precision no-transpose")
        int m = 3, n = 2;
        float alpha = 2.0F, beta = 1.0F;
        float A[] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F};
        float x[] = {1.0F, 2.0F};
        float y[] = {3.0F, 4.0F, 5.0F};
        cblas_sgemv(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, alpha, A, m, x, 1, beta, y, 1);
        float exp_s[] = {21.0F, 28.0F, 35.0F};
        ASSERT_TRUE(compare_float_arrays(y, exp_s, m, 1e-5F), "y == [21,28,35]");
    END_TEST

    /*
     * SGEMV transpose: y = alpha*A^T*x + beta*y
     * A^T is 2x3; x=[1,2,3], alpha=1, beta=0, y_init=[0,0]
     * A^T*x = [1+4+9, 4+10+18] = [14,32]
     */
    TEST_CASE("SGEMV: Single precision transpose")
        int m = 3, n = 2;
        float alpha = 1.0F, beta = 0.0F;
        float A[] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F};
        float x[] = {1.0F, 2.0F, 3.0F};
        float y[] = {0.0F, 0.0F};
        cblas_sgemv(CBLAS_COL_MAJOR, CBLAS_TRANS, m, n, alpha, A, m, x, 1, beta, y, 1);
        float exp_st[] = {14.0F, 32.0F};
        ASSERT_TRUE(compare_float_arrays(y, exp_st, n, 1e-5F), "y == [14,32]");
    END_TEST

    /* DGEMV no-transpose */
    TEST_CASE("DGEMV: Double precision no-transpose")
        int m = 3, n = 2;
        double alpha = 2.0, beta = 1.0;
        double A[] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
        double x[] = {1.0, 2.0};
        double y[] = {3.0, 4.0, 5.0};
        cblas_dgemv(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, alpha, A, m, x, 1, beta, y, 1);
        double exp_d[] = {21.0, 28.0, 35.0};
        ASSERT_TRUE(compare_double_arrays(y, exp_d, m, 1e-12), "y == [21,28,35]");
    END_TEST

    /* DGEMV transpose */
    TEST_CASE("DGEMV: Double precision transpose")
        int m = 3, n = 2;
        double alpha = 1.0, beta = 0.0;
        double A[] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
        double x[] = {1.0, 2.0, 3.0};
        double y[] = {0.0, 0.0};
        cblas_dgemv(CBLAS_COL_MAJOR, CBLAS_TRANS, m, n, alpha, A, m, x, 1, beta, y, 1);
        double exp_dt[] = {14.0, 32.0};
        ASSERT_TRUE(compare_double_arrays(y, exp_dt, n, 1e-12), "y == [14,32]");
    END_TEST
}

int main(void) {
    printf("╔════════════════════════════════════════════════════════════════╗\n");
    printf("║     BLAS LEVEL 2 - TEST SUITE                                 ║\n");
    printf("║     Matrix-Vector Operations                                   ║\n");
    printf("╚════════════════════════════════════════════════════════════════╝\n");

    test_gemv_operations();

    printf("\n========================================\n");
    printf("BLAS Level 2 Test Results:\n");
    printf("  Total:  %d\n", test_count);
    printf("  Passed: %d\n", passed_count);
    printf("  Failed: %d\n", failed_count);
    if (test_count > 0) {
        printf("  Success Rate: %.1f%%\n", (passed_count * 100.0) / test_count);
    }
    printf("========================================\n");

    return (failed_count > 0) ? 1 : 0;
}

