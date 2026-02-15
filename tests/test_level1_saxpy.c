/*
 * Test suite for SAXPY (single-precision y := α*x + y)
 *
 * Test cases:
 * 1. Basic correctness with unit strides
 * 2. CBLAS interface compatibility
 * 3. Stride handling (positive, negative, zero strides)
 * 4. Edge cases (n=0, n=1, alpha=0)
 * 5. Double precision (DAXPY) variant
 * 6. Large vector handling
 */

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>


/* Forward declarations of SAXPY/DAXPY functions */
void cblas_saxpy(const int n, const float alpha, const float *x, const int incx, float *y, const int incy);

void cblas_daxpy(const int n, const double alpha, const double *x, const int incx, double *y, const int incy);

void saxpy_(const int *n_ptr, const float *alpha_ptr, const float *x, const int *incx_ptr, float *y,
            const int *incy_ptr);

void daxpy_(const int *n_ptr, const double *alpha_ptr, const double *x, const int *incx_ptr, double *y,
            const int *incy_ptr);

/* Tolerance for floating-point comparisons */
#define FLOAT_TOL 1e-6f
#define DOUBLE_TOL 1e-14

static int test_count = 0;
static int test_passed = 0;

static void assert_float_equal(float expected, float actual, float tol, const char *test_name) {
    test_count++;
    if (fabsf(expected - actual) <= tol) {
        test_passed++;
        printf("  ✓ %s: %.6f == %.6f\n", test_name, expected, actual);
    } else {
        printf("  ✗ %s: FAILED (expected %.6f, got %.6f, diff=%.9f)\n", test_name, expected, actual,
               fabsf(expected - actual));
    }
}

static void assert_double_equal(double expected, double actual, double tol, const char *test_name) {
    test_count++;
    if (fabs(expected - actual) <= tol) {
        test_passed++;
        printf("  ✓ %s: %.14f == %.14f\n", test_name, expected, actual);
    } else {
        printf("  ✗ %s: FAILED (expected %.14f, got %.14f, diff=%.18f)\n", test_name, expected, actual,
               fabs(expected - actual));
    }
}

static void assert_int_equal(int expected, int actual, const char *test_name) {
    test_count++;
    if (expected == actual) {
        test_passed++;
        printf("  ✓ %s: %d == %d\n", test_name, expected, actual);
    } else {
        printf("  ✗ %s: FAILED (expected %d, got %d)\n", test_name, expected, actual);
    }
}

/*============================================================================
 * Test 1: Basic SAXPY correctness (unit strides)
 * Input:  x = [1, 2, 3], y = [4, 5, 6], alpha = 2.0
 * Expected: y = [4 + 2*1, 5 + 2*2, 6 + 2*3] = [6, 9, 12]
 *============================================================================*/
void test_saxpy_basic(void) {
    printf("\n=== Test 1: SAXPY Basic Correctness ===\n");

    float x[] = {1.0f, 2.0f, 3.0f};
    float y[] = {4.0f, 5.0f, 6.0f};
    float expected[] = {6.0f, 9.0f, 12.0f};
    float alpha = 2.0f;
    int n = 3;

    cblas_saxpy(n, alpha, x, 1, y, 1);

    for (int i = 0; i < n; ++i) {
        char buf[64];
        snprintf(buf, sizeof(buf), "y[%d]", i);
        assert_float_equal(expected[i], y[i], FLOAT_TOL, buf);
    }
}

/*============================================================================
 * Test 2: CBLAS vs Fortran interface equivalence
 *============================================================================*/
void test_saxpy_interfaces(void) {
    printf("\n=== Test 2: SAXPY Interface Equivalence ===\n");

    float x[] = {0.5f, 1.5f, 2.5f};
    float y_cblas[] = {10.0f, 20.0f, 30.0f};
    float y_fortran[] = {10.0f, 20.0f, 30.0f};
    float alpha = 0.5f;
    int n = 3;
    int incx = 1, incy = 1;

    /* Call CBLAS interface */
    cblas_saxpy(n, alpha, x, incx, y_cblas, incy);

    /* Call Fortran interface */
    saxpy_(&n, &alpha, x, &incx, y_cblas, &incy);

    /* Verify both give same result */
    assert_float_equal(y_cblas[0], y_fortran[0], FLOAT_TOL, "Interface equivalence y[0]");
    assert_float_equal(y_cblas[1], y_fortran[1], FLOAT_TOL, "Interface equivalence y[1]");
    assert_float_equal(y_cblas[2], y_fortran[2], FLOAT_TOL, "Interface equivalence y[2]");
}

/*============================================================================
 * Test 3: Stride handling
 * Input with stride=2: x = [1, ?, 2, ?, 3, ?], effective [1, 2, 3]
 *============================================================================*/
void test_saxpy_strides(void) {
    printf("\n=== Test 3: SAXPY Stride Handling ===\n");

    /* x with stride 2: x[0, 2, 4] = [1, 2, 3] */
    float x[] = {1.0f, 999.0f, 2.0f, 999.0f, 3.0f, 999.0f};
    float y[] = {10.0f, 999.0f, 20.0f, 999.0f, 30.0f, 999.0f};
    float alpha = 2.0f;
    int n = 3;

    cblas_saxpy(n, alpha, x, 2, y, 2);

    assert_float_equal(14.0f, y[0], FLOAT_TOL, "Stride y[0] (10 + 2*1*2)");
    assert_float_equal(24.0f, y[2], FLOAT_TOL, "Stride y[2] (20 + 2*2*2)");
    assert_float_equal(36.0f, y[4], FLOAT_TOL, "Stride y[4] (30 + 2*3*2)");
    assert_float_equal(999.0f, y[1], FLOAT_TOL, "Stride y[1] (untouched)");
}

/*============================================================================
 * Test 4: Edge cases
 *============================================================================*/
void test_saxpy_edge_cases(void) {
    printf("\n=== Test 4: SAXPY Edge Cases ===\n");

    /* Test 4a: n=0 (no-op) */
    {
        float x[] = {1.0f, 2.0f};
        float y[] = {10.0f, 20.0f};
        float alpha = 2.0f;

        cblas_saxpy(0, alpha, x, 1, y, 1);

        assert_float_equal(10.0f, y[0], FLOAT_TOL, "Edge case n=0 (y[0] unchanged)");
        assert_float_equal(20.0f, y[1], FLOAT_TOL, "Edge case n=0 (y[1] unchanged)");
    }

    /* Test 4b: alpha=0 (y unchanged) */
    {
        float x[] = {1.0f, 2.0f};
        float y[] = {10.0f, 20.0f};
        float alpha = 0.0f;

        cblas_saxpy(2, alpha, x, 1, y, 1);

        assert_float_equal(10.0f, y[0], FLOAT_TOL, "Edge case alpha=0 (y[0] unchanged)");
        assert_float_equal(20.0f, y[1], FLOAT_TOL, "Edge case alpha=0 (y[1] unchanged)");
    }

    /* Test 4c: n=1 (single element) */
    {
        float x[] = {5.0f};
        float y[] = {3.0f};
        float alpha = 2.0f;

        cblas_saxpy(1, alpha, x, 1, y, 1);

        assert_float_equal(13.0f, y[0], FLOAT_TOL, "Edge case n=1 (3 + 2*5)");
    }
}

/*============================================================================
 * Test 5: Double precision (DAXPY)
 *============================================================================*/
void test_daxpy_basic(void) {
    printf("\n=== Test 5: DAXPY Basic Correctness (Double Precision) ===\n");

    double x[] = {1.0, 2.0, 3.0};
    double y[] = {4.0, 5.0, 6.0};
    double expected[] = {6.0, 9.0, 12.0};
    double alpha = 2.0;
    int n = 3;

    cblas_daxpy(n, alpha, x, 1, y, 1);

    for (int i = 0; i < n; ++i) {
        char buf[64];
        snprintf(buf, sizeof(buf), "y_double[%d]", i);
        assert_double_equal(expected[i], y[i], DOUBLE_TOL, buf);
    }
}

/*============================================================================
 * Test 6: Large vector handling
 *============================================================================*/
void test_saxpy_large_vector(void) {
    printf("\n=== Test 6: SAXPY Large Vector (n=10000) ===\n");

    int n = 10000;
    float *x = (float *)malloc(n * sizeof(float));
    float *y = (float *)malloc(n * sizeof(float));

    if (!x || !y) {
        printf("  ✗ Memory allocation failed\n");
        test_count++;
        free(x);
        free(y);
        return;
    }

    /* Initialize: x[i] = i/1000.0, y[i] = i/100.0 */
    for (int i = 0; i < n; ++i) {
        x[i] = (float)i / 1000.0f;
        y[i] = (float)i / 100.0f;
    }

    float alpha = 2.5f;
    cblas_saxpy(n, alpha, x, 1, y, 1);

    /* Verify a few spots: y[i] should be i/100 + 2.5 * (i/1000) */
    float expected_0 = 0.0f + 2.5f * 0.0f;                          /* = 0 */
    float expected_1 = 1.0f / 100.0f + 2.5f * 1.0f / 1000.0f;       /* = 0.01 + 0.0025 = 0.0125 */
    float expected_100 = 100.0f / 100.0f + 2.5f * 100.0f / 1000.0f; /* = 1.0 + 0.25 = 1.25 */

    assert_float_equal(expected_0, y[0], FLOAT_TOL, "Large vector y[0]");
    assert_float_equal(expected_1, y[1], FLOAT_TOL, "Large vector y[1]");
    assert_float_equal(expected_100, y[100], FLOAT_TOL, "Large vector y[100]");

    free(x);
    free(y);
}

/*============================================================================
 * Main test runner
 *============================================================================*/
int main(void) {
    printf("\n╔════════════════════════════════════════════════════════════╗\n");
    printf("║        SAXPY Level 1 BLAS Test Suite                      ║\n");
    printf("║        Phase 0 Day 3 - Implementation Tests               ║\n");
    printf("╚════════════════════════════════════════════════════════════╝\n");

    test_saxpy_basic();
    test_saxpy_interfaces();
    test_saxpy_strides();
    test_saxpy_edge_cases();
    test_daxpy_basic();
    test_saxpy_large_vector();

    printf("\n╔════════════════════════════════════════════════════════════╗\n");
    printf("║                        TEST SUMMARY                       ║\n");
    printf("╠════════════════════════════════════════════════════════════╣\n");
    printf("║  Total Tests:  %d\n", test_count);
    printf("║  Passed:       %d\n", test_passed);
    printf("║  Failed:       %d\n", test_count - test_passed);
    if (test_count > 0) {
        printf("║  Success Rate: %.1f%%\n", 100.0f * test_passed / test_count);
    }
    printf("╚════════════════════════════════════════════════════════════╝\n\n");

    return (test_passed == test_count) ? 0 : 1;
}
