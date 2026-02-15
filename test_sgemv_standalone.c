/**
 * @file run_sgemv_test.c
 * @brief Standalone test runner for SGEMV with Fortran wrapper
 * Simple test to verify sgemv_ (Fortran wrapper) works correctly
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define TOLERANCE 1e-5f

/* Forward declarations - Fortran wrappers */
extern void sgemv_(char *trans, int *m, int *n, float *alpha, float *a, int *lda,
                   float *x, int *incx, float *beta, float *y, int *incy);

/* Test utilities */
int test_count = 0;
int passed_count = 0;

void assert_float_equal(const char *name, float expected, float actual, float tolerance)
{
    test_count++;
    if (fabsf(expected - actual) <= tolerance) {
        passed_count++;
        printf("  ✅ %s: %.6f == %.6f\n", name, expected, actual);
    } else {
        printf("  ❌ %s: expected %.6f, got %.6f (diff=%.6e)\n", 
               name, expected, actual, fabsf(expected - actual));
    }
}

int main(void)
{
    printf("\n");
    printf("================================================================================\n");
    printf("SGEMV Fortran Wrapper Test Suite\n");
    printf("================================================================================\n\n");

    /*
     * Test 1: Simple no-transpose case
     * A = [1.0  2.0]    x = [1.0]    alpha = 1.0, beta = 0.0
     *     [3.0  4.0]        [2.0]
     *     [5.0  6.0]
     *
     * y = alpha * A * x + beta * y
     *   = 1.0 * [1.0*1.0 + 2.0*2.0]  + 0.0 * [0]
     *           [3.0*1.0 + 4.0*2.0]           [0]
     *           [5.0*1.0 + 6.0*2.0]           [0]
     *   = [5.0]
     *     [11.0]
     *     [17.0]
     */
    printf("Test 1: SGEMV - No Transpose (y := A*x)\n");
    printf("-----------------------------------------\n");
    {
        int m = 3, n = 2;
        float a[] = { 1.0f, 3.0f, 5.0f,  /* column 1 (column-major) */
                      2.0f, 4.0f, 6.0f }; /* column 2 */
        float x[] = { 1.0f, 2.0f };
        float y[] = { 0.0f, 0.0f, 0.0f };
        float alpha = 1.0f, beta = 0.0f;
        int lda = 3, incx = 1, incy = 1;
        char trans = 'N';

        sgemv_(&trans, &m, &n, &alpha, a, &lda, x, &incx, &beta, y, &incy);

        printf("  y[0] (expected 5.0): %.6f\n", y[0]);
        printf("  y[1] (expected 11.0): %.6f\n", y[1]);
        printf("  y[2] (expected 17.0): %.6f\n", y[2]);

        assert_float_equal("y[0]", 5.0f, y[0], TOLERANCE);
        assert_float_equal("y[1]", 11.0f, y[1], TOLERANCE);
        assert_float_equal("y[2]", 17.0f, y[2], TOLERANCE);
    }
    printf("\n");

    /*
     * Test 2: Transpose case
     * A^T = [1.0  3.0  5.0]    x = [1.0]    alpha = 1.0, beta = 0.0
     *       [2.0  4.0  6.0]        [2.0]
     *                              [3.0]
     *
     * y = alpha * A^T * x + beta * y
     *   = 1.0 * [1.0*1.0 + 3.0*2.0 + 5.0*3.0]  + 0.0 * [0]
     *           [2.0*1.0 + 4.0*2.0 + 6.0*3.0]           [0]
     *   = [22.0]
     *     [28.0]
     */
    printf("Test 2: SGEMV - Transpose (y := A^T*x)\n");
    printf("----------------------------------------\n");
    {
        int m = 3, n = 2;
        float a[] = { 1.0f, 3.0f, 5.0f,  /* column 1 (column-major) */
                      2.0f, 4.0f, 6.0f }; /* column 2 */
        float x[] = { 1.0f, 2.0f, 3.0f };
        float y[] = { 0.0f, 0.0f };
        float alpha = 1.0f, beta = 0.0f;
        int lda = 3, incx = 1, incy = 1;
        char trans = 'T';

        sgemv_(&trans, &m, &n, &alpha, a, &lda, x, &incx, &beta, y, &incy);

        printf("  y[0] (expected 22.0): %.6f\n", y[0]);
        printf("  y[1] (expected 28.0): %.6f\n", y[1]);

        assert_float_equal("y[0]", 22.0f, y[0], TOLERANCE);
        assert_float_equal("y[1]", 28.0f, y[1], TOLERANCE);
    }
    printf("\n");

    /*
     * Test 3: With beta scaling (accumulation)
     * A = [1.0  2.0]    x = [1.0]    y_in = [2.0]  alpha = 0.5, beta = 2.0
     *     [3.0  4.0]        [2.0]           [4.0]
     *     [5.0  6.0]                        [6.0]
     *
     * y = alpha * A * x + beta * y_in
     *   = 0.5 * [5.0]  + 2.0 * [2.0]
     *           [11.0]         [4.0]
     *           [17.0]         [6.0]
     *   = [2.5]  + [4.0]   = [6.5]
     *     [5.5]    [8.0]     [13.5]
     *     [8.5]    [12.0]    [20.5]
     */
    printf("Test 3: SGEMV - With Accumulation (y := 0.5*A*x + 2.0*y)\n");
    printf("----------------------------------------------------------\n");
    {
        int m = 3, n = 2;
        float a[] = { 1.0f, 3.0f, 5.0f,  /* column 1 */
                      2.0f, 4.0f, 6.0f }; /* column 2 */
        float x[] = { 1.0f, 2.0f };
        float y[] = { 2.0f, 4.0f, 6.0f };
        float alpha = 0.5f, beta = 2.0f;
        int lda = 3, incx = 1, incy = 1;
        char trans = 'N';

        sgemv_(&trans, &m, &n, &alpha, a, &lda, x, &incx, &beta, y, &incy);

        printf("  y[0] (expected 6.5): %.6f\n", y[0]);
        printf("  y[1] (expected 13.5): %.6f\n", y[1]);
        printf("  y[2] (expected 20.5): %.6f\n", y[2]);

        assert_float_equal("y[0]", 6.5f, y[0], TOLERANCE);
        assert_float_equal("y[1]", 13.5f, y[1], TOLERANCE);
        assert_float_equal("y[2]", 20.5f, y[2], TOLERANCE);
    }
    printf("\n");

    /* Summary */
    printf("================================================================================\n");
    printf("TEST SUMMARY\n");
    printf("================================================================================\n");
    printf("Total Tests:  %d\n", test_count);
    printf("Passed:       %d ✅\n", passed_count);
    printf("Failed:       %d ❌\n", test_count - passed_count);
    if (test_count > 0) {
        printf("Success Rate: %.1f%%\n", (float)passed_count / test_count * 100.0f);
    }
    printf("================================================================================\n\n");

    if (passed_count == test_count && test_count > 0) {
        printf("✅ ALL TESTS PASSED - SGEMV Fortran wrapper is working correctly!\n\n");
        return 0;
    } else {
        printf("❌ SOME TESTS FAILED - Please review the results above.\n\n");
        return 1;
    }
}
