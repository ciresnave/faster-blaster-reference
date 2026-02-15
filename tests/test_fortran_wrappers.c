#include "blas_reference.h"
#include <math.h>
#include <stdio.h>
#include <string.h>


/**
 * Test: Verify Fortran ABI Wrapper Functions
 *
 * This test demonstrates that the faster-blaster-reference library
 * provides working Fortran ABI wrapper functions that can be called
 * using the Fortran calling convention (pass-by-pointer).
 *
 * Build: cmake .. -G Ninja -DCMAKE_BUILD_TYPE=Release && ninja test_fortran_wrappers
 * Run: ./test_fortran_wrappers
 */

// Forward declarations of Fortran-style wrapper functions
void saxpy_(const int *n, const float *alpha, const float *x, const int *incx, float *y, const int *incy);
void scopy_(const int *n_ptr, const float *x, const int *incx_ptr, float *y, const int *incy_ptr);
void scnrm2_(float *result, const int *n, const float *x, const int *incx);
void srotg_(float *a, float *b, float *c, float *s);
float sasum_(const int *n, const float *x, const int *incx);

// Complex types
typedef float _Complex float_complex;
void caxpy_(const int *n, const float_complex *alpha, const float_complex *x, const int *incx, float_complex *y,
            const int *incy);
void ccopy_(const int *n_ptr, const float_complex *x, const int *incx_ptr, float_complex *y, const int *incy_ptr);

// Double precision
void daxpy_(const int *n, const double *alpha, const double *x, const int *incx, double *y, const int *incy);
double dscnrm2_(const int *n, const double *x, const int *incx);

#define TOLERANCE 1e-6f
#define TOLERANCE_D 1e-15

int test_count = 0;
int passed_count = 0;

void assert_float_equal(const char *test_name, float expected, float actual, float tolerance) {
    test_count++;
    if (fabsf(expected - actual) <= tolerance) {
        printf("✅ PASS: %s (expected=%.6f, actual=%.6f)\n", test_name, expected, actual);
        passed_count++;
    } else {
        printf("❌ FAIL: %s (expected=%.6f, actual=%.6f, diff=%.6e)\n", test_name, expected, actual,
               fabsf(expected - actual));
    }
}

void assert_double_equal(const char *test_name, double expected, double actual, double tolerance) {
    test_count++;
    if (fabs(expected - actual) <= tolerance) {
        printf("✅ PASS: %s (expected=%.15f, actual=%.15f)\n", test_name, expected, actual);
        passed_count++;
    } else {
        printf("❌ FAIL: %s (expected=%.15f, actual=%.15f, diff=%.6e)\n", test_name, expected, actual,
               fabs(expected - actual));
    }
}

int main(void) {
    printf("================================================================================\n");
    printf("TEST: Fortran ABI Wrapper Functions in faster-blaster-reference\n");
    printf("================================================================================\n\n");

    // Test 1: SAXPY via Fortran wrapper (single precision)
    printf("Test Group 1: SAXPY (Single Precision)\n");
    printf("-----------------------------------------\n");
    {
        int n = 5;
        float alpha = 2.0f;
        float x[5] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f};
        float y[5] = {1.0f, 1.0f, 1.0f, 1.0f, 1.0f};
        int incx = 1, incy = 1;

        // Call using Fortran convention (pass-by-pointer)
        saxpy_(&n, &alpha, x, &incx, y, &incy);

        // y should be: [1+2*1=3, 1+2*2=5, 1+2*3=7, 1+2*4=9, 1+2*5=11]
        assert_float_equal("saxpy_ result[0]", 3.0f, y[0], TOLERANCE);
        assert_float_equal("saxpy_ result[2]", 7.0f, y[2], TOLERANCE);
        assert_float_equal("saxpy_ result[4]", 11.0f, y[4], TOLERANCE);
    }
    printf("\n");

    // Test 2: SCOPY via Fortran wrapper (single precision)
    printf("Test Group 2: SCOPY (Single Precision)\n");
    printf("----------------------------------------\n");
    {
        int n = 4;
        float x[4] = {1.5f, 2.5f, 3.5f, 4.5f};
        float y[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        int incx = 1, incy = 1;

        // Call using Fortran convention
        scopy_(&n, x, &incx, y, &incy);

        assert_float_equal("scopy_ result[0]", 1.5f, y[0], TOLERANCE);
        assert_float_equal("scopy_ result[1]", 2.5f, y[1], TOLERANCE);
        assert_float_equal("scopy_ result[3]", 4.5f, y[3], TOLERANCE);
    }
    printf("\n");

    // Test 3: SCNRM2 via Fortran wrapper (single precision)
    printf("Test Group 3: SCNRM2 (Single Precision)\n");
    printf("----------------------------------------\n");
    {
        int n = 3;
        float x[3] = {3.0f, 4.0f, 0.0f}; // ||x|| = sqrt(9+16+0) = 5
        int incx = 1;
        float result = 0.0f;

        // Call using Fortran convention
        scnrm2_(&result, &n, x, &incx);

        assert_float_equal("scnrm2_ norm([3,4,0])", 5.0f, result, TOLERANCE);
    }
    printf("\n");

    // Test 4: SROTG via Fortran wrapper (Givens rotation)
    printf("Test Group 4: SROTG (Givens Rotation)\n");
    printf("---------------------------------------\n");
    {
        float a = 3.0f, b = 4.0f;
        float c = 0.0f, s = 0.0f;

        // Call using Fortran convention
        srotg_(&a, &b, &c, &s);

        // SROTG computes: atan2(b, a) = atan2(4, 3)
        // c = cos(theta), s = sin(theta)
        // For 3-4-5 triangle: c = 3/5 = 0.6, s = 4/5 = 0.8
        // r (returned in 'a') = 5.0
        assert_float_equal("srotg_ r", 5.0f, a, TOLERANCE);
        assert_float_equal("srotg_ c", 0.6f, c, TOLERANCE);
        assert_float_equal("srotg_ s", 0.8f, s, TOLERANCE);
    }
    printf("\n");

    // Test 5: SASUM via Fortran wrapper (sum of absolute values)
    printf("Test Group 5: SASUM (Sum of Absolute Values)\n");
    printf("---------------------------------------------\n");
    {
        int n = 5;
        float x[5] = {1.0f, -2.0f, 3.0f, -4.0f, 5.0f};
        int incx = 1;

        // Call using Fortran convention
        float result = sasum_(&n, x, &incx);

        // ||x||₁ = 1 + 2 + 3 + 4 + 5 = 15
        assert_float_equal("sasum_ sum", 15.0f, result, TOLERANCE);
    }
    printf("\n");

    // Test 6: DAXPY via Fortran wrapper (double precision)
    printf("Test Group 6: DAXPY (Double Precision)\n");
    printf("---------------------------------------\n");
    {
        int n = 3;
        double alpha = 3.5;
        double x[3] = {1.0, 2.0, 3.0};
        double y[3] = {0.5, 0.5, 0.5};
        int incx = 1, incy = 1;

        // Call using Fortran convention
        daxpy_(&n, &alpha, x, &incx, y, &incy);

        // y should be: [0.5+3.5*1=4.0, 0.5+3.5*2=7.5, 0.5+3.5*3=11.0]
        assert_double_equal("daxpy_ result[0]", 4.0, y[0], TOLERANCE_D);
        assert_double_equal("daxpy_ result[1]", 7.5, y[1], TOLERANCE_D);
        assert_double_equal("daxpy_ result[2]", 11.0, y[2], TOLERANCE_D);
    }
    printf("\n");

    // Test 7: DSCNRM2 via Fortran wrapper (double precision norm)
    printf("Test Group 7: DSCNRM2 (Double Precision Norm)\n");
    printf("----------------------------------------------\n");
    {
        int n = 2;
        double x[2] = {5.0, 12.0}; // ||x|| = sqrt(25+144) = 13
        int incx = 1;

        // Call using Fortran convention
        double result = dscnrm2_(&n, x, &incx);

        assert_double_equal("dscnrm2_ norm([5,12])", 13.0, result, TOLERANCE_D);
    }
    printf("\n");

    // Test 8: CAXPY via Fortran wrapper (complex single precision)
    printf("Test Group 8: CAXPY (Complex Single Precision)\n");
    printf("-----------------------------------------------\n");
    {
        int n = 2;
        float_complex alpha = 1.0f + 1.0f * I;                   // α = 1+i
        float_complex x[2] = {1.0f + 0.0f * I, 0.0f + 1.0f * I}; // x = [1, i]
        float_complex y[2] = {0.0f, 0.0f};
        int incx = 1, incy = 1;

        // Call using Fortran convention
        caxpy_(&n, &alpha, x, &incx, y, &incy);

        // y = (1+i)*[1, i] = [1+i, i*(1+i)] = [1+i, i-1] = [1+i, -1+i]
        assert_float_equal("caxpy_ result[0] real", 1.0f, crealf(y[0]), TOLERANCE);
        assert_float_equal("caxpy_ result[0] imag", 1.0f, cimagf(y[0]), TOLERANCE);
        assert_float_equal("caxpy_ result[1] real", -1.0f, crealf(y[1]), TOLERANCE);
        assert_float_equal("caxpy_ result[1] imag", 1.0f, cimagf(y[1]), TOLERANCE);
    }
    printf("\n");

    // Test 9: CCOPY via Fortran wrapper (complex single precision copy)
    printf("Test Group 9: CCOPY (Complex Single Precision Copy)\n");
    printf("----------------------------------------------------\n");
    {
        int n = 2;
        float_complex x[2] = {1.0f + 2.0f * I, 3.0f - 4.0f * I};
        float_complex y[2] = {0.0f, 0.0f};
        int incx = 1, incy = 1;

        // Call using Fortran convention
        ccopy_(&n, x, &incx, y, &incy);

        assert_float_equal("ccopy_ result[0] real", 1.0f, crealf(y[0]), TOLERANCE);
        assert_float_equal("ccopy_ result[0] imag", 2.0f, cimagf(y[0]), TOLERANCE);
        assert_float_equal("ccopy_ result[1] real", 3.0f, crealf(y[1]), TOLERANCE);
        assert_float_equal("ccopy_ result[1] imag", -4.0f, cimagf(y[1]), TOLERANCE);
    }
    printf("\n");

    // Summary
    printf("================================================================================\n");
    printf("TEST SUMMARY\n");
    printf("================================================================================\n");
    printf("Total Tests:  %d\n", test_count);
    printf("Passed:       %d ✅\n", passed_count);
    printf("Failed:       %d ❌\n", test_count - passed_count);
    printf("Success Rate: %.1f%%\n", (float)passed_count / test_count * 100.0f);
    printf("================================================================================\n\n");

    if (passed_count == test_count) {
        printf("✅ ALL TESTS PASSED - Fortran ABI wrappers are working correctly!\n\n");
        return 0;
    } else {
        printf("❌ SOME TESTS FAILED - Please review the results above.\n\n");
        return 1;
    }
}
