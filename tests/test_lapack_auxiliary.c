#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>


/* Forward declarations of the LAPACK auxiliary functions */
extern float slange_ref(char norm, int m, int n, const float *A, int lda);
extern double dlange_ref(char norm, int m, int n, const double *A, int lda);
extern float clange_ref(char norm, int m, int n, const float _Complex *A, int lda);
extern double zlange_ref(char norm, int m, int n, const double _Complex *A, int lda);

/* Test counters */
static int total_tests = 0;
static int passed_tests = 0;
static int failed_tests = 0;

/* Helper function to compare floats */
static int float_equal(float a, float b, float tol) {
    if (a == b)
        return 1;
    float diff = fabsf(a - b);
    float maxabs = fmaxf(fabsf(a), fabsf(b));
    return diff <= tol * (1.0f + maxabs);
}

/* Helper function to compare doubles */
static int double_equal(double a, double b, double tol) {
    if (a == b)
        return 1;
    double diff = fabs(a - b);
    double maxabs = fmax(fabs(a), fabs(b));
    return diff <= tol * (1.0 + maxabs);
}

/* ========== SLANGE Tests ========== */

static void test_slange_max_norm(void) {
    printf("  Test: SLANGE Max Norm... ");
    total_tests++;

    /* Simple 2x2 matrix */
    float A[] = {1.0f, 2.0f, 3.0f, 4.0f};
    float result = slange_ref('M', 2, 2, A, 2);
    float expected = 4.0f; /* Max element is 4.0 */

    if (float_equal(result, expected, 1e-5f)) {
        printf("✓ PASSED\n");
        passed_tests++;
    } else {
        printf("✗ FAILED (got %.6f, expected %.6f)\n", result, expected);
        failed_tests++;
    }
}

static void test_slange_frobenius_norm(void) {
    printf("  Test: SLANGE Frobenius Norm... ");
    total_tests++;

    /* Simple 2x2 matrix: sqrt(1^2 + 2^2 + 3^2 + 4^2) = sqrt(30) */
    float A[] = {1.0f, 2.0f, 3.0f, 4.0f};
    float result = slange_ref('F', 2, 2, A, 2);
    float expected = sqrtf(30.0f);

    if (float_equal(result, expected, 1e-5f)) {
        printf("✓ PASSED\n");
        passed_tests++;
    } else {
        printf("✗ FAILED (got %.6f, expected %.6f)\n", result, expected);
        failed_tests++;
    }
}

static void test_slange_one_norm(void) {
    printf("  Test: SLANGE One Norm... ");
    total_tests++;

    /* 2x3 matrix: max column sum */
    float A[] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f};
    float result = slange_ref('O', 2, 3, A, 2);
    /* Columns: [1,2]=3, [3,4]=7, [5,6]=11 -> max = 11 */
    float expected = 11.0f;

    if (float_equal(result, expected, 1e-5f)) {
        printf("✓ PASSED\n");
        passed_tests++;
    } else {
        printf("✗ FAILED (got %.6f, expected %.6f)\n", result, expected);
        failed_tests++;
    }
}

static void test_slange_inf_norm(void) {
    printf("  Test: SLANGE Infinity Norm... ");
    total_tests++;

    /* 3x2 matrix: max row sum */
    float A[] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f};
    float result = slange_ref('I', 3, 2, A, 2);
    /* With column-major lda=2: data[0 + 0*2]=1, data[1 + 0*2]=2, data[2 + 0*2]=3,
     * data[0 + 1*2]=3, data[1 + 1*2]=4, data[2 + 1*2]=5
     * Matrix: row 0: 1+3=4, row 1: 2+4=6, row 2: 3+5=8 -> max = 8 */
    float expected = 8.0f;

    if (float_equal(result, expected, 1e-5f)) {
        printf("✓ PASSED\n");
        passed_tests++;
    } else {
        printf("✗ FAILED (got %.6f, expected %.6f)\n", result, expected);
        failed_tests++;
    }
}

/* ========== DLANGE Tests ========== */

static void test_dlange_max_norm(void) {
    printf("  Test: DLANGE Max Norm... ");
    total_tests++;

    double A[] = {1.0, 2.0, 3.0, 4.0};
    double result = dlange_ref('M', 2, 2, A, 2);
    double expected = 4.0;

    if (double_equal(result, expected, 1e-10)) {
        printf("✓ PASSED\n");
        passed_tests++;
    } else {
        printf("✗ FAILED (got %.10f, expected %.10f)\n", result, expected);
        failed_tests++;
    }
}

static void test_dlange_frobenius_norm(void) {
    printf("  Test: DLANGE Frobenius Norm... ");
    total_tests++;

    double A[] = {1.0, 2.0, 3.0, 4.0};
    double result = dlange_ref('F', 2, 2, A, 2);
    double expected = sqrt(30.0);

    if (double_equal(result, expected, 1e-10)) {
        printf("✓ PASSED\n");
        passed_tests++;
    } else {
        printf("✗ FAILED (got %.10f, expected %.10f)\n", result, expected);
        failed_tests++;
    }
}

static void test_dlange_one_norm(void) {
    printf("  Test: DLANGE One Norm... ");
    total_tests++;

    double A[] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    double result = dlange_ref('O', 2, 3, A, 2);
    double expected = 11.0;

    if (double_equal(result, expected, 1e-10)) {
        printf("✓ PASSED\n");
        passed_tests++;
    } else {
        printf("✗ FAILED (got %.10f, expected %.10f)\n", result, expected);
        failed_tests++;
    }
}

static void test_dlange_inf_norm(void) {
    printf("  Test: DLANGE Infinity Norm... ");
    total_tests++;

    double A[] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    double result = dlange_ref('I', 3, 2, A, 2);
    /* With column-major lda=2: row 0: 1+3=4, row 1: 2+4=6, row 2: 3+5=8 -> max = 8 */
    double expected = 8.0;

    if (double_equal(result, expected, 1e-10)) {
        printf("✓ PASSED\n");
        passed_tests++;
    } else {
        printf("✗ FAILED (got %.10f, expected %.10f)\n", result, expected);
        failed_tests++;
    }
}

/* ========== CLANGE Tests ========== */

static void test_clange_max_norm(void) {
    printf("  Test: CLANGE Max Norm... ");
    total_tests++;

    /* Complex matrix: 1+i, 2+0i, 0+3i, 2+1i */
    float _Complex A[] = {1.0f + 1.0fi, 2.0f + 0.0fi, 0.0f + 3.0fi, 2.0f + 1.0fi};
    float result = clange_ref('M', 2, 2, A, 2);
    /* Magnitudes: sqrt(2), 2, 3, sqrt(5) -> max is 3 */
    float expected = 3.0f;

    if (float_equal(result, expected, 1e-5f)) {
        printf("✓ PASSED\n");
        passed_tests++;
    } else {
        printf("✗ FAILED (got %.6f, expected %.6f)\n", result, expected);
        failed_tests++;
    }
}

static void test_clange_frobenius_norm(void) {
    printf("  Test: CLANGE Frobenius Norm... ");
    total_tests++;

    /* Magnitudes: sqrt(2), 2, 3, sqrt(5) -> sum of squares = 2 + 4 + 9 + 5 = 20 -> sqrt(20) */
    float _Complex A[] = {1.0f + 1.0fi, 2.0f + 0.0fi, 0.0f + 3.0fi, 2.0f + 1.0fi};
    float result = clange_ref('F', 2, 2, A, 2);
    float expected = sqrtf(20.0f);

    if (float_equal(result, expected, 1e-5f)) {
        printf("✓ PASSED\n");
        passed_tests++;
    } else {
        printf("✗ FAILED (got %.6f, expected %.6f)\n", result, expected);
        failed_tests++;
    }
}

static void test_clange_one_norm(void) {
    printf("  Test: CLANGE One Norm... ");
    total_tests++;

    float _Complex A[] = {1.0f + 1.0fi, 2.0f + 0.0fi, 0.0f + 3.0fi, 2.0f + 1.0fi, 1.0f, 1.0f};
    float result = clange_ref('O', 2, 3, A, 2);
    /* Column sums of |z|: col0: sqrt(2)+2≈3.414, col1: 3+sqrt(5)≈5.236, col2: 1+1=2 -> max ≈ 5.236 */
    float expected = 3.0f + sqrtf(5.0f); /* = 3 + sqrt(5) */

    if (float_equal(result, expected, 1e-4f)) {
        printf("✓ PASSED\n");
        passed_tests++;
    } else {
        printf("✗ FAILED (got %.6f, expected %.6f)\n", result, expected);
        failed_tests++;
    }
}

static void test_clange_inf_norm(void) {
    printf("  Test: CLANGE Infinity Norm... ");
    total_tests++;

    float _Complex A[] = {1.0f + 1.0fi, 2.0f + 0.0fi, 0.0f + 3.0fi, 2.0f + 1.0fi};
    float result = clange_ref('I', 2, 2, A, 2);
    /* Row sums: sqrt(2)+0+3 ≈ 4.414, 2+sqrt(5)+2 ≈ 4.236 -> max ≈ 4.414 */
    float expected = sqrtf(2.0f) + 3.0f;

    if (float_equal(result, expected, 1e-4f)) {
        printf("✓ PASSED\n");
        passed_tests++;
    } else {
        printf("✗ FAILED (got %.6f, expected %.6f)\n", result, expected);
        failed_tests++;
    }
}

/* ========== ZLANGE Tests ========== */

static void test_zlange_max_norm(void) {
    printf("  Test: ZLANGE Max Norm... ");
    total_tests++;

    double _Complex A[] = {1.0 + 1.0i, 2.0 + 0.0i, 0.0 + 3.0i, 2.0 + 1.0i};
    double result = zlange_ref('M', 2, 2, A, 2);
    double expected = 3.0;

    if (double_equal(result, expected, 1e-10)) {
        printf("✓ PASSED\n");
        passed_tests++;
    } else {
        printf("✗ FAILED (got %.10f, expected %.10f)\n", result, expected);
        failed_tests++;
    }
}

static void test_zlange_frobenius_norm(void) {
    printf("  Test: ZLANGE Frobenius Norm... ");
    total_tests++;

    double _Complex A[] = {1.0 + 1.0i, 2.0 + 0.0i, 0.0 + 3.0i, 2.0 + 1.0i};
    double result = zlange_ref('F', 2, 2, A, 2);
    double expected = sqrt(20.0);

    if (double_equal(result, expected, 1e-10)) {
        printf("✓ PASSED\n");
        passed_tests++;
    } else {
        printf("✗ FAILED (got %.10f, expected %.10f)\n", result, expected);
        failed_tests++;
    }
}

static void test_zlange_one_norm(void) {
    printf("  Test: ZLANGE One Norm... ");
    total_tests++;

    double _Complex A[] = {1.0 + 1.0i, 2.0 + 0.0i, 0.0 + 3.0i, 2.0 + 1.0i, 1.0, 1.0};
    double result = zlange_ref('O', 2, 3, A, 2);
    /* Column sums of |z|: col0: sqrt(2)+2≈3.414, col1: 3+sqrt(5)≈5.236, col2: 2 -> max ≈ 5.236 */
    double expected = 3.0 + sqrt(5.0);

    if (double_equal(result, expected, 1e-10)) {
        printf("✓ PASSED\n");
        passed_tests++;
    } else {
        printf("✗ FAILED (got %.10f, expected %.10f)\n", result, expected);
        failed_tests++;
    }
}

static void test_zlange_inf_norm(void) {
    printf("  Test: ZLANGE Infinity Norm... ");
    total_tests++;

    double _Complex A[] = {1.0 + 1.0i, 2.0 + 0.0i, 0.0 + 3.0i, 2.0 + 1.0i};
    double result = zlange_ref('I', 2, 2, A, 2);
    double expected = sqrt(2.0) + 3.0;

    if (double_equal(result, expected, 1e-10)) {
        printf("✓ PASSED\n");
        passed_tests++;
    } else {
        printf("✗ FAILED (got %.10f, expected %.10f)\n", result, expected);
        failed_tests++;
    }
}

/* Main test runner */
int main(void) {
    printf("\n===== LAPACK Auxiliary Function Tests =====\n\n");

    printf("SLANGE Tests (single precision):\n");
    test_slange_max_norm();
    test_slange_frobenius_norm();
    test_slange_one_norm();
    test_slange_inf_norm();

    printf("\nDLANGE Tests (double precision):\n");
    test_dlange_max_norm();
    test_dlange_frobenius_norm();
    test_dlange_one_norm();
    test_dlange_inf_norm();

    printf("\nCLANGE Tests (complex single precision):\n");
    test_clange_max_norm();
    test_clange_frobenius_norm();
    test_clange_one_norm();
    test_clange_inf_norm();

    printf("\nZLANGE Tests (complex double precision):\n");
    test_zlange_max_norm();
    test_zlange_frobenius_norm();
    test_zlange_one_norm();
    test_zlange_inf_norm();

    printf("\n===== Test Summary =====\n");
    printf("Total:  %d\n", total_tests);
    printf("Passed: %d\n", passed_tests);
    printf("Failed: %d\n", failed_tests);
    printf("Success Rate: %.1f%%\n\n", 
           (total_tests > 0) ? (100.0 * passed_tests / total_tests) : 0.0);
    
    return (failed_tests == 0) ? 0 : 1;
}
