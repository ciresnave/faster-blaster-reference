#include "complex_math_builtins.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* Forward declarations - CBLAS API (single int layout param, ignored) */
extern float  cblas_slange(int layout, char norm, int m, int n, const float *A, int lda);
extern double cblas_dlange(int layout, char norm, int m, int n, const double *A, int lda);
extern float  cblas_clange(int layout, char norm, int m, int n, const float _Complex *A, int lda);
extern double cblas_zlange(int layout, char norm, int m, int n, const double _Complex *A, int lda);

/* Test counters */
static int total_tests = 0;
static int passed_tests = 0;
static int failed_tests = 0;

static int float_equal(float a, float b, float tol) {
    if (a == b) return 1;
    float diff = fabsf(a - b);
    float maxabs = fmaxf(fabsf(a), fabsf(b));
    return diff <= tol * (1.0f + maxabs);
}

static int double_equal(double a, double b, double tol) {
    if (a == b) return 1;
    double diff = fabs(a - b);
    double maxabs = fmax(fabs(a), fabs(b));
    return diff <= tol * (1.0 + maxabs);
}

/* ========== SLANGE Tests ========== */

static void test_slange_max_norm(void) {
    printf("  Test: SLANGE Max Norm... ");
    total_tests++;
    float A[] = {1.0f, 2.0f, 3.0f, 4.0f};
    float result = cblas_slange(0, 'M', 2, 2, A, 2);
    float expected = 4.0f;
    if (float_equal(result, expected, 1e-5f)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.6f, expected %.6f)\n", result, expected); failed_tests++; }
}

static void test_slange_frobenius_norm(void) {
    printf("  Test: SLANGE Frobenius Norm... ");
    total_tests++;
    float A[] = {1.0f, 2.0f, 3.0f, 4.0f};
    float result = cblas_slange(0, 'F', 2, 2, A, 2);
    float expected = sqrtf(30.0f);
    if (float_equal(result, expected, 1e-5f)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.6f, expected %.6f)\n", result, expected); failed_tests++; }
}

static void test_slange_one_norm(void) {
    printf("  Test: SLANGE One Norm... ");
    total_tests++;
    float A[] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f};
    float result = cblas_slange(0, 'O', 2, 3, A, 2);
    float expected = 11.0f;
    if (float_equal(result, expected, 1e-5f)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.6f, expected %.6f)\n", result, expected); failed_tests++; }
}

static void test_slange_inf_norm(void) {
    printf("  Test: SLANGE Infinity Norm... ");
    total_tests++;
    float A[] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f};
    float result = cblas_slange(0, 'I', 3, 2, A, 2);
    float expected = 8.0f;
    if (float_equal(result, expected, 1e-5f)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.6f, expected %.6f)\n", result, expected); failed_tests++; }
}

/* ========== DLANGE Tests ========== */

static void test_dlange_max_norm(void) {
    printf("  Test: DLANGE Max Norm... ");
    total_tests++;
    double A[] = {1.0, 2.0, 3.0, 4.0};
    double result = cblas_dlange(0, 'M', 2, 2, A, 2);
    double expected = 4.0;
    if (double_equal(result, expected, 1e-10)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.10f, expected %.10f)\n", result, expected); failed_tests++; }
}

static void test_dlange_frobenius_norm(void) {
    printf("  Test: DLANGE Frobenius Norm... ");
    total_tests++;
    double A[] = {1.0, 2.0, 3.0, 4.0};
    double result = cblas_dlange(0, 'F', 2, 2, A, 2);
    double expected = sqrt(30.0);
    if (double_equal(result, expected, 1e-10)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.10f, expected %.10f)\n", result, expected); failed_tests++; }
}

static void test_dlange_one_norm(void) {
    printf("  Test: DLANGE One Norm... ");
    total_tests++;
    double A[] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    double result = cblas_dlange(0, 'O', 2, 3, A, 2);
    double expected = 11.0;
    if (double_equal(result, expected, 1e-10)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.10f, expected %.10f)\n", result, expected); failed_tests++; }
}

static void test_dlange_inf_norm(void) {
    printf("  Test: DLANGE Infinity Norm... ");
    total_tests++;
    double A[] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    double result = cblas_dlange(0, 'I', 3, 2, A, 2);
    double expected = 8.0;
    if (double_equal(result, expected, 1e-10)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.10f, expected %.10f)\n", result, expected); failed_tests++; }
}

/* ========== CLANGE Tests ========== */

static void test_clange_max_norm(void) {
    printf("  Test: CLANGE Max Norm... ");
    total_tests++;
    float _Complex A[] = {1.0f + 1.0fi, 2.0f + 0.0fi, 0.0f + 3.0fi, 2.0f + 1.0fi};
    float result = cblas_clange(0, 'M', 2, 2, A, 2);
    float expected = 3.0f;
    if (float_equal(result, expected, 1e-5f)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.6f, expected %.6f)\n", result, expected); failed_tests++; }
}

static void test_clange_frobenius_norm(void) {
    printf("  Test: CLANGE Frobenius Norm... ");
    total_tests++;
    float _Complex A[] = {1.0f + 1.0fi, 2.0f + 0.0fi, 0.0f + 3.0fi, 2.0f + 1.0fi};
    float result = cblas_clange(0, 'F', 2, 2, A, 2);
    float expected = sqrtf(20.0f);
    if (float_equal(result, expected, 1e-5f)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.6f, expected %.6f)\n", result, expected); failed_tests++; }
}

static void test_clange_one_norm(void) {
    printf("  Test: CLANGE One Norm... ");
    total_tests++;
    float _Complex A[] = {1.0f + 1.0fi, 2.0f + 0.0fi, 0.0f + 3.0fi, 2.0f + 1.0fi, 1.0f, 1.0f};
    float result = cblas_clange(0, 'O', 2, 3, A, 2);
    float expected = 3.0f + sqrtf(5.0f);
    if (float_equal(result, expected, 1e-4f)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.6f, expected %.6f)\n", result, expected); failed_tests++; }
}

static void test_clange_inf_norm(void) {
    printf("  Test: CLANGE Infinity Norm... ");
    total_tests++;
    float _Complex A[] = {1.0f + 1.0fi, 2.0f + 0.0fi, 0.0f + 3.0fi, 2.0f + 1.0fi};
    float result = cblas_clange(0, 'I', 2, 2, A, 2);
    float expected = sqrtf(2.0f) + 3.0f;
    if (float_equal(result, expected, 1e-4f)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.6f, expected %.6f)\n", result, expected); failed_tests++; }
}

/* ========== ZLANGE Tests ========== */

static void test_zlange_max_norm(void) {
    printf("  Test: ZLANGE Max Norm... ");
    total_tests++;
    double _Complex A[] = {1.0 + 1.0i, 2.0 + 0.0i, 0.0 + 3.0i, 2.0 + 1.0i};
    double result = cblas_zlange(0, 'M', 2, 2, A, 2);
    double expected = 3.0;
    if (double_equal(result, expected, 1e-10)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.10f, expected %.10f)\n", result, expected); failed_tests++; }
}

static void test_zlange_frobenius_norm(void) {
    printf("  Test: ZLANGE Frobenius Norm... ");
    total_tests++;
    double _Complex A[] = {1.0 + 1.0i, 2.0 + 0.0i, 0.0 + 3.0i, 2.0 + 1.0i};
    double result = cblas_zlange(0, 'F', 2, 2, A, 2);
    double expected = sqrt(20.0);
    if (double_equal(result, expected, 1e-10)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.10f, expected %.10f)\n", result, expected); failed_tests++; }
}

static void test_zlange_one_norm(void) {
    printf("  Test: ZLANGE One Norm... ");
    total_tests++;
    double _Complex A[] = {1.0 + 1.0i, 2.0 + 0.0i, 0.0 + 3.0i, 2.0 + 1.0i, 1.0, 1.0};
    double result = cblas_zlange(0, 'O', 2, 3, A, 2);
    double expected = 3.0 + sqrt(5.0);
    if (double_equal(result, expected, 1e-10)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.10f, expected %.10f)\n", result, expected); failed_tests++; }
}

static void test_zlange_inf_norm(void) {
    printf("  Test: ZLANGE Infinity Norm... ");
    total_tests++;
    double _Complex A[] = {1.0 + 1.0i, 2.0 + 0.0i, 0.0 + 3.0i, 2.0 + 1.0i};
    double result = cblas_zlange(0, 'I', 2, 2, A, 2);
    double expected = sqrt(2.0) + 3.0;
    if (double_equal(result, expected, 1e-10)) { printf("PASSED\n"); passed_tests++; }
    else { printf("FAILED (got %.10f, expected %.10f)\n", result, expected); failed_tests++; }
}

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
