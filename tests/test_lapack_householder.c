#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <complex.h>

/* Forward declarations of reference implementations */
void slarfg_ref(int n, float *alpha, float *x, int incx, float *tau);
void dlarfg_ref(int n, double *alpha, double *x, int incx, double *tau);
void clarfg_ref(int n, float _Complex *alpha, float _Complex *x, int incx, float _Complex *tau);
void zlarfg_ref(int n, double _Complex *alpha, double _Complex *x, int incx, double _Complex *tau);

/* Test macros (C23 compatible) */
#define TEST_PASS(fmt, ...) printf("✓ " fmt "\n", __VA_ARGS__)
#define TEST_FAIL(fmt, ...) printf("✗ " fmt "\n", __VA_ARGS__)
#define FLOAT_TOL 1e-6F
#define DOUBLE_TOL 1e-14

/**
 * Helper: Compare floating point values with tolerance
 */
static int float_eq(float a, float b, float tol) {
    float diff = fabsf(a - b);
    float abs_a = fabsf(a);
    float abs_b = fabsf(b);
    float max_abs = (abs_a > abs_b) ? abs_a : abs_b;
    return diff <= tol * (1.0F + max_abs);
}

static int double_eq(double a, double b, double tol) {
    double diff = fabs(a - b);
    double abs_a = fabs(a);
    double abs_b = fabs(b);
    double max_abs = (abs_a > abs_b) ? abs_a : abs_b;
    return diff <= tol * (1.0 + max_abs);
}

/**
 * Helper: Compute Euclidean norm of a float vector
 */
static float snorm2(int n, const float *x, int incx) {
    float sum = 0.0F;
    for (int i = 0; i < n; i++) {
        float xi = x[i * incx];
        sum += xi * xi;
    }
    return sqrtf(sum);
}

/**
 * Helper: Compute Euclidean norm of a double vector
 */
static double dnorm2(int n, const double *x, int incx) {
    double sum = 0.0;
    for (int i = 0; i < n; i++) {
        double xi = x[i * incx];
        sum += xi * xi;
    }
    return sqrt(sum);
}

/**
 * Helper: Compute Euclidean norm of a complex float vector
 */
static float scnorm2(int n, const float _Complex *x, int incx) {
    float sum = 0.0F;
    for (int i = 0; i < n; i++) {
        float _Complex xi = x[i * incx];
        float re = (__real__ xi);
        float im = (__imag__ xi);
        sum += (re * re) + (im * im);
    }
    return sqrtf(sum);
}

/**
 * Helper: Compute Euclidean norm of a complex double vector
 */
static double dznorm2(int n, const double _Complex *x, int incx) {
    double sum = 0.0;
    for (int i = 0; i < n; i++) {
        double _Complex xi = x[i * incx];
        double re = (__real__ xi);
        double im = (__imag__ xi);
        sum += (re * re) + (im * im);
    }
    return sqrt(sum);
}

/* ===== SLARFG Tests (Single Precision) ===== */

void test_slarfg_basic(void) {
    printf("\n=== SLARFG - Single Precision Householder ===\n");
    
    int n = 5;
    float alpha = 3.5F;
    float x[] = {1.0F, 2.0F, 3.0F, 4.0F};
    float x_copy[] = {1.0F, 2.0F, 3.0F, 4.0F};
    float tau = 0.0F;
    
    /* Compute norm of x before */
    float xnorm_before = snorm2(4, x, 1);
    
    /* Call slarfg */
    slarfg_ref(n, &alpha, x, 1, &tau);
    
    /* Check that alpha changed */
    if (!float_eq(alpha, x_copy[0], FLOAT_TOL)) {
        TEST_PASS("SLARFG: alpha updated from %.6f to %.6f (beta computed)", x_copy[0], alpha);
    } else {
        TEST_FAIL("SLARFG: alpha not properly updated");
    }
    
    /* Check that x was normalized */
    float xnorm_after = snorm2(4, x, 1);
    if (xnorm_after < xnorm_before) {
        TEST_PASS("SLARFG: x normalized (norm %.6f -> %.6f)", xnorm_before, xnorm_after);
    } else {
        TEST_FAIL("SLARFG: x not normalized");
    }
    
    /* Check tau is real and nonzero */
    if (tau != 0.0F) {
        TEST_PASS("SLARFG: tau computed (%.10f)", tau);
    } else {
        TEST_FAIL("SLARFG: tau is zero");
    }
}

void test_slarfg_trivial(void) {
    printf("\n--- SLARFG: Trivial case (n=1) ---\n");
    
    int n = 1;
    float alpha = 5.0F;
    float x[1] = {0.0F};  /* Dummy array - not used for n=1 */
    float tau = 99.0F;
    
    slarfg_ref(n, &alpha, x, 1, &tau);
    
    if (float_eq(tau, 0.0F, FLOAT_TOL)) {
        TEST_PASS("SLARFG trivial: tau set to 0 %s", "");
    } else {
        TEST_FAIL("SLARFG trivial: tau not set to 0 %s", "");
    }
}

/* ===== DLARFG Tests (Double Precision) ===== */

void test_dlarfg_basic(void) {
    printf("\n=== DLARFG - Double Precision Householder ===\n");
    
    int n = 5;
    double alpha = 3.5;
    double x[] = {1.0, 2.0, 3.0, 4.0};
    double x_copy[] = {1.0, 2.0, 3.0, 4.0};
    double tau = 0.0;
    
    /* Compute norm of x before */
    double xnorm_before = dnorm2(4, x, 1);
    
    /* Call dlarfg */
    dlarfg_ref(n, &alpha, x, 1, &tau);
    
    /* Check that alpha changed */
    if (!double_eq(alpha, x_copy[0], DOUBLE_TOL)) {
        TEST_PASS("DLARFG: alpha updated from %.10f to %.10f (beta computed)", x_copy[0], alpha);
    } else {
        TEST_FAIL("DLARFG: alpha not properly updated");
    }
    
    /* Check that x was normalized */
    double xnorm_after = dnorm2(4, x, 1);
    if (xnorm_after < xnorm_before) {
        TEST_PASS("DLARFG: x normalized (norm %.10f -> %.10f)", xnorm_before, xnorm_after);
    } else {
        TEST_FAIL("DLARFG: x not normalized");
    }
    
    /* Check tau is nonzero */
    if (fabs(tau) > DOUBLE_TOL) {
        TEST_PASS("DLARFG: tau computed (%.15f) %s", tau, "");
    } else {
        TEST_FAIL("DLARFG: tau is zero %s", "");
    }
}

void test_dlarfg_with_stride(void) {
    printf("\n--- DLARFG: With stride incx=2 ---\n");
    
    int n = 4;
    double alpha = 2.0;
    double x[] = {1.0, 99.0, 2.0, 99.0, 3.0, 99.0};  /* Even indices are data */
    double tau = 0.0;
    int incx = 2;
    
    dlarfg_ref(n, &alpha, x, incx, &tau);
    
    /* Check that data at correct stride was processed */
    if (fabs(tau) > DOUBLE_TOL) {
        TEST_PASS("DLARFG stride: tau computed with incx=%d (tau=%.10f) %s", incx, tau, "");
    } else {
        TEST_FAIL("DLARFG stride: tau is zero %s", "");
    }
}

/* ===== CLARFG Tests (Complex Single Precision) ===== */

void test_clarfg_basic(void) {
    printf("\n=== CLARFG - Complex Single Precision Householder ===\n");
    
    int n = 4;
    float _Complex alpha;
    (__real__ alpha) = 1.0F;
    (__imag__ alpha) = 0.0F;
    
    float _Complex x[3];
    (__real__ x[0]) = 1.0F;  (__imag__ x[0]) = 0.5F;
    (__real__ x[1]) = 0.5F;  (__imag__ x[1]) = 1.0F;
    (__real__ x[2]) = 1.0F;  (__imag__ x[2]) = 1.0F;
    
    float _Complex tau;
    (__real__ tau) = 0.0F;
    (__imag__ tau) = 0.0F;
    
    /* Compute norm before */
    float norm_before = scnorm2(3, x, 1);
    
    clarfg_ref(n, &alpha, x, 1, &tau);
    
    /* Check that alpha changed (should be complex beta) */
    float alpha_re = (__real__ alpha);
    if (!float_eq(alpha_re, 1.0F, FLOAT_TOL)) {
        TEST_PASS("CLARFG: alpha updated (complex beta computed) %s", "");
    } else {
        TEST_FAIL("CLARFG: alpha not properly updated %s", "");
    }
    
    /* Check that x was normalized */
    float norm_after = scnorm2(3, x, 1);
    if (norm_after < norm_before) {
        TEST_PASS("CLARFG: x normalized (norm %.6f -> %.6f) %s", norm_before, norm_after, "");
    } else {
        TEST_FAIL("CLARFG: x not normalized %s", "");
    }
    
    /* Check tau is complex and nonzero */
    float tau_abs = sqrtf(((__real__ tau) * (__real__ tau)) + ((__imag__ tau) * (__imag__ tau)));
    if (tau_abs > FLOAT_TOL) {
        TEST_PASS("CLARFG: tau computed (complex, |tau|=%.10f) %s", tau_abs, "");
    } else {
        TEST_FAIL("CLARFG: tau is zero %s", "");
    }
}

void test_clarfg_trivial(void) {
    printf("\n--- CLARFG: Trivial case (n=1) ---\n");
    
    int n = 1;
    float _Complex alpha;
    (__real__ alpha) = 3.0F;
    (__imag__ alpha) = 2.0F;
    
    float _Complex x[1];
    (__real__ x[0]) = 0.0F;
    (__imag__ x[0]) = 0.0F;
    
    float _Complex tau;
    (__real__ tau) = 5.0F;
    (__imag__ tau) = 5.0F;
    
    clarfg_ref(n, &alpha, x, 1, &tau);
    
    float tau_abs = sqrtf(((__real__ tau) * (__real__ tau)) + ((__imag__ tau) * (__imag__ tau)));
    if (tau_abs < FLOAT_TOL) {
        TEST_PASS("CLARFG trivial: tau set to 0 %s", "");
    } else {
        TEST_FAIL("CLARFG trivial: tau not set to 0 %s", "");
    }
}

/* ===== ZLARFG Tests (Complex Double Precision) ===== */

void test_zlarfg_basic(void) {
    printf("\n=== ZLARFG - Complex Double Precision Householder ===\n");
    
    int n = 4;
    double _Complex alpha;
    (__real__ alpha) = 1.0;
    (__imag__ alpha) = 0.0;
    
    double _Complex x[3];
    (__real__ x[0]) = 1.0;  (__imag__ x[0]) = 0.5;
    (__real__ x[1]) = 0.5;  (__imag__ x[1]) = 1.0;
    (__real__ x[2]) = 1.0;  (__imag__ x[2]) = 1.0;
    
    double _Complex tau;
    (__real__ tau) = 0.0;
    (__imag__ tau) = 0.0;
    
    /* Compute norm before */
    double norm_before = dznorm2(3, x, 1);
    
    zlarfg_ref(n, &alpha, x, 1, &tau);
    
    /* Check that alpha changed */
    double alpha_re = (__real__ alpha);
    if (!double_eq(alpha_re, 1.0, DOUBLE_TOL)) {
        TEST_PASS("ZLARFG: alpha updated (complex beta computed) %s", "");
    } else {
        TEST_FAIL("ZLARFG: alpha not properly updated %s", "");
    }
    
    /* Check that x was normalized */
    double norm_after = dznorm2(3, x, 1);
    if (norm_after < norm_before) {
        TEST_PASS("ZLARFG: x normalized (norm %.15f -> %.15f) %s", norm_before, norm_after, "");
    } else {
        TEST_FAIL("ZLARFG: x not normalized %s", "");
    }
    
    /* Check tau is complex and nonzero */
    double tau_abs = sqrt(((__real__ tau) * (__real__ tau)) + ((__imag__ tau) * (__imag__ tau)));
    if (tau_abs > DOUBLE_TOL) {
        TEST_PASS("ZLARFG: tau computed (complex, |tau|=%.15f) %s", tau_abs, "");
    } else {
        TEST_FAIL("ZLARFG: tau is zero %s", "");
    }
}

void test_zlarfg_stride(void) {
    printf("\n--- ZLARFG: With stride incx=2 ---\n");
    
    int n = 4;
    double _Complex alpha;
    (__real__ alpha) = 2.0;
    (__imag__ alpha) = 0.0;
    
    double _Complex x[6];
    (__real__ x[0]) = 1.0;  (__imag__ x[0]) = 1.0;
    (__real__ x[1]) = 99.0; (__imag__ x[1]) = 99.0;
    (__real__ x[2]) = 2.0;  (__imag__ x[2]) = 2.0;
    (__real__ x[3]) = 99.0; (__imag__ x[3]) = 99.0;
    (__real__ x[4]) = 3.0;  (__imag__ x[4]) = 3.0;
    (__real__ x[5]) = 99.0; (__imag__ x[5]) = 99.0;
    
    double _Complex tau;
    (__real__ tau) = 0.0;
    (__imag__ tau) = 0.0;
    
    int incx = 2;
    
    zlarfg_ref(n, &alpha, x, incx, &tau);
    
    double tau_abs = sqrt(((__real__ tau) * (__real__ tau)) + ((__imag__ tau) * (__imag__ tau)));
    if (tau_abs > DOUBLE_TOL) {
        TEST_PASS("ZLARFG stride: tau computed with incx=%d (|tau|=%.15f) %s", incx, tau_abs, "");
    } else {
        TEST_FAIL("ZLARFG stride: tau is zero %s", "");
    }
}

/* ===== Main Test Driver ===== */

int main(void) {
    printf("╔════════════════════════════════════════════════════════╗\n");
    printf("║  LAPACK Auxiliary: Householder Reflection Tests        ║\n");
    printf("║  Priority 1b: LARFG (Generator) Operations             ║\n");
    printf("╚════════════════════════════════════════════════════════╝\n");
    
    int total_tests = 0;
    
    /* SLARFG tests */
    test_slarfg_basic();
    test_slarfg_trivial();
    total_tests += 2;
    
    /* DLARFG tests */
    test_dlarfg_basic();
    test_dlarfg_with_stride();
    total_tests += 2;
    
    /* CLARFG tests */
    test_clarfg_basic();
    test_clarfg_trivial();
    total_tests += 2;
    
    /* ZLARFG tests */
    test_zlarfg_basic();
    test_zlarfg_stride();
    total_tests += 2;
    
    printf("\n╔════════════════════════════════════════════════════════╗\n");
    printf("║  Test Summary                                          ║\n");
    printf("║  Total Test Groups: %d                                 ║\n", total_tests);
    printf("║  Status: Ready for manual verification                 ║\n");
    printf("╚════════════════════════════════════════════════════════╝\n\n");
    
    return 0;
}
