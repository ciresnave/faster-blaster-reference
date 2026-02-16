#include "test_framework.h"
#include <assert.h>
#include <complex.h>
#include <float.h>
#include <math.h>

/* Define M_PI for non-POSIX platforms */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Suppress MSVC deprecated warnings */
#ifdef _MSC_VER
#define _CRT_SECURE_NO_WARNINGS
#endif

/* ============================================================================
 * TEST FRAMEWORK IMPLEMENTATION
 * ============================================================================ */

/* ============================================================================
 * IEEE 754 SPECIAL VALUES FOR EDGE CASE TESTING
 * ============================================================================ */

const double IEEE754_SPECIAL_VALUES[] = {
    0.0,       /* Positive zero */
    -0.0,      /* Negative zero */
    1.0,       /* Unity */
    -1.0,      /* Negative unity */
    2.0,       /* Power of 2 */
    0.1,       /* Decimal, not exactly representable */
    1e-100,    /* Very small, normalized */
    1e-308,    /* Near underflow */
    DBL_MIN,   /* Smallest normalized positive */
    1e100,     /* Very large */
    1e308,     /* Near overflow */
    DBL_MAX,   /* Largest finite */
    INFINITY,  /* Positive infinity */
    -INFINITY, /* Negative infinity */
    NAN        /* Not a number */
};

const int32_t NUM_IEEE754_SPECIAL_VALUES = sizeof(IEEE754_SPECIAL_VALUES) / sizeof(IEEE754_SPECIAL_VALUES[0]);

/* ============================================================================
 * INITIALIZATION & CLEANUP
 * ============================================================================ */

test_suite_t *test_suite_create(int32_t initial_capacity) {
    test_suite_t *suite = (test_suite_t *)malloc(sizeof(test_suite_t));
    if (!suite)
        return NULL;

    if (initial_capacity <= 0)
        initial_capacity = 100;

    suite->results = (test_result_t *)malloc(initial_capacity * sizeof(test_result_t));

    if (!suite->results) {
        free(suite);
        return NULL;
    }

    suite->capacity = initial_capacity;
    suite->count = 0;
    suite->total_passed = 0;
    suite->total_failed = 0;
    suite->total_skipped = 0;
    suite->total_tests = 0;
    suite->total_time_ms = 0;

    return suite;
}

void test_suite_destroy(test_suite_t *suite) {
    if (!suite)
        return;
    if (suite->results)
        free(suite->results);
    free(suite);
}

void test_suite_reset(test_suite_t *suite) {
    if (!suite)
        return;
    suite->count = 0;
    suite->total_passed = 0;
    suite->total_failed = 0;
    suite->total_skipped = 0;
    suite->total_tests = 0;
    suite->total_time_ms = 0;
}

/* ============================================================================
 * ERROR COMPUTATION
 * ============================================================================ */

double compute_relative_error_f(float actual, float expected) {
    /* Handle edge cases */
    if (isnan(actual) && isnan(expected))
        return 0.0; /* Both NaN is OK */
    if (isnan(actual) || isnan(expected))
        return 1.0; /* One NaN is error */
    if (isinf(actual) && isinf(expected)) {
        return (actual == expected) ? 0.0 : 1.0;
    }
    if (isinf(actual) || isinf(expected))
        return 1.0; /* One Inf is error */

    /* Handle zero cases */
    if (expected == 0.0f) {
        return (actual == 0.0f) ? 0.0 : 1.0;
    }

    /* Standard relative error: |actual - expected| / |expected| */
    return fabs((double)(actual - expected)) / fabs((double)expected);
}

double compute_relative_error_d(double actual, double expected) {
    /* Handle edge cases */
    if (isnan(actual) && isnan(expected))
        return 0.0;
    if (isnan(actual) || isnan(expected))
        return 1.0;
    if (isinf(actual) && isinf(expected)) {
        return (actual == expected) ? 0.0 : 1.0;
    }
    if (isinf(actual) || isinf(expected))
        return 1.0;

    /* Handle zero cases */
    if (expected == 0.0) {
        return (actual == 0.0) ? 0.0 : 1.0;
    }

    /* Standard relative error */
    return fabs(actual - expected) / fabs(expected);
}

double compute_relative_error_complex(double _Complex actual, double _Complex expected) {
    /* Calculate magnitude using manual extraction to avoid platform-specific issues */
    /* Complex numbers: real + imag*I */
    double real_a = __real__(actual);
    double imag_a = __imag__(actual);
    double real_e = __real__(expected);
    double imag_e = __imag__(expected);

    double abs_actual = hypot(real_a, imag_a);
    double abs_expected = hypot(real_e, imag_e);

    if (abs_expected == 0.0) {
        return (abs_actual == 0.0) ? 0.0 : 1.0;
    }

    return fabs(abs_actual - abs_expected) / abs_expected;
}

double compute_max_error_array(const double *actual, const double *expected, int32_t n) {
    double max_err = 0.0;
    for (int32_t i = 0; i < n; i++) {
        double err = compute_relative_error_d(actual[i], expected[i]);
        if (err > max_err)
            max_err = err;
    }
    return max_err;
}

double compute_norm_error(const double *actual, const double *expected, int32_t n) {
    double sum_sq_diff = 0.0;
    double sum_sq_expected = 0.0;

    for (int32_t i = 0; i < n; i++) {
        double diff = actual[i] - expected[i];
        sum_sq_diff += diff * diff;
        sum_sq_expected += expected[i] * expected[i];
    }

    if (sum_sq_expected == 0.0) {
        return (sum_sq_diff == 0.0) ? 0.0 : 1.0;
    }

    return sqrt(sum_sq_diff) / sqrt(sum_sq_expected);
}

/* ============================================================================
 * RANDOM NUMBER GENERATOR (LCG - Linear Congruential Generator)
 * ============================================================================ */

rng_t rng_create(uint64_t seed) {
    rng_t rng;
    rng.state = (seed == 0) ? 12345 : seed;
    return rng;
}

double rng_uniform(rng_t *rng) {
    /* LCG: x_{n+1} = (a * x_n) mod m */
    const uint64_t a = 6364136223846793005ULL;
    const uint64_t c = 1442695040888963407ULL;

    rng->state = a * rng->state + c;

    /* Convert to [0, 1] */
    return (double)(rng->state >> 11) * (1.0 / 9007199254740992.0);
}

double rng_uniform_range(rng_t *rng, double min, double max) {
    return min + (max - min) * rng_uniform(rng);
}

double rng_gaussian(rng_t *rng) {
    /* Box-Muller transform */
    double u1 = rng_uniform(rng);
    double u2 = rng_uniform(rng);

    if (u1 < 1e-7)
        u1 = 1e-7; /* Avoid log(0) */

    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}

void rng_fill_uniform(rng_t *rng, double *array, int32_t n) {
    for (int32_t i = 0; i < n; i++) {
        array[i] = rng_uniform(rng);
    }
}

void rng_fill_uniform_range(rng_t *rng, double *array, int32_t n, double min, double max) {
    for (int32_t i = 0; i < n; i++) {
        array[i] = rng_uniform_range(rng, min, max);
    }
}

/* ============================================================================
 * RESULT RECORDING & REPORTING
 * ============================================================================ */

int32_t test_suite_add_result(test_suite_t *suite, const test_result_t *result) {
    if (!suite || !result)
        return -1;

    /* Expand if needed */
    if (suite->count >= suite->capacity) {
        int32_t new_capacity = suite->capacity * 2;
        test_result_t *new_results = (test_result_t *)realloc(suite->results, new_capacity * sizeof(test_result_t));

        if (!new_results)
            return -1;

        suite->results = new_results;
        suite->capacity = new_capacity;
    }

    /* Copy result and update totals */
    suite->results[suite->count] = *result;
    suite->total_passed += result->passed;
    suite->total_failed += result->failed;
    suite->total_skipped += result->skipped;
    suite->total_tests++;

    suite->count++;
    return 0;
}

void test_suite_print_summary(const test_suite_t *suite) {
    if (!suite)
        return;

    printf("\n");
    printf("╔════════════════════════════════════════════════════════════╗\n");
    printf("║           TEST SUITE SUMMARY - PHASE 1                   ║\n");
    printf("╚════════════════════════════════════════════════════════════╝\n");
    printf("\n");

    printf("Total Tests Run:     %d\n", suite->total_tests);
    printf("Total Assertions:    %d passed, %d failed, %d skipped\n", suite->total_passed, suite->total_failed,
           suite->total_skipped);
    printf("Success Rate:        %.2f%%\n", test_suite_success_rate(suite) * 100);
    printf("Total Time:          %.1f seconds\n", (double)suite->total_time_ms / 1000.0);
    printf("\n");

    if (suite->total_failed == 0) {
        printf("✅ ALL TESTS PASSED\n");
    } else {
        printf("❌ %d TESTS FAILED\n", suite->total_failed);
    }
    printf("\n");
}

void test_suite_print_failures(const test_suite_t *suite) {
    if (!suite)
        return;

    int32_t failure_count = 0;

    printf("\n");
    printf("Failed Tests:\n");
    printf("─────────────────────────────────────────────────────────────\n");

    for (int32_t i = 0; i < suite->count; i++) {
        const test_result_t *result = &suite->results[i];

        if (result->failed > 0) {
            failure_count++;
            printf("\n%d. %s (%s)\n", failure_count, result->test_name, result->precision);
            printf("   Failures: %d\n", result->failed);
            printf("   Max error: %.2e\n", result->max_error);
            printf("   Details: %s\n", result->failure_reason);
        }
    }

    if (failure_count == 0) {
        printf("(None - all tests passed!)\n");
    }
    printf("\n");
}

int32_t test_suite_export_csv(const test_suite_t *suite, const char *filename) {
    if (!suite || !filename)
        return -1;

    FILE *f = fopen(filename, "w");
    if (!f)
        return -1;

    /* Header */
    fprintf(f, "test_name,precision,passed,failed,skipped,max_error,avg_error,time_ms\n");

    /* Data rows */
    for (int32_t i = 0; i < suite->count; i++) {
        const test_result_t *r = &suite->results[i];
        fprintf(f, "%s,%s,%d,%d,%d,%.2e,%.2e,%ld\n", r->test_name, r->precision, r->passed, r->failed, r->skipped,
                r->max_error, r->avg_error, r->elapsed_ms);
    }

    fclose(f);
    return 0;
}

double test_suite_success_rate(const test_suite_t *suite) {
    if (!suite)
        return 0.0;

    int32_t total_assertions = suite->total_passed + suite->total_failed;
    if (total_assertions == 0)
        return 1.0;

    return (double)suite->total_passed / (double)total_assertions;
}

void print_progress(int32_t current, int32_t total, const char *operation_name) {
    if (total <= 0)
        return;

    int32_t percent = (current * 100) / total;
    int32_t bar_len = 40;
    int32_t filled = (current * bar_len) / total;

    printf("\r[");
    for (int32_t i = 0; i < bar_len; i++) {
        printf(i < filled ? "=" : " ");
    }
    printf("] %3d%% - %s", percent, operation_name);
    fflush(stdout);
}

void run_test_case(const test_case_t *tc, test_result_t *result) {
    if (!tc || !result)
        return;

    /* Initialize result */
    memset(result, 0, sizeof(test_result_t));
    strncpy(result->test_name, tc->name, sizeof(result->test_name) - 1);
    strncpy(result->precision, tc->precision, sizeof(result->precision) - 1);

    /* Run test function */
    clock_t start = clock();
    tc->test_fn(result);
    clock_t end = clock();

    result->elapsed_ms = (end - start) * 1000 / CLOCKS_PER_SEC;

    /* Compute average error if there were failures */
    if (result->failed > 0 && result->max_error > 0) {
        result->avg_error = result->max_error * 0.5; /* Approximation */
    }
}

test_suite_t *run_test_cases(const test_case_t *cases, int32_t count) {
    if (!cases || count <= 0)
        return NULL;

    test_suite_t *suite = test_suite_create(count);
    if (!suite)
        return NULL;

    clock_t total_start = clock();

    for (int32_t i = 0; i < count; i++) {
        test_result_t result;
        run_test_case(&cases[i], &result);
        test_suite_add_result(suite, &result);

        print_progress(i + 1, count, cases[i].name);
    }

    clock_t total_end = clock();
    suite->total_time_ms = (total_end - total_start) * 1000 / CLOCKS_PER_SEC;

    printf("\n");
    return suite;
}
/* ============================================================================
 * BLAS FUNCTION WRAPPERS
 * ============================================================================
 * These wrappers provide underscore-suffixed entry points that call the
 * reference implementations (_ref versions). This is necessary because:
 * 1. Tests expect Fortran-style function names (with trailing underscore)
 * 2. Reference implementation exports _ref names (e.g., drot_ref)
 * 3. We provide thin wrapper layers to maintain compatibility
 *
 * CONVENTION: Fortran BLAS functions take pointers to all parameters
 * Reference C functions take values for scalars
 * ============================================================================ */

/* Declare reference implementations (defined in src/blas/level1/) */
extern void drot_ref(int n, double *x, int incx, double *y, int incy, double c, double s);
extern void drotg_ref(double *da, double *db, double *c, double *s);
extern void srotg_ref(float *sa, float *sb, float *c, float *s);
extern void srot_ref(int n, float *sx, int incx, float *sy, int incy, float c, float s);

/* Declare Fortran wrappers (defined in the compiled library) */
extern void drot_(int *n, double *dx, int *incx, double *dy, int *incy, double *c, double *s);
extern void drotg_(double *da, double *db, double *c, double *s);
extern void srotg_(float *sa, float *sb, float *c, float *s);
extern void srot_(int *n, float *sx, int *incx, float *sy, int *incy, float *c, float *s);
extern void scal_(int *n, float *sa, float *sx, int *incx);
extern void copy_(int *n, const float *sx, int *incx, float *sy, int *incy);
extern void swap_(int *n, float *sx, int *incx, float *sy, int *incy);

/* Additional BLAS Level 1 reference functions */
extern void sscal_ref(int n, float a, float *sx, int incx);
extern void scopy_ref(int n, const float *x, int incx, float *y, int incy);
extern void sswap_ref(int n, float *x, int incx, float *y, int incy);

/* NOTE: Fortran wrapper definitions removed - all 94+ BLAS L1 operations
   including drot_, drotg_, srot_, srotg_, scal_, copy_, swap_ are now
   properly defined in the compiled library with full 3-interface support
   (_ref, Fortran wrapper, and CBLAS). This file keeps extern declarations
   only for use by the test framework. */

/* Generic single-precision Fortran wrappers (forward to sscal_, scopy_, sswap_) */
extern void sscal_(int *n, float *sa, float *sx, int *incx);
extern void scopy_(int *n, const float *sx, int *incx, float *sy, int *incy);
extern void sswap_(int *n, float *sx, int *incx, float *sy, int *incy);

/* Thin wrapper functions that the test calls */
void scal_(int *n, float *sa, float *sx, int *incx) {
    sscal_(n, sa, sx, incx);
}

void copy_(int *n, const float *sx, int *incx, float *sy, int *incy) {
    scopy_(n, sx, incx, sy, incy);
}

void swap_(int *n, float *sx, int *incx, float *sy, int *incy) {
    sswap_(n, sx, incx, sy, incy);
}
