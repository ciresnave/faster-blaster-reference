#ifndef TEST_FRAMEWORK_H
#define TEST_FRAMEWORK_H

/* Include complex_math_builtins FIRST for forward declarations of math functions */
#include "../include/complex_math_builtins.h"

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>


/* ============================================================================
 * TEST FRAMEWORK - BLAS/LAPACK Numerical Validation Infrastructure
 * ============================================================================
 *
 * Purpose: Comprehensive correctness testing for all 1,662 BLAS/LAPACK operations
 * Design:
 *   - Phase 1: BLAS Level 1 (54 operations)
 *   - Phase 2: BLAS Level 2/3 (120 operations)
 *   - Phase 3: LAPACK (1,488 operations)
 *
 * Features:
 *   - Automatic error reporting with context
 *   - Multiple precision validation (IEEE 754, GMP/MPFR)
 *   - IEEE 754 edge cases (NaN, Inf, denormals)
 *   - Reproducible random test data
 *   - Statistics and summary reporting
 */

/* ============================================================================
 * TEST RESULT TRACKING
 * ============================================================================ */

typedef struct {
    char test_name[256];      /* Operation being tested (e.g., "saxpy") */
    char precision[32];       /* Precision level (FP32, FP64, C32, C64) */
    int32_t passed;           /* Count of passed assertions */
    int32_t failed;           /* Count of failed assertions */
    int32_t skipped;          /* Count of skipped tests */
    double max_error;         /* Maximum relative error observed */
    double avg_error;         /* Average relative error */
    clock_t elapsed_ms;       /* Execution time in milliseconds */
    char failure_reason[512]; /* Description of first failure */
} test_result_t;

typedef struct {
    test_result_t *results; /* Array of test results */
    int32_t count;          /* Number of test results */
    int32_t capacity;       /* Allocated capacity */
    int32_t total_passed;   /* Total assertions passed */
    int32_t total_failed;   /* Total assertions failed */
    int32_t total_skipped;  /* Total assertions skipped */
    int32_t total_tests;    /* Total test functions run */
    clock_t total_time_ms;  /* Total execution time */
} test_suite_t;

/* ============================================================================
 * INITIALIZATION & CLEANUP
 * ============================================================================ */

/**
 * Create a new test suite
 * @param initial_capacity: Pre-allocate space for this many test results
 * @return: Pointer to initialized test_suite_t, NULL on failure
 */
test_suite_t *test_suite_create(int32_t initial_capacity);

/**
 * Free all resources associated with test suite
 * @param suite: Test suite to destroy
 */
void test_suite_destroy(test_suite_t *suite);

/**
 * Reset test suite while keeping allocated memory
 * @param suite: Test suite to reset
 */
void test_suite_reset(test_suite_t *suite);

/* ============================================================================
 * ASSERTION MACROS - IEEE 754 VALIDATION
 * ============================================================================ */

/**
 * Assert that two floating-point values are equal within relative error tolerance
 * @param actual: Computed value
 * @param expected: Reference value
 * @param rel_tol: Relative error tolerance (e.g., 1e-6 for 1 ULP)
 * @param result: Pointer to test_result_t to record this assertion
 *
 * Example: ASSERT_FLOAT_EQUAL(computed, reference, 1e-5, result);
 */
#define ASSERT_FLOAT_EQUAL(actual, expected, rel_tol, result)                                                          \
    do {                                                                                                               \
        double _err = compute_relative_error_f((actual), (expected));                                                  \
        if (_err <= (rel_tol) || (isnan(actual) && isnan(expected))) {                                                 \
            (result)->passed++;                                                                                        \
        } else {                                                                                                       \
            (result)->failed++;                                                                                        \
            (result)->max_error = fmax((result)->max_error, _err);                                                     \
            snprintf((result)->failure_reason, sizeof((result)->failure_reason),                                       \
                     "Expected %.6e, got %.6e (error: %.2e)", (double)(expected), (double)(actual), _err);             \
        }                                                                                                              \
    } while (0)

/**
 * Assert for double precision
 */
#define ASSERT_DOUBLE_EQUAL(actual, expected, rel_tol, result)                                                         \
    do {                                                                                                               \
        double _err = compute_relative_error_d((actual), (expected));                                                  \
        if (_err <= (rel_tol) || (isnan(actual) && isnan(expected))) {                                                 \
            (result)->passed++;                                                                                        \
        } else {                                                                                                       \
            (result)->failed++;                                                                                        \
            (result)->max_error = fmax((result)->max_error, _err);                                                     \
            snprintf((result)->failure_reason, sizeof((result)->failure_reason),                                       \
                     "Expected %.15e, got %.15e (error: %.2e)", (expected), (actual), _err);                           \
        }                                                                                                              \
    } while (0)

/**
 * Assert for vectors (element-wise)
 */
#define ASSERT_VECTOR_EQUAL(actual, expected, n, rel_tol, result)                                                      \
    do {                                                                                                               \
        for (int _i = 0; _i < (n); _i++) {                                                                             \
            ASSERT_DOUBLE_EQUAL((actual)[_i], (expected)[_i], (rel_tol), (result));                                    \
        }                                                                                                              \
    } while (0)

/**
 * Assert that operation produced NaN (for invalid input)
 */
#define ASSERT_IS_NAN(value, result)                                                                                   \
    do {                                                                                                               \
        if (isnan(value)) {                                                                                            \
            (result)->passed++;                                                                                        \
        } else {                                                                                                       \
            (result)->failed++;                                                                                        \
            snprintf((result)->failure_reason, sizeof((result)->failure_reason), "Expected NaN, got %.6e",             \
                     (double)(value));                                                                                 \
        }                                                                                                              \
    } while (0)

/**
 * Assert that operation produced Inf (for overflow)
 */
#define ASSERT_IS_INF(value, result)                                                                                   \
    do {                                                                                                               \
        if (isinf(value)) {                                                                                            \
            (result)->passed++;                                                                                        \
        } else {                                                                                                       \
            (result)->failed++;                                                                                        \
            snprintf((result)->failure_reason, sizeof((result)->failure_reason), "Expected Inf, got %.6e",             \
                     (double)(value));                                                                                 \
        }                                                                                                              \
    } while (0)

/**
 * Skip test (mark as not applicable)
 */
#define SKIP_TEST(reason, result)                                                                                      \
    do {                                                                                                               \
        (result)->skipped++;                                                                                           \
        snprintf((result)->failure_reason, sizeof((result)->failure_reason), "Skipped: %s", (reason));                 \
    } while (0)

/* ============================================================================
 * ERROR COMPUTATION
 * ============================================================================ */

/**
 * Compute relative error between two float values
 * Handles edge cases: zeros, NaN, Inf
 */
double compute_relative_error_f(float actual, float expected);

/**
 * Compute relative error between two double values
 */
double compute_relative_error_d(double actual, double expected);

/**
 * Compute relative error for complex numbers
 */
double compute_relative_error_complex(double _Complex actual, double _Complex expected);

/**
 * Compute maximum element-wise error in array
 */
double compute_max_error_array(const double *actual, const double *expected, int32_t n);

/**
 * Compute 2-norm error (Euclidean distance)
 */
double compute_norm_error(const double *actual, const double *expected, int32_t n);

/* ============================================================================
 * TEST DATA GENERATION
 * ============================================================================ */

/**
 * Random number generator (deterministic seed for reproducibility)
 */
typedef struct {
    uint64_t state;
} rng_t;

/**
 * Initialize RNG with seed (same seed = same sequence every time)
 */
rng_t rng_create(uint64_t seed);

/**
 * Generate random double in [0, 1]
 */
double rng_uniform(rng_t *rng);

/**
 * Generate random double in [min, max]
 */
double rng_uniform_range(rng_t *rng, double min, double max);

/**
 * Generate random Gaussian (mean=0, std=1)
 */
double rng_gaussian(rng_t *rng);

/**
 * Fill array with random values
 */
void rng_fill_uniform(rng_t *rng, double *array, int32_t n);

/**
 * Fill array with random values in range
 */
void rng_fill_uniform_range(rng_t *rng, double *array, int32_t n, double min, double max);

/* ============================================================================
 * EDGE CASE TEST DATA
 * ============================================================================ */

/**
 * Standard IEEE 754 edge cases for scalar tests
 */
extern const double IEEE754_SPECIAL_VALUES[];
extern const int32_t NUM_IEEE754_SPECIAL_VALUES;

/*
 * Values included:
 * - 0.0 (positive zero)
 * - -0.0 (negative zero)
 * - 1.0 (unity)
 * - -1.0 (negative unity)
 * - 2.0 (power of 2)
 * - 0.1 (decimal, not exactly representable)
 * - 1e-100 (very small, normalized)
 * - 1e-308 (near underflow)
 * - DBL_MIN (smallest normalized)
 * - 1e100 (very large)
 * - 1e308 (near overflow)
 * - DBL_MAX (largest finite)
 * - INFINITY
 * - -INFINITY
 * - NAN (not a number)
 */

/* ============================================================================
 * RESULT RECORDING & REPORTING
 * ============================================================================ */

/**
 * Record a test result in the suite
 * @param suite: Test suite to add result to
 * @param result: Test result to record
 * @return: 0 on success, -1 on failure (suite full)
 */
int32_t test_suite_add_result(test_suite_t *suite, const test_result_t *result);

/**
 * Print summary of all tests
 */
void test_suite_print_summary(const test_suite_t *suite);

/**
 * Print detailed results for all failed tests
 */
void test_suite_print_failures(const test_suite_t *suite);

/**
 * Export results to CSV for analysis
 * @param suite: Test suite to export
 * @param filename: Output CSV file path
 * @return: 0 on success, -1 on failure
 */
int32_t test_suite_export_csv(const test_suite_t *suite, const char *filename);

/**
 * Get success rate (0.0 to 1.0)
 */
double test_suite_success_rate(const test_suite_t *suite);

/**
 * Print formatted progress bar during testing
 */
void print_progress(int32_t current, int32_t total, const char *operation_name);

/* ============================================================================
 * TEST CASE STRUCTURE
 * ============================================================================ */

/**
 * Typedef for a single test function
 * Each test function tests one BLAS/LAPACK operation
 */
typedef int32_t (*test_func_t)(test_result_t *result);

/**
 * Descriptor for a test case
 */
typedef struct {
    const char *name;        /* Operation name (e.g., "saxpy") */
    const char *description; /* What this tests */
    const char *precision;   /* Precision level tested */
    test_func_t test_fn;     /* Pointer to test function */
} test_case_t;

/**
 * Run a single test case
 * @param tc: Test case to run
 * @param result: Output test result
 */
void run_test_case(const test_case_t *tc, test_result_t *result);

/**
 * Run array of test cases
 * @param cases: Array of test cases
 * @param count: Number of test cases
 * @return: Initialized test_suite_t with all results
 */
test_suite_t *run_test_cases(const test_case_t *cases, int32_t count);

#endif /* TEST_FRAMEWORK_H */

