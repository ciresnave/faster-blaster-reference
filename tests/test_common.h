/*
 * test_common.h - Common testing utilities for BLAS/LAPACK tests
 * 
 * Provides assertion macros, random data generation, and helper functions
 * for testing all BLAS and LAPACK operations.
 */

#ifndef TEST_COMMON_H
#define TEST_COMMON_H

/* CRITICAL: Include our custom complex math FIRST, before any system headers
   that might pull in Windows SDK <complex.h> */
#include "complex_math_builtins.h"

#include <float.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#if defined(_WIN32)
#include <windows.h>
#endif


/* Test statistics */
typedef struct {
    int total_tests;
    int passed_tests;
    int failed_tests;
    int skipped_tests;
} test_stats_t;

/* Global test statistics */
extern test_stats_t global_stats;

/* Assertion macros */
#define ASSERT_TRUE(cond, msg) \
    do { \
        if (!(cond)) { \
            fprintf(stderr, "  FAIL: %s\n", msg); \
            global_stats.failed_tests++; \
        } else { \
            global_stats.passed_tests++; \
        } \
        global_stats.total_tests++; \
    } while(0)

#define ASSERT_EQ_INT(actual, expected, msg) \
    do { \
        if ((actual) != (expected)) { \
            fprintf(stderr, "  FAIL: %s (expected %d, got %d)\n", msg, expected, actual); \
            global_stats.failed_tests++; \
        } else { \
            global_stats.passed_tests++; \
        } \
        global_stats.total_tests++; \
    } while(0)

#define ASSERT_EQ_DBL(actual, expected, tol, msg) \
    do { \
        double _diff = fabs((actual) - (expected)); \
        double _tol = (tol); \
        if (_diff > _tol && _diff > fabs((expected)) * (tol)) { \
            fprintf(stderr, "  FAIL: %s (expected %e, got %e, diff %e)\n", msg, expected, actual, _diff); \
            global_stats.failed_tests++; \
        } else { \
            global_stats.passed_tests++; \
        } \
        global_stats.total_tests++; \
    } while(0)

#define ASSERT_EQ_FLT(actual, expected, tol, msg) \
    do { \
        float _diff = fabsf((actual) - (expected)); \
        float _tol = (tol); \
        if (_diff > _tol && _diff > fabsf((expected)) * (tol)) { \
            fprintf(stderr, "  FAIL: %s (expected %e, got %e, diff %e)\n", msg, (double)expected, (double)actual, (double)_diff); \
            global_stats.failed_tests++; \
        } else { \
            global_stats.passed_tests++; \
        } \
        global_stats.total_tests++; \
    } while(0)

#if defined(_WIN32)
static inline int fb_test_heap_validation_enabled(void) {
    static int initialized = 0;
    static int enabled = 0;

    if (!initialized) {
        const char *value = getenv("FB_VALIDATE_HEAP_EACH_CASE");
        enabled = (value != NULL && value[0] != '\0' && strcmp(value, "0") != 0);
        initialized = 1;
    }

    return enabled;
}

static inline void fb_test_validate_heap_before_case(const char *name) {
    static int case_index = 0;

    case_index++;
    if (!fb_test_heap_validation_enabled()) {
        return;
    }

    if (!HeapValidate(GetProcessHeap(), 0, NULL)) {
        fprintf(stderr, "HEAP VALIDATION FAILED before test case %d: %s\n", case_index, name);
        fflush(stderr);
        abort();
    }
}
#else
static inline void fb_test_validate_heap_before_case(const char *name) {
    (void)name;
}
#endif

#define TEST_CASE(name)                                                                                                \
    do {                                                                                                               \
        fb_test_validate_heap_before_case(name);                                                                       \
        printf("  %s\n", name);                                                                                        \
        fflush(stdout);                                                                                                \
    } while (0)

#define TEST_SUITE(name) \
    printf("\n%s\n", name); \
    fflush(stdout)

/* Random data generation */
void fill_random_double(double *arr, int n, double min, double max);
void fill_random_float(float *arr, int n, float min, float max);
void fill_random_int(int *arr, int n, int min, int max);
void fill_zero_double(double *arr, int n);
void fill_zero_float(float *arr, int n);

/* Random complex data generation */
void fill_random_dcomplex(double *arr, int n);  /* alternating real, imag pairs */
void fill_random_scomplex(float *arr, int n);   /* alternating real, imag pairs */

/* Matrix utilities */
void print_matrix_double(const char *name, int m, int n, const double *a, int lda);
void print_matrix_float(const char *name, int m, int n, const float *a, int lda);
void print_vector_double(const char *name, int n, const double *v);
void print_vector_float(const char *name, int n, const float *v);

/* Comparison utilities */
int compare_double_array(const double *a, const double *b, int n, double tol);
int compare_float_array(const float *a, const float *b, int n, float tol);
int ieee_equal_double(double actual, double expected, double tol);
int ieee_equal_float(float actual, float expected, float tol);
int ieee_equal_complex_double(double _Complex actual, double _Complex expected, double tol);
int ieee_equal_complex_float(float _Complex actual, float _Complex expected, float tol);
int compare_double_array_ieee(const double *a, const double *b, int n, double tol);
int compare_float_array_ieee(const float *a, const float *b, int n, float tol);
int compare_complex_double_array_ieee(const double _Complex *a, const double _Complex *b, int n, double tol);
int compare_complex_float_array_ieee(const float _Complex *a, const float _Complex *b, int n, float tol);

/* Test result reporting */
void print_test_summary(const char *category);
void reset_test_stats(void);

#endif /* TEST_COMMON_H */

