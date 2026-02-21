/*
 * test_common.c - Common testing utilities implementation
 */

#include "test_common.h"

test_stats_t global_stats = {0, 0, 0, 0};

void fill_random_double(double *arr, int n, double min, double max) {
    for (int i = 0; i < n; i++) {
        arr[i] = min + (max - min) * (double)rand() / RAND_MAX;
    }
}

void fill_random_float(float *arr, int n, float min, float max) {
    for (int i = 0; i < n; i++) {
        arr[i] = min + (max - min) * (float)rand() / RAND_MAX;
    }
}

void fill_random_int(int *arr, int n, int min, int max) {
    for (int i = 0; i < n; i++) {
        arr[i] = min + rand() % (max - min + 1);
    }
}

void fill_zero_double(double *arr, int n) {
    memset(arr, 0, n * sizeof(double));
}

void fill_zero_float(float *arr, int n) {
    memset(arr, 0, n * sizeof(float));
}

void fill_random_dcomplex(double *arr, int n) {
    for (int i = 0; i < n; i++) {
        arr[2*i]   = -5.0 + 10.0 * (double)rand() / RAND_MAX;  /* real part */
        arr[2*i+1] = -5.0 + 10.0 * (double)rand() / RAND_MAX;  /* imag part */
    }
}

void fill_random_scomplex(float *arr, int n) {
    for (int i = 0; i < n; i++) {
        arr[2*i]   = -5.0f + 10.0f * (float)rand() / RAND_MAX;  /* real part */
        arr[2*i+1] = -5.0f + 10.0f * (float)rand() / RAND_MAX;  /* imag part */
    }
}

void print_matrix_double(const char *name, int m, int n, const double *a, int lda) {
    printf("\n%s (%d x %d):\n", name, m, n);
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++) {
            printf("%12.5e ", a[i + j*lda]);
        }
        printf("\n");
    }
}

void print_matrix_float(const char *name, int m, int n, const float *a, int lda) {
    printf("\n%s (%d x %d):\n", name, m, n);
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++) {
            printf("%12.5e ", (double)a[i + j*lda]);
        }
        printf("\n");
    }
}

void print_vector_double(const char *name, int n, const double *v) {
    printf("\n%s (%d):\n", name, n);
    for (int i = 0; i < n; i++) {
        printf("%12.5e ", v[i]);
        if ((i + 1) % 5 == 0) printf("\n");
    }
    if (n % 5 != 0) printf("\n");
}

void print_vector_float(const char *name, int n, const float *v) {
    printf("\n%s (%d):\n", name, n);
    for (int i = 0; i < n; i++) {
        printf("%12.5e ", (double)v[i]);
        if ((i + 1) % 5 == 0) printf("\n");
    }
    if (n % 5 != 0) printf("\n");
}

int compare_double_array(const double *a, const double *b, int n, double tol) {
    for (int i = 0; i < n; i++) {
        double diff = fabs(a[i] - b[i]);
        if (diff > tol && diff > fabs(b[i]) * tol) {
            return 0;  /* Not equal */
        }
    }
    return 1;  /* Equal within tolerance */
}

int compare_float_array(const float *a, const float *b, int n, float tol) {
    for (int i = 0; i < n; i++) {
        float diff = fabsf(a[i] - b[i]);
        if (diff > tol && diff > fabsf(b[i]) * tol) {
            return 0;  /* Not equal */
        }
    }
    return 1;  /* Equal within tolerance */
}

void print_test_summary(const char *category) {
    int total = global_stats.total_tests;
    int passed = global_stats.passed_tests;
    int failed = global_stats.failed_tests;
    
    printf("\n%s Results:\n", category);
    printf("  Total:  %d\n", total);
    printf("  Passed: %d\n", passed);
    printf("  Failed: %d\n", failed);
    
    if (total > 0) {
        double percent = 100.0 * passed / total;
        printf("  Success Rate: %.1f%%\n", percent);
    }
}

void reset_test_stats(void) {
    global_stats.total_tests = 0;
    global_stats.passed_tests = 0;
    global_stats.failed_tests = 0;
    global_stats.skipped_tests = 0;
}

