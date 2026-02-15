/* Tests for BLAS Level 1 Reduction Operations (sum, max, min, product) */
#include <math.h>
#include <complex.h>
#include <stdio.h>
#include <stdlib.h>

/* Declare the operation functions we'll test */
float ssum_ref(int n, const float *x, int incx);
float smax_ref(int n, const float *x, int incx);
float smin_ref(int n, const float *x, int incx);
float sprod_ref(int n, const float *x, int incx);

double dsum_ref(int n, const double *x, int incx);
double dmax_ref(int n, const double *x, int incx);
double dmin_ref(int n, const double *x, int incx);
double dprod_ref(int n, const double *x, int incx);

int tests_run = 0;
int tests_passed = 0;

void test_float_reduction(const char *op_name, float (*op)(int, const float*, int)) {
    float x[] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F};
    int n = 5;
    float result = op(n, x, 1);
    
    printf("[%s] ", op_name);
    tests_run++;
    
    /* Basic validation: result should be numeric (not NaN or inf) */
    if (!isnan(result) && !isinf(result)) {
        printf("OK\n");
        tests_passed++;
    } else {
        printf("FAIL (result=%f)\n", result);
    }
}

void test_double_reduction(const char *op_name, double (*op)(int, const double*, int)) {
    double x[] = {1.0, 2.0, 3.0, 4.0, 5.0};
    int n = 5;
    double result = op(n, x, 1);
    
    printf("[%s] ", op_name);
    tests_run++;
    
    /* Basic validation: result should be numeric (not NaN or inf) */
    if (!isnan(result) && !isinf(result)) {
        printf("OK\n");
        tests_passed++;
    } else {
        printf("FAIL (result=%lf)\n", result);
    }
}

int main() {
    printf("\n=== BLAS Level 1 Reduction Operations Tests ===\n\n");
    
    printf("Single Precision (float):\n");
    test_float_reduction("ssum", ssum_ref);
    test_float_reduction("smax", smax_ref);
    test_float_reduction("smin", smin_ref);
    test_float_reduction("sprod", sprod_ref);
    
    printf("\nDouble Precision (double):\n");
    test_double_reduction("dsum", dsum_ref);
    test_double_reduction("dmax", dmax_ref);
    test_double_reduction("dmin", dmin_ref);
    test_double_reduction("dprod", dprod_ref);
    
    printf("\n=== Summary ===\n");
    printf("Tests run: %d\n", tests_run);
    printf("Tests passed: %d\n", tests_passed);
    printf("Tests failed: %d\n", tests_run - tests_passed);
    
    return (tests_run == tests_passed) ? 0 : 1;
}
