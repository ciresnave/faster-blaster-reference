#include <complex.h>
#include <math.h>
#include <stdio.h>


/* Fortran calling convention function declarations */
extern void saxpy_(int *n, float *sa, float *sx, int *incx, float *sy, int *incy);
extern void daxpy_(int *n, double *da, double *dx, int *incx, double *dy, int *incy);
extern void caxpy_(int *n, void *ca, void *cx, int *incx, void *cy, int *incy);
extern void zaxpy_(int *n, void *za, void *zx, int *incx, void *zy, int *incy);

extern float sasum_(int *n, float *sx, int *incx);
extern double dasum_(int *n, double *dx, int *incx);
extern float scasum_(int *n, void *cx, int *incx);
extern double dzasum_(int *n, void *zx, int *incx);

extern float snrm2_(int *n, float *sx, int *incx);
extern double dnrm2_(int *n, double *dx, int *incx);
extern float scnrm2_(int *n, void *cx, int *incx);
extern double dznrm2_(int *n, void *zx, int *incx);

/* Test results */
static int tests_passed = 0;
static int tests_failed = 0;

#define ASSERT_NEAR(a, b, tol, msg)                                                                                    \
    do {                                                                                                               \
        if (fabs((a) - (b)) > (tol)) {                                                                                 \
            printf("  ❌ FAILED: %s (expected %.6g, got %.6g)\n", msg, (double)(b), (double)(a));                      \
            tests_failed++;                                                                                            \
        } else {                                                                                                       \
            printf("  ✅ PASSED: %s\n", msg);                                                                          \
            tests_passed++;                                                                                            \
        }                                                                                                              \
    } while (0)

int main() {
    printf("=== BLAS L1 Operations Validation ===\n\n");

    /* Test 1: SAXPY (single precision) */
    printf("Test 1: SAXPY - y := alpha*x + y\n");
    {
        int n = 3, incx = 1, incy = 1;
        float alpha = 2.0f;
        float x[] = {1.0f, 2.0f, 3.0f};
        float y[] = {4.0f, 5.0f, 6.0f};
        float expected[] = {6.0f, 9.0f, 12.0f}; /* [2*1+4, 2*2+5, 2*3+6] */

        saxpy_(&n, &alpha, x, &incx, y, &incy);

        char msg[100];
        for (int i = 0; i < n; i++) {
            snprintf(msg, sizeof(msg), "SAXPY[%d]", i);
            ASSERT_NEAR(y[i], expected[i], 1e-6f, msg);
        }
    }

    /* Test 2: DAXPY (double precision) */
    printf("\nTest 2: DAXPY - y := alpha*x + y\n");
    {
        int n = 3, incx = 1, incy = 1;
        double alpha = 2.0;
        double x[] = {1.0, 2.0, 3.0};
        double y[] = {4.0, 5.0, 6.0};
        double expected[] = {6.0, 9.0, 12.0};

        daxpy_(&n, &alpha, x, &incx, y, &incy);

        char msg[100];
        for (int i = 0; i < n; i++) {
            snprintf(msg, sizeof(msg), "DAXPY[%d]", i);
            ASSERT_NEAR(y[i], expected[i], 1e-14, msg);
        }
    }

    /* Test 3: SASUM (single precision absolute sum) */
    printf("\nTest 3: SASUM - sum of absolute values\n");
    {
        int n = 4, incx = 1;
        float x[] = {1.0f, -2.0f, 3.0f, -4.0f};
        float expected = 10.0f; /* |1| + |-2| + |3| + |-4| */

        float result = sasum_(&n, x, &incx);
        ASSERT_NEAR(result, expected, 1e-6f, "SASUM result");
    }

    /* Test 4: DASUM (double precision absolute sum) */
    printf("\nTest 4: DASUM - sum of absolute values\n");
    {
        int n = 4, incx = 1;
        double x[] = {1.0, -2.0, 3.0, -4.0};
        double expected = 10.0;

        double result = dasum_(&n, x, &incx);
        ASSERT_NEAR(result, expected, 1e-14, "DASUM result");
    }

    /* Test 5: SNRM2 (single precision Euclidean norm) */
    printf("\nTest 5: SNRM2 - Euclidean norm\n");
    {
        int n = 3, incx = 1;
        float x[] = {3.0f, 4.0f, 0.0f};
        float expected = 5.0f; /* sqrt(3^2 + 4^2 + 0^2) */

        float result = snrm2_(&n, x, &incx);
        ASSERT_NEAR(result, expected, 1e-6f, "SNRM2 result");
    }

    /* Test 6: DNRM2 (double precision Euclidean norm) */
    printf("\nTest 6: DNRM2 - Euclidean norm\n");
    {
        int n = 3, incx = 1;
        double x[] = {3.0, 4.0, 0.0};
        double expected = 5.0;

        double result = dnrm2_(&n, x, &incx);
        ASSERT_NEAR(result, expected, 1e-14, "DNRM2 result");
    }

    /* Summary */
    printf("\n=== Summary ===\n");
    printf("Passed: %d\n", tests_passed);
    printf("Failed: %d\n", tests_failed);
    printf("Total:  %d\n", tests_passed + tests_failed);

    return tests_failed > 0 ? 1 : 0;
}
