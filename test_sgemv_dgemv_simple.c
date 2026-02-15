/**
 * @file test_sgemv_dgemv_simple.c
 * @brief Simple test for SGEMV and DGEMV Fortran wrappers
 * Tests only the real-precision matrix-vector operations that are implemented
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define TOLERANCE_F 1e-5f
#define TOLERANCE_D 1e-9

/* Fortran wrapper declarations */
extern void sgemv_(char *trans, int *m, int *n, float *alpha, float *a, int *lda,
                   float *x, int *incx, float *beta, float *y, int *incy);

extern void dgemv_(char *trans, int *m, int *n, double *alpha, double *a, int *lda,
                   double *x, int *incx, double *beta, double *y, int *incy);

int main(void)
{
    printf("\n");
    printf("================================================================================\n");
    printf("SGEMV and DGEMV Fortran Wrapper Test\n");
    printf("================================================================================\n\n");

    /* SGEMV Test */
    printf("TEST 1: SGEMV (Single Precision) - y := 1.0 * A * x\n");
    printf("-----------------------------------------------\n");
    {
        int m = 3, n = 2;
        float a[] = { 1.0f, 3.0f, 5.0f,  /* column 1 */
                      2.0f, 4.0f, 6.0f }; /* column 2 */
        float x[] = { 1.0f, 2.0f };
        float y[] = { 0.0f, 0.0f, 0.0f };
        float alpha = 1.0f, beta = 0.0f;
        int lda = 3, incx = 1, incy = 1;
        char trans = 'N';

        sgemv_(&trans, &m, &n, &alpha, a, &lda, x, &incx, &beta, y, &incy);

        printf("  A = [1 2]   x = [1]   y = A*x\n");
        printf("      [3 4]       [2]\n");
        printf("      [5 6]\n");
        printf("  Expected y = [5, 11, 17]\n");
        printf("  Computed y = [%.1f, %.1f, %.1f]\n", y[0], y[1], y[2]);
        
        if (fabsf(y[0] - 5.0f) < TOLERANCE_F && 
            fabsf(y[1] - 11.0f) < TOLERANCE_F && 
            fabsf(y[2] - 17.0f) < TOLERANCE_F) {
            printf("  ✅ SGEMV PASSED\n\n");
        } else {
            printf("  ❌ SGEMV FAILED\n\n");
            return 1;
        }
    }

    /* DGEMV Test */
    printf("TEST 2: DGEMV (Double Precision) - y := 1.0 * A^T * x\n");
    printf("----------------------------------------------------\n");
    {
        int m = 3, n = 2;
        double a[] = { 1.0, 3.0, 5.0,    /* column 1 */
                       2.0, 4.0, 6.0 };  /* column 2 */
        double x[] = { 1.0, 2.0, 3.0 };
        double y[] = { 0.0, 0.0 };
        double alpha = 1.0, beta = 0.0;
        int lda = 3, incx = 1, incy = 1;
        char trans = 'T';

        dgemv_(&trans, &m, &n, &alpha, a, &lda, x, &incx, &beta, y, &incy);

        printf("  A^T = [1 3 5]   x = [1]   y = A^T*x\n");
        printf("        [2 4 6]       [2]\n");
        printf("                      [3]\n");
        printf("  Expected y = [22, 28]\n");
        printf("  Computed y = [%.1f, %.1f]\n", y[0], y[1]);
        
        if (fabs(y[0] - 22.0) < TOLERANCE_D && 
            fabs(y[1] - 28.0) < TOLERANCE_D) {
            printf("  ✅ DGEMV PASSED\n\n");
        } else {
            printf("  ❌ DGEMV FAILED\n\n");
            return 1;
        }
    }

    printf("================================================================================\n");
    printf("✅ ALL TESTS PASSED - SGEMV and DGEMV Fortran wrappers work correctly!\n");
    printf("================================================================================\n\n");
    return 0;
}
