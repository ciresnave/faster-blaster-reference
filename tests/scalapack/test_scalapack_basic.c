/**
 * test_scalapack_basic.c - Basic ScaLAPACK Reference Implementation Tests
 * 
 * Test single-process ScaLAPACK reference operations delegating to local BLAS/LAPACK.
 * Verifies BLACS context management and PBLAS Level 1/2/3 operations.
 */

#include "scalapack_reference.h"
#include <stdio.h>
#include <stdlib.h>
#include "complex_math_builtins.h"

#define TEST_TOLERANCE 1e-5f
#define TEST_TOLERANCE_DOUBLE 1e-10

static int tests_passed = 0;
static int tests_failed = 0;

#define RUN_TEST(test_func) do { \
    printf("Running %s...\n", #test_func); \
    if (test_func()) { \
        tests_passed++; \
        printf("  ✓ PASS\n"); \
    } else { \
        tests_failed++; \
        printf("  ✗ FAIL\n"); \
    } \
} while(0)

/* Test BLACS context management */
static int test_blacs_context(void) {
    int ictxt = 0, nprow = 1, npcol = 1;
    int myrow, mycol, prows, pcols;
    
    blacs_get_(&ictxt, &(int){0}, &ictxt);
    blacs_gridinit_(&ictxt, "R", &nprow, &npcol);
    blacs_gridinfo_(&ictxt, &prows, &pcols, &myrow, &mycol);
    blacs_gridexit_(&ictxt);
    
    return (prows == 1 && pcols == 1 && myrow == 0 && mycol == 0);
}

/* Test DESCINIT descriptor initialization */
static int test_descinit(void) {
    int desc[9];
    int m = 4, n = 4, mb = 2, nb = 2;
    int irsrc = 0, icsrc = 0, ictxt = 0, lld = 4;
    int info;
    
    descinit_(desc, &m, &n, &mb, &nb, &irsrc, &icsrc, &ictxt, &lld, &info);
    
    return (info == 0 && desc[0] == 1 && desc[2] == m && desc[3] == n);
}

/* Test NUMROC - number of rows/columns owned */
static int test_numroc(void) {
    int n = 100, nb = 10, iproc = 0, nprocs = 1;
    int isrcproc = 0;
    
    int result = numroc_(&n, &nb, &iproc, &isrcproc, &nprocs);
    
    /* Single process should own all 100 elements */
    return (result == 100);
}

/* Test PSSWAP - single precision swap */
static int test_psswap(void) {
    int n = 4;
    float x[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float y[4] = {5.0f, 6.0f, 7.0f, 8.0f};
    int incx = 1, incy = 1;
    int ix = 1, jx = 1, iy = 1, jy = 1;
    int descx[9] = {0}, descy[9] = {0};
    
    psswap_(&n, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
    
    return (fabsf(x[0] - 5.0f) < TEST_TOLERANCE &&
            fabsf(y[0] - 1.0f) < TEST_TOLERANCE);
}

/* Test PSCOPY - single precision copy */
static int test_pscopy(void) {
    int n = 4;
    float x[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float y[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    int incx = 1, incy = 1;
    int ix = 1, jx = 1, iy = 1, jy = 1;
    int descx[9] = {0}, descy[9] = {0};
    
    pscopy_(&n, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
    
    return (fabsf(y[0] - 1.0f) < TEST_TOLERANCE &&
            fabsf(y[1] - 2.0f) < TEST_TOLERANCE);
}

/* Test PSAXPY - single precision AXPY */
static int test_psaxpy(void) {
    int n = 4;
    float alpha = 2.0f;
    float x[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float y[4] = {5.0f, 6.0f, 7.0f, 8.0f};
    int incx = 1, incy = 1;
    int ix = 1, jx = 1, iy = 1, jy = 1;
    int descx[9] = {0}, descy[9] = {0};
    
    psaxpy_(&n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
    
    /* y = alpha*x + y = 2*1 + 5 = 7 */
    return (fabsf(y[0] - 7.0f) < TEST_TOLERANCE);
}

/* Test PSDOT - single precision dot product */
static int test_psdot(void) {
    int n = 4;
    float dot = 0.0f;
    float x[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float y[4] = {1.0f, 1.0f, 1.0f, 1.0f};
    int incx = 1, incy = 1;
    int ix = 1, jx = 1, iy = 1, jy = 1;
    int descx[9] = {0}, descy[9] = {0};
    
    psdot_(&n, &dot, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
    
    /* dot = 1 + 2 + 3 + 4 = 10 */
    return (fabsf(dot - 10.0f) < TEST_TOLERANCE);
}

/* Test PSGEMV - single precision matrix-vector multiply */
static int test_psgemv(void) {
    int m = 2, n = 2, ia = 1, ja = 1, ix = 1, jx = 1, iy = 1, jy = 1;
    float alpha = 1.0f, beta = 0.0f;
    float a[4] = {1.0f, 2.0f, 3.0f, 4.0f};  /* [1 3; 2 4] col-major */
    float x[2] = {1.0f, 1.0f};
    float y[2] = {0.0f, 0.0f};
    int desca[9] = {0}, descx[9] = {0}, descy[9] = {0};
    int incx = 1, incy = 1;
    
    psgemv_("N", &m, &n, &alpha, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx,
            &beta, y, &iy, &jy, descy, &incy);
    
    /* y = [1 3; 2 4] * [1; 1] = [4; 6] */
    return (fabsf(y[0] - 4.0f) < TEST_TOLERANCE &&
            fabsf(y[1] - 6.0f) < TEST_TOLERANCE);
}

/* Test PSGEMM - single precision matrix-matrix multiply */
static int test_psgemm(void) {
    int m = 2, n = 2, k = 2;
    int ia = 1, ja = 1, ib = 1, jb = 1, ic = 1, jc = 1;
    float alpha = 1.0f, beta = 0.0f;
    float a[4] = {1.0f, 2.0f, 3.0f, 4.0f};  /* [1 3; 2 4] */
    float b[4] = {1.0f, 0.0f, 0.0f, 1.0f};  /* [1 0; 0 1] identity */
    float c[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    int desca[9] = {0}, descb[9] = {0}, descc[9] = {0};
    
    psgemm_("N", "N", &m, &n, &k, &alpha, a, &ia, &ja, desca,
            b, &ib, &jb, descb, &beta, c, &ic, &jc, descc);
    
    /* c = a * I = a */
    return (fabsf(c[0] - 1.0f) < TEST_TOLERANCE &&
            fabsf(c[3] - 4.0f) < TEST_TOLERANCE);
}

/* Test PDGESV - double precision linear system solve */
static int test_pdgesv(void) {
    int n = 2, nrhs = 1, ia = 1, ja = 1, ib = 1, jb = 1;
    double a[4] = {2.0, 1.0, 1.0, 2.0};  /* [2 1; 1 2] */
    double b[2] = {3.0, 3.0};             /* [3; 3] */
    int ipiv[2];
    int desca[9] = {0}, descb[9] = {0};
    int info;
    
    pdgesv_(&n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, &info);
    
    /* Solution should be [1; 1] */
    return (info == 0 && 
            fabs(b[0] - 1.0) < TEST_TOLERANCE_DOUBLE &&
            fabs(b[1] - 1.0) < TEST_TOLERANCE_DOUBLE);
}

int main(void) {
    printf("ScaLAPACK Reference Implementation - Basic Tests\n");
    printf("================================================\n\n");
    
    /* Context management */
    RUN_TEST(test_blacs_context);
    RUN_TEST(test_descinit);
    RUN_TEST(test_numroc);
    
    /* PBLAS Level 1 */
    RUN_TEST(test_psswap);
    RUN_TEST(test_pscopy);
    RUN_TEST(test_psaxpy);
    RUN_TEST(test_psdot);
    
    /* PBLAS Level 2 */
    RUN_TEST(test_psgemv);
    
    /* PBLAS Level 3 */
    RUN_TEST(test_psgemm);
    
    /* ScaLAPACK Drivers */
    RUN_TEST(test_pdgesv);
    
    printf("\n================================================\n");
    printf("Results: %d passed, %d failed\n", tests_passed, tests_failed);
    
    return (tests_failed == 0) ? 0 : 1;
}
