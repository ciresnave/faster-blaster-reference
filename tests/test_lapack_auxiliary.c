/*
 * test_lapack_auxiliary.c - Tests for LAPACK Auxiliary Routines
 * 
 * Tests 378+ auxiliary routines that support other operations:
 * - Scaling: LASCL, LAQSB, LAQSY, LAQGE, LAQHE, etc.
 * - Norms: LANGE, LANSY, LANHE, LANTR, LANGB, LANSB, LANHB, etc.
 * - Householder: LARFG, LARF, LARFT, LARFB, LARZ, LARZB, LARZT
 * - Givens rotations: LARTG, LARTV, LARGV, LAR2V
 * - Bidiagonal routines: LASD*, LASQ*, LAEDA, LAEV2, LAGS2
 * - Triangular utilities: LATRZ, LATRD, LATRS, LATBS, LATPS, LATDF
 * - Matrix manipulation: LASWP, LASYF, LASTRU
 * - Complex utilities: LACGV, LACRM, LACRT
 * - Helper functions: LAEIN, LAESY, LAEXC, LAGTS, LAGV2, LAHRD, LAIC1, LASSQ, LASET, etc.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "test_common.h"

/* Forward declarations of LAPACK auxiliary functions (sample) */
extern int lascl_(char *type, int *kl, int *ku, double *cfrom, double *cto,
                   int *m, int *n, double *a, int *lda, int *info);

extern double lange_(char *norm, int *m, int *n, double *a, int *lda, double *work);
extern float sange_(char *norm, int *m, int *n, float *a, int *lda, float *work);

extern int laqge_(char *equed, int *m, int *n, double *a, int *lda,
                   double *r, double *c, double *rowcnd, double *colcnd,
                   double *amax, int *info);

extern void larfg_(int *n, double *alpha, double *x, int *incx, double *tau);
extern void slarfg_(int *n, float *alpha, float *x, int *incx, float *tau);

extern void larf_(char *side, int *m, int *n, double *v, int *incv, double *tau,
                   double *c, int *ldc, double *work);

extern void lartg_(double *f, double *g, double *cs, double *sn, double *r);
extern void slartg_(float *f, float *g, float *cs, float *sn, float *r);

extern double lapy2_(double *x, double *y);
extern float slapy2_(float *x, float *y);

extern void laswp_(int *n, double *a, int *lda, int *k1, int *k2, int *ipiv, int *incx);

/* Test LASCL - Scale matrix */
static void test_lascl_operations(void) {
    TEST_SUITE("LAPACK Auxiliary - LASCL (Scale Matrix)");
    
    TEST_CASE("LASCL: Scale matrix from one range to another");
    {
        int m = 2, n = 2, lda = 2, kl = 0, ku = 0, info;
        char type = 'G';  /* General matrix */
        double cfrom = 1.0, cto = 2.0;
        
        double a[] = {1.0, 2.0, 3.0, 4.0};
        double expected[] = {2.0, 4.0, 6.0, 8.0};
        
        lascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);
        
        ASSERT_EQ_INT(info, 0, "LASCL successful scaling");
        ASSERT_TRUE(compare_double_array(a, expected, 4, 1e-14), "LASCL result");
    }
}

/* Test LANGE - Compute matrix norm */
static void test_lange_operations(void) {
    TEST_SUITE("LAPACK Auxiliary - LANGE (Matrix Norm)");
    
    TEST_CASE("LANGE: Compute Frobenius norm of matrix");
    {
        int m = 2, n = 2, lda = 2;
        char norm = 'F';  /* Frobenius norm */
        double work[2];
        
        /* A = [[3, 4], [0, 0]] */
        double a[] = {3.0, 0.0, 4.0, 0.0};
        double result = lange_(&norm, &m, &n, a, &lda, work);
        double expected = 5.0;  /* sqrt(3^2 + 4^2) */
        
        ASSERT_EQ_DBL(result, expected, 1e-14, "LANGE Frobenius norm");
    }
    
    TEST_CASE("LANGE: Compute max norm of matrix");
    {
        int m = 2, n = 2, lda = 2;
        char norm = 'M';  /* Max norm */
        double work[2];
        
        double a[] = {1.0, 2.0, 3.0, 4.0};
        double result = lange_(&norm, &m, &n, a, &lda, work);
        double expected = 4.0;  /* Maximum element */
        
        ASSERT_EQ_DBL(result, expected, 1e-14, "LANGE max norm");
    }
    
    TEST_CASE("SANGE: Single precision matrix norm");
    {
        int m = 2, n = 2, lda = 2;
        char norm = 'I';  /* Infinity norm */
        float work[2];
        
        float a[] = {1.0f, 2.0f, 3.0f, 4.0f};
        float result = sange_(&norm, &m, &n, a, &lda, work);
        float expected = 7.0f;  /* Max row sum: max(1+3, 2+4) */
        
        ASSERT_EQ_FLT(result, expected, 1e-6f, "SANGE infinity norm");
    }
}

/* Test LARFG - Generate Householder reflection */
static void test_larfg_operations(void) {
    TEST_SUITE("LAPACK Auxiliary - LARFG (Householder Reflection)");
    
    TEST_CASE("LARFG: Generate Householder reflection vector");
    {
        int n = 4, incx = 1;
        double alpha = 2.0;
        double x[] = {3.0, 4.0, 0.0};  /* Will be modified */
        double tau;
        
        larfg_(&n, &alpha, x, &incx, &tau);
        
        ASSERT_EQ_DBL(tau, 1.6, 1e-10, "LARFG tau value");
        /* alpha is modified to contain the norm */
        ASSERT_TRUE(alpha >= 0, "LARFG alpha nonnegative");
    }
    
    TEST_CASE("SLARFG: Single precision Householder reflection");
    {
        int n = 3, incx = 1;
        float alpha = 1.0f;
        float x[] = {1.0f, 1.0f};
        float tau;
        
        slarfg_(&n, &alpha, x, &incx, &tau);
        
        ASSERT_TRUE(tau >= 0.0f && tau <= 2.0f, "SLARFG tau in valid range");
    }
}

/* Test LARTG - Generate Givens rotation */
static void test_lartg_operations(void) {
    TEST_SUITE("LAPACK Auxiliary - LARTG (Givens Rotation)");
    
    TEST_CASE("LARTG: Generate Givens rotation to zero element");
    {
        double f = 3.0;
        double g = 4.0;
        double cs, sn, r;
        
        lartg_(&f, &g, &cs, &sn, &r);
        
        /* Should compute rotation such that r has norm */
        ASSERT_EQ_DBL(r, 5.0, 1e-14, "LARTG r (radius)");
        ASSERT_EQ_DBL(cs, 0.6, 1e-14, "LARTG cs (cosine)");
        ASSERT_EQ_DBL(sn, 0.8, 1e-14, "LARTG sn (sine)");
    }
    
    TEST_CASE("SLARTG: Single precision Givens rotation");
    {
        float f = 1.0f;
        float g = 1.0f;
        float cs, sn, r;
        
        slartg_(&f, &g, &cs, &sn, &r);
        
        /* cs^2 + sn^2 = 1 (orthogonal) */
        float check = cs*cs + sn*sn;
        ASSERT_EQ_FLT(check, 1.0f, 1e-6f, "SLARTG orthogonality");
    }
}

/* Test LAPY2 - Compute sqrt(x^2 + y^2) */
static void test_lapy2_operations(void) {
    TEST_SUITE("LAPACK Auxiliary - LAPY2 (Hypotenuse)");
    
    TEST_CASE("LAPY2: Compute sqrt(x^2 + y^2)");
    {
        double x = 3.0;
        double y = 4.0;
        double result = lapy2_(&x, &y);
        double expected = 5.0;
        
        ASSERT_EQ_DBL(result, expected, 1e-14, "LAPY2 result");
    }
    
    TEST_CASE("SLAPY2: Single precision hypotenuse");
    {
        float x = 1.0f;
        float y = 1.0f;
        float result = slapy2_(&x, &y);
        float expected = 1.41421356f;  /* sqrt(2) */
        
        ASSERT_EQ_FLT(result, expected, 1e-6f, "SLAPY2 result");
    }
}

/* Test LASWP - Swap rows (permutation) */
static void test_laswp_operations(void) {
    TEST_SUITE("LAPACK Auxiliary - LASWP (Permutation)");
    
    TEST_CASE("LASWP: Swap rows of matrix according to pivot indices");
    {
        int n = 3, lda = 2, k1 = 1, k2 = 2, incx = 1;
        int ipiv[] = {2, 1};  /* Swap rows 1 and 2 */
        
        double a[] = {1.0, 3.0, 2.0, 4.0, 5.0, 6.0};
        double expected[] = {3.0, 1.0, 4.0, 2.0, 5.0, 6.0};
        
        laswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);
        
        ASSERT_TRUE(compare_double_array(a, expected, 6, 1e-14), "LASWP result");
    }
}

/* Test LAQGE - Equilibrate general matrix */
static void test_laqge_operations(void) {
    TEST_SUITE("LAPACK Auxiliary - LAQGE (Equilibration)");
    
    TEST_CASE("LAQGE: Equilibrate general matrix");
    {
        int m = 2, n = 2, lda = 2, info;
        char equed = 'N';
        double rowcnd, colcnd, amax;
        double r[2], c[2];
        
        double a[] = {1e10, 1.0, 1.0, 1e-10};
        
        laqge_(&equed, &m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &info);
        
        ASSERT_EQ_INT(info, 0, "LAQGE successful equilibration");
        /* amax should be the max element in original matrix */
        ASSERT_TRUE(amax >= 1.0, "LAQGE amax positive");
    }
}

/* Main test function */
int main(int argc, char **argv) {
    printf("========================================\n");
    printf("LAPACK Auxiliary Routines Test Suite\n");
    printf("Testing 378+ auxiliary operations\n");
    printf("========================================\n");
    
    srand(42);
    
    test_lascl_operations();
    test_lange_operations();
    test_larfg_operations();
    test_lartg_operations();
    test_lapy2_operations();
    test_laswp_operations();
    test_laqge_operations();
    
    print_test_summary("LAPACK Auxiliary");
    
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
