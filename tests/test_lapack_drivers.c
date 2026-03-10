/*
 * test_lapack_drivers.c - Tests for LAPACK Driver Routines
 * Uses cblas_* API (exported from libfaster_blaster_reference.dll)
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <blas_complex.h>
#include "test_common.h"

/* Helpers for complex literals (C23 __builtin_complex; avoids C2y 'fi' suffix) */
#define MAKE_CFLOAT(r, i)  __builtin_complex((float)(r),  (float)(i))
#define MAKE_CDOUBLE(r, i) __builtin_complex((double)(r), (double)(i))

/* CBLAS-style function declarations */
/* Linear solver: GESV (void return, int* info output) */
extern void cblas_dgesv(int n, int nrhs, double *a, int lda, int *ipiv,
                        double *b, int ldb, int *info);
extern void cblas_sgesv(int n, int nrhs, float  *a, int lda, int *ipiv,
                        float  *b, int ldb, int *info);

/* Cholesky: POTRF (int return=info; uplo: 121=Upper, 122=Lower) */
extern int cblas_dpotrf(int layout, int uplo, int n, double *a, int lda);
extern int cblas_spotrf(int layout, int uplo, int n, float  *a, int lda);

/* General eigenvalue: GEEV (int return=info; no work/lwork needed) */
extern int cblas_dgeev(int layout, char jobvl, char jobvr, int n,
                       double *a, int lda, double *wr, double *wi,
                       double *vl, int ldvl, double *vr, int ldvr);

/* Complex Hermitian solvers: CHESV / ZHESV */
extern void cblas_chesv(char uplo, int n, int nrhs,
                        float _Complex *a, int lda, int *ipiv,
                        float _Complex *b, int ldb,
                        float _Complex *work, int *lwork, int *info);
extern void cblas_zhesv(char uplo, int n, int nrhs,
                        double _Complex *a, int lda, int *ipiv,
                        double _Complex *b, int ldb,
                        double _Complex *work, int *lwork, int *info);

/* Complex tridiagonal solvers: CGTSV / ZGTSV */
extern void cblas_cgtsv(int n, int nrhs,
                        float _Complex *dl, float _Complex *d, float _Complex *du,
                        float _Complex *b, int ldb, int *info);
extern void cblas_zgtsv(int n, int nrhs,
                        double _Complex *dl, double _Complex *d, double _Complex *du,
                        double _Complex *b, int ldb, int *info);

/* Complex symmetric solvers: CSYSV / ZSYSV */
extern void cblas_csysv(char uplo, int n, int nrhs,
                        float _Complex *a, int lda, int *ipiv,
                        float _Complex *b, int ldb,
                        float _Complex *work, int *lwork, int *info);
extern void cblas_zsysv(char uplo, int n, int nrhs,
                        double _Complex *a, int lda, int *ipiv,
                        double _Complex *b, int ldb,
                        double _Complex *work, int *lwork, int *info);

/* Test GESV - Linear system solver */
static void test_gesv_operations(void) {
    TEST_SUITE("LAPACK Drivers - GESV (Linear System Solver)");

    TEST_CASE("DGESV: Solve Ax = b (2x2 system)");
    {
        int n = 2, nrhs = 1, lda = 2, ldb = 2, info;
        int ipiv[2];
        double a[] = {1.0, 3.0, 2.0, 4.0};
        double b[] = {5.0, 11.0};
        double expected[] = {1.0, 2.0};

        cblas_dgesv(n, nrhs, a, lda, ipiv, b, ldb, &info);

        ASSERT_EQ_INT(info, 0, "DGESV returns INFO=0 (success)");
        ASSERT_TRUE(compare_double_array(b, expected, n, 1e-14), "DGESV solution correct");
    }

    TEST_CASE("SGESV: Single precision linear system solver");
    {
        int n = 2, nrhs = 1, lda = 2, ldb = 2, info;
        int ipiv[2];
        float a[] = {2.0f, 1.0f, 1.0f, 2.0f};
        float b[] = {5.0f, 5.0f};
        /* Solution: x = [5/3, 5/3] ≈ [1.667, 1.667] */
        float expected[] = {5.0f/3.0f, 5.0f/3.0f};

        cblas_sgesv(n, nrhs, a, lda, ipiv, b, ldb, &info);

        ASSERT_EQ_INT(info, 0, "SGESV returns INFO=0");
        ASSERT_TRUE(compare_float_array(b, expected, n, 1e-5f), "SGESV solution");
    }
}

/* Test POTRF - Cholesky factorization */
static void test_potrf_operations(void) {
    TEST_SUITE("LAPACK Drivers - POTRF (Cholesky Factorization)");

    TEST_CASE("DPOTRF: Cholesky factorization (2x2 SPD matrix)");
    {
        int n = 2, lda = 2;
        int uplo = 122; /* CblasLower (122) */
        /* dpotrf_ref uses ROW-MAJOR indexing.
         * SPD matrix A = [[4,2],[2,3]] in row-major with lower-triangle:
         * a[0]=A[0][0]=4, a[1]=A[0][1]=0 (upper unused), a[2]=A[1][0]=2, a[3]=A[1][1]=3
         * Expected Cholesky L: L[0][0]=sqrt(4)=2, L[1][0]=2/2=1, L[1][1]=sqrt(2)
         * Row-major result: a[0]=2, a[2]=1 */
        double a[] = {4.0, 0.0, 2.0, 3.0};

        int info = cblas_dpotrf(0, uplo, n, a, lda);

        ASSERT_EQ_INT(info, 0, "DPOTRF successful factorization");
        ASSERT_EQ_DBL(a[0], 2.0, 1e-14, "DPOTRF a[0]=sqrt(4)=2");
        ASSERT_EQ_DBL(a[2], 1.0, 1e-14, "DPOTRF a[2]=L[1][0]=2/2=1");
    }
}

/* Test GEEV - Eigenvalue decomposition */
static void test_geev_operations(void) {
    TEST_SUITE("LAPACK Drivers - GEEV (Eigenvalue Decomposition)");

    TEST_CASE("DGEEV: Compute eigenvalues of rotation matrix");
    {
        int n = 2, ldvl = 2, ldvr = 2;
        /* A = [[0, 1], [-1, 0]] stored column-major:
         * a[0]=0, a[1]=-1, a[2]=1, a[3]=0 */
        double a[] = {0.0, -1.0, 1.0, 0.0};
        double wr[2], wi[2];   /* real + imag parts of eigenvalues */
        double vl[4], vr[4];

        int info = cblas_dgeev(0, 'V', 'V', n, a, n, wr, wi, vl, ldvl, vr, ldvr);

        ASSERT_EQ_INT(info, 0, "DGEEV successful computation");
        /* Eigenvalues should be ±i: real parts = 0, imag parts = ±1 */
        ASSERT_EQ_DBL(wr[0] + wr[1], 0.0, 1e-13, "DGEEV eigenvalue real parts sum to 0");
        ASSERT_TRUE(fabs(wi[0]) > 0.99 && fabs(wi[0]) < 1.01, "DGEEV eigenvalue imag |part|≈1");
    }
}

/* Test HESV (complex Hermitian solve) and GTSV (complex tridiagonal solve) */
static void test_hesv_gtsv_operations(void) {
    TEST_SUITE("LAPACK Drivers - CHESV/ZHESV/CGTSV/ZGTSV");

    /* ===== CGTSV: 2x2 diagonal complex tridiagonal ===== */
    TEST_CASE("CGTSV n=2: diag tridiagonal dl=0 du=0 d=[2,2], b=[4+2i,6]");
    {
        float _Complex d[2]  = { MAKE_CFLOAT(2.0f, 0.0f), MAKE_CFLOAT(2.0f, 0.0f) };
        float _Complex dl[1] = { MAKE_CFLOAT(0.0f, 0.0f) };
        float _Complex du[1] = { MAKE_CFLOAT(0.0f, 0.0f) };
        float _Complex b[2]  = { MAKE_CFLOAT(4.0f, 2.0f), MAKE_CFLOAT(6.0f, 0.0f) };
        int info = 0;
        cblas_cgtsv(2, 1, dl, d, du, b, 2, &info);
        ASSERT_EQ_INT(info, 0, "CGTSV n=2 info==0");
        /* x = b ./ diag = [2+i, 3] */
        ASSERT_TRUE(cabsf(b[0] - MAKE_CFLOAT(2.0f, 1.0f)) < 1e-5f, "CGTSV: x[0]=2+i");
        ASSERT_TRUE(cabsf(b[1] - MAKE_CFLOAT(3.0f, 0.0f)) < 1e-5f, "CGTSV: x[1]=3");
    }

    TEST_CASE("CGTSV n=3: tridiagonal d=[4,4,4] dl=[1,1] du=[1,1], b=[6+6i,...]");
    {
        /* A = [[4,1,0],[1,4,1],[0,1,4]], rhs = [6+6i, 6+6i, 6+6i]
         * Solving 4x0+x1=6+6i, x0+4x1+x2=6+6i, x1+4x2=6+6i with x0=x2 by symmetry:
         *   x0*(–7) = –9–9i → x0 = (9/7)(1+i), x1 = (6/7)(1+i) */
        float _Complex d[3]  = { MAKE_CFLOAT(4.0f, 0.0f), MAKE_CFLOAT(4.0f, 0.0f), MAKE_CFLOAT(4.0f, 0.0f) };
        float _Complex dl[2] = { MAKE_CFLOAT(1.0f, 0.0f), MAKE_CFLOAT(1.0f, 0.0f) };
        float _Complex du[2] = { MAKE_CFLOAT(1.0f, 0.0f), MAKE_CFLOAT(1.0f, 0.0f) };
        float _Complex b[3]  = { MAKE_CFLOAT(6.0f, 6.0f), MAKE_CFLOAT(6.0f, 6.0f), MAKE_CFLOAT(6.0f, 6.0f) };
        int info = 0;
        cblas_cgtsv(3, 1, dl, d, du, b, 3, &info);
        ASSERT_EQ_INT(info, 0, "CGTSV n=3 info==0");
        ASSERT_TRUE(cabsf(b[0] - MAKE_CFLOAT(9.0f/7.0f, 9.0f/7.0f)) < 1e-4f, "CGTSV n=3: x[0]=(9/7)(1+i)");
        ASSERT_TRUE(cabsf(b[1] - MAKE_CFLOAT(6.0f/7.0f, 6.0f/7.0f)) < 1e-4f, "CGTSV n=3: x[1]=(6/7)(1+i)");
        ASSERT_TRUE(cabsf(b[2] - MAKE_CFLOAT(9.0f/7.0f, 9.0f/7.0f)) < 1e-4f, "CGTSV n=3: x[2]=(9/7)(1+i)");
    }

    TEST_CASE("CGTSV n=0: trivial case");
    {
        int info = 99;
        cblas_cgtsv(0, 1, NULL, NULL, NULL, NULL, 1, &info);
        ASSERT_EQ_INT(info, 0, "CGTSV n=0: info==0");
    }

    /* ===== ZGTSV: 2x2 diagonal complex double tridiagonal ===== */
    TEST_CASE("ZGTSV n=2: diag tridiagonal d=[3,5], b=[6+3i,10+5i]");
    {
        double _Complex d[2]  = { MAKE_CDOUBLE(3.0, 0.0), MAKE_CDOUBLE(5.0, 0.0) };
        double _Complex dl[1] = { MAKE_CDOUBLE(0.0, 0.0) };
        double _Complex du[1] = { MAKE_CDOUBLE(0.0, 0.0) };
        double _Complex b[2]  = { MAKE_CDOUBLE(6.0, 3.0), MAKE_CDOUBLE(10.0, 5.0) };
        int info = 0;
        cblas_zgtsv(2, 1, dl, d, du, b, 2, &info);
        ASSERT_EQ_INT(info, 0, "ZGTSV n=2 info==0");
        /* x = [(6+3i)/3, (10+5i)/5] = [2+i, 2+i] */
        ASSERT_TRUE(cabs(b[0] - MAKE_CDOUBLE(2.0, 1.0)) < 1e-12, "ZGTSV: x[0]=2+i");
        ASSERT_TRUE(cabs(b[1] - MAKE_CDOUBLE(2.0, 1.0)) < 1e-12, "ZGTSV: x[1]=2+i");
    }

    /* ===== CHESV: 2x2 diagonal Hermitian (upper storage) ===== */
    TEST_CASE("CHESV uplo=U: diag A=[4,9], b=[8+4i,18]");
    {
        /* Note: chetrs_ref uses row-major b[i*ldb+col], so with n=2, ldb=2, nrhs=1:
         *   RHS row 0 is at b[0], row 1 is at b[2]. Allocate 2*ldb=4 elements. */
        float _Complex a[4] = {
            MAKE_CFLOAT(4.0f, 0.0f), MAKE_CFLOAT(0.0f, 0.0f),
            MAKE_CFLOAT(0.0f, 0.0f), MAKE_CFLOAT(9.0f, 0.0f)
        };
        int ipiv[2];
        float _Complex b[4] = {
            MAKE_CFLOAT(8.0f, 4.0f), MAKE_CFLOAT(0.0f, 0.0f),   /* row 0 rhs & padding */
            MAKE_CFLOAT(18.0f, 0.0f), MAKE_CFLOAT(0.0f, 0.0f)   /* row 1 rhs & padding */
        };
        int lwork = 64;
        float _Complex work[64];
        int info = 0;
        cblas_chesv('U', 2, 1, a, 2, ipiv, b, 2, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "CHESV: info==0");
        /* x = [(8+4i)/4, 18/9] = [2+i, 2]. Results at b[0*2+0]=b[0] and b[1*2+0]=b[2]. */
        ASSERT_TRUE(cabsf(b[0] - MAKE_CFLOAT(2.0f, 1.0f)) < 1e-5f, "CHESV: x[0]=2+i");
        ASSERT_TRUE(cabsf(b[2] - MAKE_CFLOAT(2.0f, 0.0f)) < 1e-5f, "CHESV: x[1]=2 (at b[2])");
    }

    TEST_CASE("CHESV n=1: a=[4], b=[8+4i]");
    {
        /* n=1: b[0*1+0]=b[0]. ldb=1 is fine (ldb>=n=1 passes check). */
        float _Complex a[1] = { MAKE_CFLOAT(4.0f, 0.0f) };
        int ipiv[1];
        float _Complex b[1] = { MAKE_CFLOAT(8.0f, 4.0f) };
        int lwork = 4;
        float _Complex work[4];
        int info = 0;
        cblas_chesv('U', 1, 1, a, 1, ipiv, b, 1, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "CHESV n=1: info==0");
        ASSERT_TRUE(cabsf(b[0] - MAKE_CFLOAT(2.0f, 1.0f)) < 1e-5f, "CHESV n=1: x=2+i");
    }

    /* ===== ZHESV: 2x2 diagonal Hermitian double ===== */
    TEST_CASE("ZHESV uplo=U: diag A=[4,16], b=[4+8i,48]");
    {
        /* Note: zhetrs_ref uses row-major b[i*ldb+col], so result at b[i*ldb+0]. */
        double _Complex a[4] = {
            MAKE_CDOUBLE(4.0, 0.0), MAKE_CDOUBLE(0.0, 0.0),
            MAKE_CDOUBLE(0.0, 0.0), MAKE_CDOUBLE(16.0, 0.0)
        };
        int ipiv[2];
        double _Complex b[4] = {
            MAKE_CDOUBLE(4.0, 8.0),   MAKE_CDOUBLE(0.0, 0.0),   /* row 0, padding */
            MAKE_CDOUBLE(48.0, 0.0),  MAKE_CDOUBLE(0.0, 0.0)    /* row 1, padding */
        };
        int lwork = 64;
        double _Complex work[64];
        int info = 0;
        cblas_zhesv('U', 2, 1, a, 2, ipiv, b, 2, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "ZHESV: info==0");
        /* x = [(4+8i)/4, 48/16] = [1+2i, 3]. Results at b[0] and b[2]. */
        ASSERT_TRUE(cabs(b[0] - MAKE_CDOUBLE(1.0, 2.0)) < 1e-12, "ZHESV: x[0]=1+2i");
        ASSERT_TRUE(cabs(b[2] - MAKE_CDOUBLE(3.0, 0.0)) < 1e-12, "ZHESV: x[1]=3 (at b[2])");
    }
}

/* Test CSYSV (complex symmetric solve) and ZSYSV (double complex symmetric solve) */
static void test_sysv_complex_operations(void) {
    TEST_SUITE("LAPACK Drivers - CSYSV/ZSYSV (Complex Symmetric)");

    /* ===== CSYSV: 2x2 diagonal complex symmetric ===== */
    TEST_CASE("CSYSV uplo=U: diag A=[4+0i,9+0i], b=[8+4i,18]");
    {
        /* Note: csytrs_ref uses row-major b[i*ldb+col].
         * With n=2, ldb=2, nrhs=1: row 0 at b[0], row 1 at b[2]. */
        float _Complex a[4] = {
            MAKE_CFLOAT(4.0f, 0.0f), MAKE_CFLOAT(0.0f, 0.0f),
            MAKE_CFLOAT(0.0f, 0.0f), MAKE_CFLOAT(9.0f, 0.0f)
        };
        int ipiv[2];
        float _Complex b[4] = {
            MAKE_CFLOAT(8.0f, 4.0f),  MAKE_CFLOAT(0.0f, 0.0f),
            MAKE_CFLOAT(18.0f, 0.0f), MAKE_CFLOAT(0.0f, 0.0f)
        };
        int lwork = 64;
        float _Complex work[64];
        int info = 0;
        cblas_csysv('U', 2, 1, a, 2, ipiv, b, 2, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "CSYSV: info==0");
        /* x[0]=(8+4i)/4=2+i, x[1]=18/9=2. Row-major: b[0]=x[0], b[2]=x[1]. */
        ASSERT_TRUE(cabsf(b[0] - MAKE_CFLOAT(2.0f, 1.0f)) < 1e-5f, "CSYSV: x[0]=2+i");
        ASSERT_TRUE(cabsf(b[2] - MAKE_CFLOAT(2.0f, 0.0f)) < 1e-5f, "CSYSV: x[1]=2 (at b[2])");
    }

    TEST_CASE("CSYSV n=1: a=[3+1i], b=[3+1i]");
    {
        float _Complex a[1] = { MAKE_CFLOAT(3.0f, 1.0f) };
        int ipiv[1];
        float _Complex b[1] = { MAKE_CFLOAT(3.0f, 1.0f) };
        int lwork = 4;
        float _Complex work[4];
        int info = 0;
        cblas_csysv('U', 1, 1, a, 1, ipiv, b, 1, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "CSYSV n=1: info==0");
        /* x = (3+i)/(3+i) = 1+0i */
        ASSERT_TRUE(cabsf(b[0] - MAKE_CFLOAT(1.0f, 0.0f)) < 1e-5f, "CSYSV n=1: x=1");
    }

    /* ===== ZSYSV: 2x2 diagonal double complex symmetric ===== */
    TEST_CASE("ZSYSV uplo=U: diag A=[4+0i,16+0i], b=[4+8i,48]");
    {
        double _Complex a[4] = {
            MAKE_CDOUBLE(4.0, 0.0), MAKE_CDOUBLE(0.0, 0.0),
            MAKE_CDOUBLE(0.0, 0.0), MAKE_CDOUBLE(16.0, 0.0)
        };
        int ipiv[2];
        double _Complex b[4] = {
            MAKE_CDOUBLE(4.0, 8.0),   MAKE_CDOUBLE(0.0, 0.0),
            MAKE_CDOUBLE(48.0, 0.0),  MAKE_CDOUBLE(0.0, 0.0)
        };
        int lwork = 64;
        double _Complex work[64];
        int info = 0;
        cblas_zsysv('U', 2, 1, a, 2, ipiv, b, 2, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "ZSYSV: info==0");
        /* x = [(4+8i)/4, 48/16] = [1+2i, 3] */
        ASSERT_TRUE(cabs(b[0] - MAKE_CDOUBLE(1.0, 2.0)) < 1e-12, "ZSYSV: x[0]=1+2i");
        ASSERT_TRUE(cabs(b[2] - MAKE_CDOUBLE(3.0, 0.0)) < 1e-12, "ZSYSV: x[1]=3 (at b[2])");
    }
}

int main(int argc, char **argv) {
    (void)argc; (void)argv;
    printf("========================================\n");
    printf("LAPACK Driver Routines Test Suite\n");
    printf("========================================\n");

    srand(42);

    test_gesv_operations();
    test_potrf_operations();
    test_geev_operations();
    test_hesv_gtsv_operations();
    test_sysv_complex_operations();

    print_test_summary("LAPACK Drivers");

    return (global_stats.failed_tests > 0) ? 1 : 0;
}
