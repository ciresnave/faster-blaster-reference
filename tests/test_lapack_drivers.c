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

/* Cholesky solvers: SPOSV / DPOSV / CPOSV / ZPOSV */
extern void cblas_sposv(char uplo, int n, int nrhs, float *a, int lda, float *b, int ldb, int *info);
extern void cblas_dposv(char uplo, int n, int nrhs, double *a, int lda, double *b, int ldb, int *info);
extern void cblas_cposv(char uplo, int n, int nrhs, float _Complex *a, int lda, float _Complex *b, int ldb, int *info);
extern void cblas_zposv(char uplo, int n, int nrhs, double _Complex *a, int lda, double _Complex *b, int ldb, int *info);

/* Tridiagonal PD solvers: SPTSV / DPTSV / CPTSV / ZPTSV */
extern void cblas_sptsv(int n, int nrhs, float *d, float *e, float *b, int ldb, int *info);
extern void cblas_dptsv(int n, int nrhs, double *d, double *e, double *b, int ldb, int *info);
extern void cblas_cptsv(int n, int nrhs, float *d, float _Complex *e, float _Complex *b, int ldb, int *info);
extern void cblas_zptsv(int n, int nrhs, double *d, double _Complex *e, double _Complex *b, int ldb, int *info);

/* Banded Cholesky solvers: SPBSV / DPBSV / CPBSV / ZPBSV */
extern void cblas_spbsv(char uplo, int n, int kd, int nrhs, float *ab, int ldab, float *b, int ldb, int *info);
extern void cblas_dpbsv(char uplo, int n, int kd, int nrhs, double *ab, int ldab, double *b, int ldb, int *info);
extern void cblas_cpbsv(char uplo, int n, int kd, int nrhs, float _Complex *ab, int ldab, float _Complex *b, int ldb, int *info);
extern void cblas_zpbsv(char uplo, int n, int kd, int nrhs, double _Complex *ab, int ldab, double _Complex *b, int ldb, int *info);

/* Packed Cholesky solvers: SPPSV / DPPSV / CPPSV / ZPPSV */
extern void cblas_sppsv(char uplo, int n, int nrhs, float *ap, float *b, int ldb, int *info);
extern void cblas_dppsv(char uplo, int n, int nrhs, double *ap, double *b, int ldb, int *info);
extern void cblas_cppsv(char uplo, int n, int nrhs, float _Complex *ap, float _Complex *b, int ldb, int *info);
extern void cblas_zppsv(char uplo, int n, int nrhs, double _Complex *ap, double _Complex *b, int ldb, int *info);

/* Symmetric/Hermitian eigenvalue: SSYEV/DSYEV (int uplo: 121=Upper, 122=Lower) */
extern int cblas_ssyev(int layout, char jobz, int uplo, int n, float *a, int lda, float *w);
extern int cblas_dsyev(int layout, char jobz, int uplo, int n, double *a, int lda, double *w);
extern int cblas_cheev(int layout, char jobz, int uplo, int n, float _Complex *a, int lda, float *w);
extern int cblas_zheev(int layout, char jobz, int uplo, int n, double _Complex *a, int lda, double *w);

/* SVD: SGESVD/DGESVD (superb is ignored by reference impl) */
extern int cblas_sgesvd(int layout, char jobu, char jobvt, int m, int n, float *a, int lda, float *s, float *u, int ldu,
                        float *vt, int ldvt, float *superb);
extern int cblas_dgesvd(int layout, char jobu, char jobvt, int m, int n, double *a, int lda, double *s, double *u,
                        int ldu, double *vt, int ldvt, double *superb);

/* Divide-and-conquer SVD: SGESDD/DGESDD */
extern int cblas_sgesdd(int layout, char jobz, int m, int n, float *a, int lda, float *s, float *u, int ldu, float *vt,
                        int ldvt);
extern int cblas_dgesdd(int layout, char jobz, int m, int n, double *a, int lda, double *s, double *u, int ldu,
                        double *vt, int ldvt);

/* Least-squares QR solver: SGELS/DGELS (lives in auxiliary wrappers) */
extern void cblas_sgels(char trans, int m, int n, int nrhs, float *a, int lda, float *b, int ldb, float *work,
                        int lwork, int *info);
extern void cblas_dgels(char trans, int m, int n, int nrhs, double *a, int lda, double *b, int ldb, double *work,
                        int lwork, int *info);

/* Banded general linear solvers: SGBSV/DGBSV */
extern void cblas_sgbsv(int n, int kl, int ku, int nrhs, float *ab, int ldab, int *ipiv, float *b, int ldb, int *info);
extern void cblas_dgbsv(int n, int kl, int ku, int nrhs, double *ab, int ldab, int *ipiv, double *b, int ldb,
                        int *info);

/* General eigenvalue: SGEEV (single precision, no work needed in CBLAS wrapper) */
extern int cblas_sgeev(int layout, char jobvl, char jobvr, int n,
                       float *a, int lda, float *wr, float *wi,
                       float *vl, int ldvl, float *vr, int ldvr);

/* Generalized symmetric/Hermitian eigenvalue: SSYGV/DSYGV/CHEGV/ZHEGV */
extern int cblas_ssygv(int layout, int itype, char jobz, int uplo, int n,
                       float *a, int lda, float *b, int ldb, float *w);
extern int cblas_dsygv(int layout, int itype, char jobz, int uplo, int n,
                       double *a, int lda, double *b, int ldb, double *w);
extern int cblas_chegv(int layout, int itype, char jobz, int uplo, int n,
                       float _Complex *a, int lda, float _Complex *b, int ldb, float *w);
extern int cblas_zhegv(int layout, int itype, char jobz, int uplo, int n,
                       double _Complex *a, int lda, double _Complex *b, int ldb, double *w);

/* Complex banded solvers: CGBSV/ZGBSV */
extern void cblas_cgbsv(int n, int kl, int ku, int nrhs,
                        float _Complex *ab, int ldab, int *ipiv,
                        float _Complex *b, int ldb, int *info);
extern void cblas_zgbsv(int n, int kl, int ku, int nrhs,
                        double _Complex *ab, int ldab, int *ipiv,
                        double _Complex *b, int ldb, int *info);

/* Complex SVD: CGESVD/ZGESVD */
extern int cblas_cgesvd(int layout, char jobu, char jobvt, int m, int n,
                        float _Complex *a, int lda, float *s,
                        float _Complex *u, int ldu, float _Complex *vt, int ldvt, float *superb);
extern int cblas_zgesvd(int layout, char jobu, char jobvt, int m, int n,
                        double _Complex *a, int lda, double *s,
                        double _Complex *u, int ldu, double _Complex *vt, int ldvt, double *superb);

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

/* -----------------------------------------------------------------------
 * Tests for POSV / PTSV / PBSV / PPSV (Cholesky-based solvers)
 * ----------------------------------------------------------------------- */
static void test_posv_ptsv_pbsv_ppsv_operations(void) {

    /* ===== SPOSV: 2x2 SPD upper, A=[[4,2],[2,3]], b=[1,1] ===== */
    TEST_CASE("SPOSV uplo=U: A=[[4,2],[2,3]], b=[1,1] => x=[0.125,0.25]");
    {
        /* Row-major upper triangular: A(0,0)=4, A(0,1)=2, A(1,1)=3 */
        float a[4] = { 4.0f, 2.0f, 0.0f, 3.0f };
        /* Row-major b: b[i*ldb+j], i=row, j=rhs-col; ldb=2 so row0=b[0], row1=b[2] */
        float b[4] = { 1.0f, 0.0f, 1.0f, 0.0f };
        int info = 0;
        cblas_sposv('U', 2, 1, a, 2, b, 2, &info);
        ASSERT_EQ_INT(info, 0, "SPOSV: info==0");
        ASSERT_TRUE(fabsf(b[0] - 0.125f) < 1e-5f, "SPOSV: x[0]=0.125");
        ASSERT_TRUE(fabsf(b[2] - 0.25f)  < 1e-5f, "SPOSV: x[1]=0.25");
    }

    /* ===== DPOSV: same 2x2 SPD, double precision ===== */
    TEST_CASE("DPOSV uplo=U: A=[[4,2],[2,3]], b=[1,1] => x=[0.125,0.25]");
    {
        /* Row-major upper triangular: A(0,0)=4, A(0,1)=2, A(1,1)=3 */
        double a[4] = { 4.0, 2.0, 0.0, 3.0 };
        /* Row-major b: b[i*ldb+j]; ldb=2 so row0=b[0], row1=b[2] */
        double b[4] = { 1.0, 0.0, 1.0, 0.0 };
        int info = 0;
        cblas_dposv('U', 2, 1, a, 2, b, 2, &info);
        ASSERT_EQ_INT(info, 0, "DPOSV: info==0");
        ASSERT_TRUE(fabs(b[0] - 0.125) < 1e-12, "DPOSV: x[0]=0.125");
        ASSERT_TRUE(fabs(b[2] - 0.25)  < 1e-12, "DPOSV: x[1]=0.25");
    }

    /* ===== CPOSV: 2x2 HPD diagonal, A=[[4,0],[0,9]], b=[8+0i,18+0i] ===== */
    TEST_CASE("CPOSV uplo=U: diag A=[4,9], b=[8,18] => x=[2,2]");
    {
        /* Row-major upper: diagonal matrix same in both layouts */
        float _Complex a[4] = {
            MAKE_CFLOAT(4.0f, 0.0f), MAKE_CFLOAT(0.0f, 0.0f),
            MAKE_CFLOAT(0.0f, 0.0f), MAKE_CFLOAT(9.0f, 0.0f)
        };
        /* Row-major b: ldb=2 so row0=b[0], row1=b[2] */
        float _Complex b[4] = {
            MAKE_CFLOAT(8.0f, 0.0f), MAKE_CFLOAT(0.0f, 0.0f),
            MAKE_CFLOAT(18.0f, 0.0f), MAKE_CFLOAT(0.0f, 0.0f)
        };
        int info = 0;
        cblas_cposv('U', 2, 1, a, 2, b, 2, &info);
        ASSERT_EQ_INT(info, 0, "CPOSV: info==0");
        ASSERT_TRUE(cabsf(b[0] - MAKE_CFLOAT(2.0f, 0.0f)) < 1e-5f, "CPOSV: x[0]=2");
        ASSERT_TRUE(cabsf(b[2] - MAKE_CFLOAT(2.0f, 0.0f)) < 1e-5f, "CPOSV: x[1]=2");
    }

    /* ===== ZPOSV: 2x2 HPD diagonal, double complex ===== */
    TEST_CASE("ZPOSV uplo=U: diag A=[4,9], b=[8,18] => x=[2,2]");
    {
        /* Row-major upper: diagonal matrix same in both layouts */
        double _Complex a[4] = {
            MAKE_CDOUBLE(4.0, 0.0), MAKE_CDOUBLE(0.0, 0.0),
            MAKE_CDOUBLE(0.0, 0.0), MAKE_CDOUBLE(9.0, 0.0)
        };
        /* Row-major b: ldb=2 so row0=b[0], row1=b[2] */
        double _Complex b[4] = {
            MAKE_CDOUBLE(8.0, 0.0), MAKE_CDOUBLE(0.0, 0.0),
            MAKE_CDOUBLE(18.0, 0.0), MAKE_CDOUBLE(0.0, 0.0)
        };
        int info = 0;
        cblas_zposv('U', 2, 1, a, 2, b, 2, &info);
        ASSERT_EQ_INT(info, 0, "ZPOSV: info==0");
        ASSERT_TRUE(cabs(b[0] - MAKE_CDOUBLE(2.0, 0.0)) < 1e-12, "ZPOSV: x[0]=2");
        ASSERT_TRUE(cabs(b[2] - MAKE_CDOUBLE(2.0, 0.0)) < 1e-12, "ZPOSV: x[1]=2");
    }

    /* ===== SPTSV: 3x3 tridiag d=[2,2,2], e=[1,1], b=[1,1,1] => x=[0.5,0,0.5] ===== */
    TEST_CASE("SPTSV: d=[2,2,2], e=[1,1], b=[1,1,1] => x=[0.5,0,0.5]");
    {
        float d[3] = { 2.0f, 2.0f, 2.0f };
        float e[2] = { 1.0f, 1.0f };
        float b[3] = { 1.0f, 1.0f, 1.0f };
        int info = 0;
        cblas_sptsv(3, 1, d, e, b, 3, &info);
        ASSERT_EQ_INT(info, 0, "SPTSV: info==0");
        ASSERT_TRUE(fabsf(b[0] - 0.5f) < 1e-5f, "SPTSV: x[0]=0.5");
        ASSERT_TRUE(fabsf(b[1] - 0.0f) < 1e-5f, "SPTSV: x[1]=0");
        ASSERT_TRUE(fabsf(b[2] - 0.5f) < 1e-5f, "SPTSV: x[2]=0.5");
    }

    /* ===== DPTSV: same 3x3 tridiag, double precision ===== */
    TEST_CASE("DPTSV: d=[2,2,2], e=[1,1], b=[1,1,1] => x=[0.5,0,0.5]");
    {
        double d[3] = { 2.0, 2.0, 2.0 };
        double e[2] = { 1.0, 1.0 };
        double b[3] = { 1.0, 1.0, 1.0 };
        int info = 0;
        cblas_dptsv(3, 1, d, e, b, 3, &info);
        ASSERT_EQ_INT(info, 0, "DPTSV: info==0");
        ASSERT_TRUE(fabs(b[0] - 0.5) < 1e-12, "DPTSV: x[0]=0.5");
        ASSERT_TRUE(fabs(b[1] - 0.0) < 1e-12, "DPTSV: x[1]=0");
        ASSERT_TRUE(fabs(b[2] - 0.5) < 1e-12, "DPTSV: x[2]=0.5");
    }

    /* ===== CPTSV: 2x2 Hermitian tridiag d=[2,2], e=[1+0i], b=[1,1] ===== */
    TEST_CASE("CPTSV: d=[2,2], e=[1], b=[1+0i,1+0i] => x=[0.5,0.5] (2x2 diagonal blocks)");
    {
        /* 2x2: [[2,1],[1,2]], b=[1,1] -> x[0]=x[1]=0.333... wait:
           2x + y = 1, x + 2y = 1 => x = y = 1/3 */
        float d[2] = { 2.0f, 2.0f };
        float _Complex e[1] = { MAKE_CFLOAT(1.0f, 0.0f) };
        float _Complex b[2] = { MAKE_CFLOAT(1.0f, 0.0f), MAKE_CFLOAT(1.0f, 0.0f) };
        int info = 0;
        cblas_cptsv(2, 1, d, e, b, 2, &info);
        ASSERT_EQ_INT(info, 0, "CPTSV: info==0");
        ASSERT_TRUE(cabsf(b[0] - MAKE_CFLOAT(1.0f/3.0f, 0.0f)) < 1e-5f, "CPTSV: x[0]=1/3");
        ASSERT_TRUE(cabsf(b[1] - MAKE_CFLOAT(1.0f/3.0f, 0.0f)) < 1e-5f, "CPTSV: x[1]=1/3");
    }

    /* ===== ZPTSV: 2x2 Hermitian tridiag, double complex ===== */
    TEST_CASE("ZPTSV: d=[2,2], e=[1+0i], b=[1,1] => x=[1/3, 1/3]");
    {
        double d[2] = { 2.0, 2.0 };
        double _Complex e[1] = { MAKE_CDOUBLE(1.0, 0.0) };
        double _Complex b[2] = { MAKE_CDOUBLE(1.0, 0.0), MAKE_CDOUBLE(1.0, 0.0) };
        int info = 0;
        cblas_zptsv(2, 1, d, e, b, 2, &info);
        ASSERT_EQ_INT(info, 0, "ZPTSV: info==0");
        ASSERT_TRUE(cabs(b[0] - MAKE_CDOUBLE(1.0/3.0, 0.0)) < 1e-12, "ZPTSV: x[0]=1/3");
        ASSERT_TRUE(cabs(b[1] - MAKE_CDOUBLE(1.0/3.0, 0.0)) < 1e-12, "ZPTSV: x[1]=1/3");
    }

    /* ===== SPBSV: 3x3 upper-banded tridiag, kd=1, same T as SPTSV ===== */
    /* Upper banded storage (ldab=2): AB[0,j]=superdiag entry, AB[1,j]=diag entry */
    TEST_CASE("SPBSV uplo=U: 3x3 tridiag d=[2,2,2] kd=1, b=[1,1,1] => x=[0.5,0,0.5]");
    {
        /* AB column-major, ldab=2: col0=[*,2], col1=[1,2], col2=[1,2] */
        float ab[6] = { 0.0f, 2.0f,  1.0f, 2.0f,  1.0f, 2.0f };
        float b[3]  = { 1.0f, 1.0f, 1.0f };
        int info = 0;
        cblas_spbsv('U', 3, 1, 1, ab, 2, b, 3, &info);
        ASSERT_EQ_INT(info, 0, "SPBSV: info==0");
        ASSERT_TRUE(fabsf(b[0] - 0.5f) < 1e-5f, "SPBSV: x[0]=0.5");
        ASSERT_TRUE(fabsf(b[1] - 0.0f) < 1e-5f, "SPBSV: x[1]=0");
        ASSERT_TRUE(fabsf(b[2] - 0.5f) < 1e-5f, "SPBSV: x[2]=0.5");
    }

    /* ===== DPBSV: same 3x3 banded, double precision ===== */
    TEST_CASE("DPBSV uplo=U: 3x3 tridiag kd=1, b=[1,1,1] => x=[0.5,0,0.5]");
    {
        double ab[6] = { 0.0, 2.0,  1.0, 2.0,  1.0, 2.0 };
        double b[3]  = { 1.0, 1.0, 1.0 };
        int info = 0;
        cblas_dpbsv('U', 3, 1, 1, ab, 2, b, 3, &info);
        ASSERT_EQ_INT(info, 0, "DPBSV: info==0");
        ASSERT_TRUE(fabs(b[0] - 0.5) < 1e-12, "DPBSV: x[0]=0.5");
        ASSERT_TRUE(fabs(b[1] - 0.0) < 1e-12, "DPBSV: x[1]=0");
        ASSERT_TRUE(fabs(b[2] - 0.5) < 1e-12, "DPBSV: x[2]=0.5");
    }

    /* ===== CPBSV: 2x2 Hermitian banded diagonal (kd=0) ===== */
    TEST_CASE("CPBSV uplo=U: 2x2 diag kd=0, A=[4,9], b=[8,18] => x=[2,2]");
    {
        /* kd=0 means diagonal only; AB[0,j]=A[j,j] (ldab=1) */
        float _Complex ab[2] = { MAKE_CFLOAT(4.0f, 0.0f), MAKE_CFLOAT(9.0f, 0.0f) };
        float _Complex b[2]  = { MAKE_CFLOAT(8.0f, 0.0f), MAKE_CFLOAT(18.0f, 0.0f) };
        int info = 0;
        cblas_cpbsv('U', 2, 0, 1, ab, 1, b, 2, &info);
        ASSERT_EQ_INT(info, 0, "CPBSV: info==0");
        ASSERT_TRUE(cabsf(b[0] - MAKE_CFLOAT(2.0f, 0.0f)) < 1e-5f, "CPBSV: x[0]=2");
        ASSERT_TRUE(cabsf(b[1] - MAKE_CFLOAT(2.0f, 0.0f)) < 1e-5f, "CPBSV: x[1]=2");
    }

    /* ===== ZPBSV: same 2x2 diagonal, double complex ===== */
    TEST_CASE("ZPBSV uplo=U: 2x2 diag kd=0, A=[4,9], b=[8,18] => x=[2,2]");
    {
        double _Complex ab[2] = { MAKE_CDOUBLE(4.0, 0.0), MAKE_CDOUBLE(9.0, 0.0) };
        double _Complex b[2]  = { MAKE_CDOUBLE(8.0, 0.0), MAKE_CDOUBLE(18.0, 0.0) };
        int info = 0;
        cblas_zpbsv('U', 2, 0, 1, ab, 1, b, 2, &info);
        ASSERT_EQ_INT(info, 0, "ZPBSV: info==0");
        ASSERT_TRUE(cabs(b[0] - MAKE_CDOUBLE(2.0, 0.0)) < 1e-12, "ZPBSV: x[0]=2");
        ASSERT_TRUE(cabs(b[1] - MAKE_CDOUBLE(2.0, 0.0)) < 1e-12, "ZPBSV: x[1]=2");
    }

    /* ===== SPPSV: 2x2 SPD packed upper, A=[[4,2],[2,3]], b=[1,1] ===== */
    /* Packed upper: AP[0]=A(0,0)=4, AP[1]=A(0,1)=2, AP[2]=A(1,1)=3 */
    TEST_CASE("SPPSV uplo=U: packed A=[[4,2],[2,3]], b=[1,1] => x=[0.125,0.25]");
    {
        float ap[3] = { 4.0f, 2.0f, 3.0f };
        float b[2]  = { 1.0f, 1.0f };
        int info = 0;
        cblas_sppsv('U', 2, 1, ap, b, 2, &info);
        ASSERT_EQ_INT(info, 0, "SPPSV: info==0");
        ASSERT_TRUE(fabsf(b[0] - 0.125f) < 1e-5f, "SPPSV: x[0]=0.125");
        ASSERT_TRUE(fabsf(b[1] - 0.25f)  < 1e-5f, "SPPSV: x[1]=0.25");
    }

    /* ===== DPPSV: same 2x2, double precision ===== */
    TEST_CASE("DPPSV uplo=U: packed A=[[4,2],[2,3]], b=[1,1] => x=[0.125,0.25]");
    {
        double ap[3] = { 4.0, 2.0, 3.0 };
        double b[2]  = { 1.0, 1.0 };
        int info = 0;
        cblas_dppsv('U', 2, 1, ap, b, 2, &info);
        ASSERT_EQ_INT(info, 0, "DPPSV: info==0");
        ASSERT_TRUE(fabs(b[0] - 0.125) < 1e-12, "DPPSV: x[0]=0.125");
        ASSERT_TRUE(fabs(b[1] - 0.25)  < 1e-12, "DPPSV: x[1]=0.25");
    }

    /* ===== CPPSV: 2x2 HPD diagonal packed, A=[4,0,9], b=[8,18] ===== */
    /* Packed upper diagonal: AP[0]=A(0,0), AP[1]=A(0,1)=0, AP[2]=A(1,1) */
    TEST_CASE("CPPSV uplo=U: packed diag A=[4,0,9], b=[8,18] => x=[2,2]");
    {
        float _Complex ap[3] = {
            MAKE_CFLOAT(4.0f, 0.0f),
            MAKE_CFLOAT(0.0f, 0.0f),
            MAKE_CFLOAT(9.0f, 0.0f)
        };
        float _Complex b[2] = { MAKE_CFLOAT(8.0f, 0.0f), MAKE_CFLOAT(18.0f, 0.0f) };
        int info = 0;
        cblas_cppsv('U', 2, 1, ap, b, 2, &info);
        ASSERT_EQ_INT(info, 0, "CPPSV: info==0");
        ASSERT_TRUE(cabsf(b[0] - MAKE_CFLOAT(2.0f, 0.0f)) < 1e-5f, "CPPSV: x[0]=2");
        ASSERT_TRUE(cabsf(b[1] - MAKE_CFLOAT(2.0f, 0.0f)) < 1e-5f, "CPPSV: x[1]=2");
    }

    /* ===== ZPPSV: 2x2 HPD diagonal packed, double complex ===== */
    TEST_CASE("ZPPSV uplo=U: packed diag A=[4,0,9], b=[8,18] => x=[2,2]");
    {
        double _Complex ap[3] = {
            MAKE_CDOUBLE(4.0, 0.0),
            MAKE_CDOUBLE(0.0, 0.0),
            MAKE_CDOUBLE(9.0, 0.0)
        };
        double _Complex b[2] = { MAKE_CDOUBLE(8.0, 0.0), MAKE_CDOUBLE(18.0, 0.0) };
        int info = 0;
        cblas_zppsv('U', 2, 1, ap, b, 2, &info);
        ASSERT_EQ_INT(info, 0, "ZPPSV: info==0");
        ASSERT_TRUE(cabs(b[0] - MAKE_CDOUBLE(2.0, 0.0)) < 1e-12, "ZPPSV: x[0]=2");
        ASSERT_TRUE(cabs(b[1] - MAKE_CDOUBLE(2.0, 0.0)) < 1e-12, "ZPPSV: x[1]=2");
    }
}

/* =========================================================
 * SYEV / HEEV — symmetric / Hermitian eigenvalue drivers
 * cblas_ssyev / cblas_dsyev / cblas_cheev / cblas_zheev
 * uplo: 121 = CblasUpper, 122 = CblasLower
 * Eigenvalues returned ascending in w[].
 * ========================================================= */
static void test_syev_heev_operations(void) {
    TEST_SUITE("LAPACK Drivers - SYEV/HEEV (Symmetric/Hermitian Eigenvalues)");

    /* 2x2 symmetric [[2,1],[1,2]]: eigenvalues 1 and 3
     * Column-major: a[0]=2, a[1]=1, a[2]=1, a[3]=2
     * Trace=4, det=3 → λ1+λ2=4, λ1*λ2=3 */

    TEST_CASE("SSYEV jobz='N': eigenvalues of [[2,1],[1,2]] => [1,3]");
    {
        float a[4] = {2.0f, 1.0f, 1.0f, 2.0f};
        float w[2] = {0.0f, 0.0f};
        int ret = cblas_ssyev(101, 'N', 121, 2, a, 2, w);
        ASSERT_EQ_INT(ret, 0, "SSYEV: info==0");
        ASSERT_TRUE(fabsf(w[0] - 1.0f) < 1e-5f, "SSYEV: w[0]=1.0");
        ASSERT_TRUE(fabsf(w[1] - 3.0f) < 1e-5f, "SSYEV: w[1]=3.0");
    }

    TEST_CASE("DSYEV jobz='N': eigenvalues of [[2,1],[1,2]] => [1,3]");
    {
        double a[4] = {2.0, 1.0, 1.0, 2.0};
        double w[2] = {0.0, 0.0};
        int ret = cblas_dsyev(101, 'N', 121, 2, a, 2, w);
        ASSERT_EQ_INT(ret, 0, "DSYEV: info==0");
        ASSERT_TRUE(fabs(w[0] - 1.0) < 1e-12, "DSYEV: w[0]=1.0");
        ASSERT_TRUE(fabs(w[1] - 3.0) < 1e-12, "DSYEV: w[1]=3.0");
    }

    TEST_CASE("DSYEV jobz='V': eigenvectors of [[2,1],[1,2]] orthonormal");
    {
        double a[4] = {2.0, 1.0, 1.0, 2.0};
        double w[2] = {0.0, 0.0};
        int ret = cblas_dsyev(101, 'V', 121, 2, a, 2, w);
        ASSERT_EQ_INT(ret, 0, "DSYEV-V: info==0");
        ASSERT_TRUE(fabs(w[0] - 1.0) < 1e-10, "DSYEV-V: w[0]=1.0");
        ASSERT_TRUE(fabs(w[1] - 3.0) < 1e-10, "DSYEV-V: w[1]=3.0");
        /* Eigenvectors in columns of a; check orthonormality */
        double norm0 = a[0] * a[0] + a[1] * a[1];
        double norm1 = a[2] * a[2] + a[3] * a[3];
        double dot = a[0] * a[2] + a[1] * a[3];
        ASSERT_TRUE(fabs(norm0 - 1.0) < 1e-10, "DSYEV-V: |v0|=1");
        ASSERT_TRUE(fabs(norm1 - 1.0) < 1e-10, "DSYEV-V: |v1|=1");
        ASSERT_TRUE(fabs(dot) < 1e-10, "DSYEV-V: v0.v1=0");
    }

    /* 3x3 symmetric diagonal: [[1,0,0],[0,2,0],[0,0,3]] → eigenvalues [1,2,3] */
    TEST_CASE("DSYEV jobz='N': diagonal 3x3 => eigenvalues [1,2,3]");
    {
        double a[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 3.0};
        double w[3] = {0.0, 0.0, 0.0};
        int ret = cblas_dsyev(101, 'N', 121, 3, a, 3, w);
        ASSERT_EQ_INT(ret, 0, "DSYEV 3x3: info==0");
        ASSERT_TRUE(fabs(w[0] - 1.0) < 1e-10, "DSYEV 3x3: w[0]=1");
        ASSERT_TRUE(fabs(w[1] - 2.0) < 1e-10, "DSYEV 3x3: w[1]=2");
        ASSERT_TRUE(fabs(w[2] - 3.0) < 1e-10, "DSYEV 3x3: w[2]=3");
    }

    /* Hermitian 2x2: [[2, i],[-i, 2]], eigenvalues 1 and 3
     * Column-major (uplo=Lower): a[0]=2+0i, a[1]=0-1i, a[3]=2+0i */
    TEST_CASE("CHEEV jobz='N': Hermitian [[2,i],[-i,2]] => eigenvalues [1,3]");
    {
        float _Complex a[4] = {
            MAKE_CFLOAT(2.0f, 0.0f),  /* A[0,0] */
            MAKE_CFLOAT(0.0f, -1.0f), /* A[1,0] lower triangle */
            MAKE_CFLOAT(0.0f, 0.0f),  /* A[0,1] upper (ignored with uplo=Lower) */
            MAKE_CFLOAT(2.0f, 0.0f)   /* A[1,1] */
        };
        float w[2] = {0.0f, 0.0f};
        /* uplo=122 = CblasLower */
        int ret = cblas_cheev(101, 'N', 122, 2, a, 2, w);
        ASSERT_EQ_INT(ret, 0, "CHEEV: info==0");
        ASSERT_TRUE(fabsf(w[0] - 1.0f) < 1e-5f, "CHEEV: w[0]=1.0");
        ASSERT_TRUE(fabsf(w[1] - 3.0f) < 1e-5f, "CHEEV: w[1]=3.0");
    }

    TEST_CASE("ZHEEV jobz='N': Hermitian [[2,i],[-i,2]] => eigenvalues [1,3]");
    {
        double _Complex a[4] = {
            MAKE_CDOUBLE(2.0, 0.0),  /* A[0,0] */
            MAKE_CDOUBLE(0.0, -1.0), /* A[1,0] lower triangle */
            MAKE_CDOUBLE(0.0, 0.0),  /* A[0,1] upper (ignored with uplo=Lower) */
            MAKE_CDOUBLE(2.0, 0.0)   /* A[1,1] */
        };
        double w[2] = {0.0, 0.0};
        int ret = cblas_zheev(101, 'N', 122, 2, a, 2, w);
        ASSERT_EQ_INT(ret, 0, "ZHEEV: info==0");
        ASSERT_TRUE(fabs(w[0] - 1.0) < 1e-12, "ZHEEV: w[0]=1.0");
        ASSERT_TRUE(fabs(w[1] - 3.0) < 1e-12, "ZHEEV: w[1]=3.0");
    }
}

/* =========================================================
 * GESVD / GESDD — SVD drivers
 * cblas_sgesvd / cblas_dgesvd / cblas_sgesdd / cblas_dgesdd
 * Singular values returned descending in s[].
 * ========================================================= */
static void test_gesvd_gesdd_operations(void) {
    TEST_SUITE("LAPACK Drivers - GESVD/GESDD (Singular Value Decomposition)");

    /* 2x2 diagonal [[3,0],[0,2]], singular values [3,2] */

    TEST_CASE("SGESVD jobu='N' jobvt='N': diagonal [[3,0],[0,2]] => s=[3,2]");
    {
        /* Column-major: a[0]=3, a[1]=0, a[2]=0, a[3]=2 */
        float a[4] = {3.0f, 0.0f, 0.0f, 2.0f};
        float s[2] = {0.0f, 0.0f};
        float superb[1] = {0.0f};
        /* jobu='N', jobvt='N': no U or VT computed; ldu/ldvt dummies */
        int ret = cblas_sgesvd(101, 'N', 'N', 2, 2, a, 2, s, NULL, 1, NULL, 1, superb);
        ASSERT_EQ_INT(ret, 0, "SGESVD: info==0");
        ASSERT_TRUE(fabsf(s[0] - 3.0f) < 1e-5f, "SGESVD: s[0]=3.0");
        ASSERT_TRUE(fabsf(s[1] - 2.0f) < 1e-5f, "SGESVD: s[1]=2.0");
    }

    TEST_CASE("DGESVD jobu='N' jobvt='N': diagonal [[3,0],[0,2]] => s=[3,2]");
    {
        double a[4] = {3.0, 0.0, 0.0, 2.0};
        double s[2] = {0.0, 0.0};
        double superb[1] = {0.0};
        int ret = cblas_dgesvd(101, 'N', 'N', 2, 2, a, 2, s, NULL, 1, NULL, 1, superb);
        ASSERT_EQ_INT(ret, 0, "DGESVD: info==0");
        ASSERT_TRUE(fabs(s[0] - 3.0) < 1e-12, "DGESVD: s[0]=3.0");
        ASSERT_TRUE(fabs(s[1] - 2.0) < 1e-12, "DGESVD: s[1]=2.0");
    }

    /* With jobu='A' / jobvt='A' to compute full U and VT */
    TEST_CASE("DGESVD jobu='A' jobvt='A': diagonal [[3,0],[0,2]] has orthonormal U,VT");
    {
        double a[4] = {3.0, 0.0, 0.0, 2.0};
        double s[2] = {0.0, 0.0};
        double u[4] = {0.0};
        double vt[4] = {0.0};
        double superb[1] = {0.0};
        int ret = cblas_dgesvd(101, 'A', 'A', 2, 2, a, 2, s, u, 2, vt, 2, superb);
        ASSERT_EQ_INT(ret, 0, "DGESVD-A: info==0");
        ASSERT_TRUE(fabs(s[0] - 3.0) < 1e-10, "DGESVD-A: s[0]=3.0");
        ASSERT_TRUE(fabs(s[1] - 2.0) < 1e-10, "DGESVD-A: s[1]=2.0");
        /* Check U columns are orthonormal */
        double u_dot = u[0] * u[2] + u[1] * u[3];
        double u0_norm = u[0] * u[0] + u[1] * u[1];
        double u1_norm = u[2] * u[2] + u[3] * u[3];
        ASSERT_TRUE(fabs(u0_norm - 1.0) < 1e-10, "DGESVD-A: |U[:,0]|=1");
        ASSERT_TRUE(fabs(u1_norm - 1.0) < 1e-10, "DGESVD-A: |U[:,1]|=1");
        ASSERT_TRUE(fabs(u_dot) < 1e-10, "DGESVD-A: U cols orthogonal");
    }

    /* 3x2 rank-2 matrix: A = [[1,0],[0,1],[0,0]] → s = [1,1] */
    TEST_CASE("DGESVD 3x2 rank-2: A=[[1,0],[0,1],[0,0]] => s=[1,1]");
    {
        /* Column-major: col0=(1,0,0)^T, col1=(0,1,0)^T */
        double a[6] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0};
        double s[2] = {0.0, 0.0};
        double superb[1] = {0.0};
        int ret = cblas_dgesvd(101, 'N', 'N', 3, 2, a, 3, s, NULL, 1, NULL, 2, superb);
        ASSERT_EQ_INT(ret, 0, "DGESVD 3x2: info==0");
        ASSERT_TRUE(fabs(s[0] - 1.0) < 1e-10, "DGESVD 3x2: s[0]=1.0");
        ASSERT_TRUE(fabs(s[1] - 1.0) < 1e-10, "DGESVD 3x2: s[1]=1.0");
    }

    /* GESDD: divide-and-conquer SVD — same diagonal test */
    TEST_CASE("SGESDD jobz='N': diagonal [[3,0],[0,2]] => s=[3,2]");
    {
        float a[4] = {3.0f, 0.0f, 0.0f, 2.0f};
        float s[2] = {0.0f, 0.0f};
        int ret = cblas_sgesdd(101, 'N', 2, 2, a, 2, s, NULL, 1, NULL, 1);
        ASSERT_EQ_INT(ret, 0, "SGESDD: info==0");
        ASSERT_TRUE(fabsf(s[0] - 3.0f) < 1e-5f, "SGESDD: s[0]=3.0");
        ASSERT_TRUE(fabsf(s[1] - 2.0f) < 1e-5f, "SGESDD: s[1]=2.0");
    }

    TEST_CASE("DGESDD jobz='N': diagonal [[4,0],[0,1]] => s=[4,1]");
    {
        double a[4] = {4.0, 0.0, 0.0, 1.0};
        double s[2] = {0.0, 0.0};
        int ret = cblas_dgesdd(101, 'N', 2, 2, a, 2, s, NULL, 1, NULL, 1);
        ASSERT_EQ_INT(ret, 0, "DGESDD: info==0");
        ASSERT_TRUE(fabs(s[0] - 4.0) < 1e-10, "DGESDD: s[0]=4.0");
        ASSERT_TRUE(fabs(s[1] - 1.0) < 1e-10, "DGESDD: s[1]=1.0");
    }
}

/* =========================================================
 * GELS / GBSV — least-squares and banded linear solvers
 * cblas_sgels / cblas_dgels  (in auxiliary wrappers)
 * cblas_sgbsv / cblas_dgbsv  (in driver wrappers)
 * ========================================================= */
static void test_gels_gbsv_operations(void) {
    TEST_SUITE("LAPACK Drivers - GELS/GBSV (Least-Squares and Banded Solvers)");

    /* SGELS: overdetermined 3x2, exact solution [4,2]
     * A = [[1,1],[1,2],[1,3]] (column-major), b = [6,8,10]
     * Column-major A: a[0..2] = col0 = {1,1,1}, a[3..5] = col1 = {1,2,3}
     * b stored with ldb=3: b[0]=6, b[1]=8, b[2]=10
     * Solution in b[0..1]: x[0]=4, x[1]=2 */
    TEST_CASE("SGELS trans='N': overdetermined 3x2, exact solution [4,2]");
    {
        float a[6] = {1.0f, 1.0f, 1.0f, 1.0f, 2.0f, 3.0f};
        float b[3] = {6.0f, 8.0f, 10.0f};
        float work[64] = {0.0f};
        int info = 0;
        cblas_sgels('N', 3, 2, 1, a, 3, b, 3, work, 64, &info);
        ASSERT_EQ_INT(info, 0, "SGELS: info==0");
        ASSERT_TRUE(fabsf(b[0] - 4.0f) < 1e-4f, "SGELS: x[0]=4.0");
        ASSERT_TRUE(fabsf(b[1] - 2.0f) < 1e-4f, "SGELS: x[1]=2.0");
    }

    TEST_CASE("DGELS trans='N': overdetermined 3x2, exact solution [4,2]");
    {
        double a[6] = {1.0, 1.0, 1.0, 1.0, 2.0, 3.0};
        double b[3] = {6.0, 8.0, 10.0};
        double work[64] = {0.0};
        int info = 0;
        cblas_dgels('N', 3, 2, 1, a, 3, b, 3, work, 64, &info);
        ASSERT_EQ_INT(info, 0, "DGELS: info==0");
        ASSERT_TRUE(fabs(b[0] - 4.0) < 1e-10, "DGELS: x[0]=4.0");
        ASSERT_TRUE(fabs(b[1] - 2.0) < 1e-10, "DGELS: x[1]=2.0");
    }

    /* DGELS: square 2x2 system solve (trans='N', m=n=2) */
    TEST_CASE("DGELS trans='N': square 2x2, A=[[2,1],[1,3]], b=[5,10] => x=[1,3]");
    {
        /* Column-major: a[0]=2, a[1]=1, a[2]=1, a[3]=3 */
        double a[4] = {2.0, 1.0, 1.0, 3.0};
        double b[2] = {5.0, 10.0};
        double work[32] = {0.0};
        int info = 0;
        cblas_dgels('N', 2, 2, 1, a, 2, b, 2, work, 32, &info);
        ASSERT_EQ_INT(info, 0, "DGELS 2x2: info==0");
        /* solve: 2x+y=5, x+3y=10 → x=1, y=3 */
        ASSERT_TRUE(fabs(b[0] - 1.0) < 1e-10, "DGELS 2x2: x[0]=1.0");
        ASSERT_TRUE(fabs(b[1] - 3.0) < 1e-10, "DGELS 2x2: x[1]=3.0");
    }

    /* SGBSV: 3x3 tridiagonal [[4,1,0],[1,4,1],[0,1,4]], b=[5,6,5] => x=[1,1,1]
     * Banded storage with kl=1, ku=1, ldab=4 (=2*kl+ku+1):
     * ab[(kl+ku)+(i-j) + j*ldab] = A[i][j]
     * ab = {0,0,4,1, 0,1,4,1, 0,1,4,0}   (12 elements, 3 columns × 4 rows) */
    TEST_CASE("SGBSV: 3x3 tridiagonal [[4,1,0],[1,4,1],[0,1,4]], b=[5,6,5] => x=[1,1,1]");
    {
        float ab[12] = {0.0f, 0.0f, 4.0f, 1.0f,  /* j=0: extra,ku,diag,kl */
                        0.0f, 1.0f, 4.0f, 1.0f,  /* j=1: extra,ku,diag,kl */
                        0.0f, 1.0f, 4.0f, 0.0f}; /* j=2: extra,ku,diag,kl */
        float b[3] = {5.0f, 6.0f, 5.0f};
        int ipiv[3] = {0};
        int info = 0;
        cblas_sgbsv(3, 1, 1, 1, ab, 4, ipiv, b, 3, &info);
        ASSERT_EQ_INT(info, 0, "SGBSV: info==0");
        ASSERT_TRUE(fabsf(b[0] - 1.0f) < 1e-5f, "SGBSV: x[0]=1.0");
        ASSERT_TRUE(fabsf(b[1] - 1.0f) < 1e-5f, "SGBSV: x[1]=1.0");
        ASSERT_TRUE(fabsf(b[2] - 1.0f) < 1e-5f, "SGBSV: x[2]=1.0");
    }

    TEST_CASE("DGBSV: 3x3 tridiagonal [[4,1,0],[1,4,1],[0,1,4]], b=[5,6,5] => x=[1,1,1]");
    {
        double ab[12] = {0.0, 0.0, 4.0, 1.0, 0.0, 1.0, 4.0, 1.0, 0.0, 1.0, 4.0, 0.0};
        double b[3] = {5.0, 6.0, 5.0};
        int ipiv[3] = {0};
        int info = 0;
        cblas_dgbsv(3, 1, 1, 1, ab, 4, ipiv, b, 3, &info);
        ASSERT_EQ_INT(info, 0, "DGBSV: info==0");
        ASSERT_TRUE(fabs(b[0] - 1.0) < 1e-12, "DGBSV: x[0]=1.0");
        ASSERT_TRUE(fabs(b[1] - 1.0) < 1e-12, "DGBSV: x[1]=1.0");
        ASSERT_TRUE(fabs(b[2] - 1.0) < 1e-12, "DGBSV: x[2]=1.0");
    }

    /* DGBSV: 4x4 tridiagonal [[2,-1,0,0],[-1,2,-1,0],[0,-1,2,-1],[0,0,-1,2]]
     * b = [1,0,0,1] → solution = [1,1,1,1] (verify: 2-1=1, -1+2-1=0, -1+2-1=0, -1+2=1) */
    TEST_CASE("DGBSV: 4x4 tridiagonal, b=[1,0,0,1] => x=[1,1,1,1]");
    {
        /* kl=1, ku=1, n=4, ldab=4 */
        /* ab[(kl+ku)+(i-j) + j*ldab] = A[i][j]; kl+ku=2 */
        /* A[0][0]=2 → ab[2+0*4]=ab[2]=2; A[1][0]=-1 → ab[3+0*4]=ab[3]=-1 */
        /* A[0][1]=-1→ ab[1+1*4]=ab[5]=-1; A[1][1]=2→ab[6]=2; A[2][1]=-1→ab[7]=-1 */
        /* A[1][2]=-1→ab[9]=-1; A[2][2]=2→ab[10]=2; A[3][2]=-1→ab[11]=-1 */
        /* A[2][3]=-1→ab[2+(-1)+3*4]=ab[13]=-1; A[3][3]=2→ab[2+0+3*4]=ab[14]=2 */
        double ab[16] = {
            0.0, 0.0,  2.0, -1.0, /* j=0 */
            0.0, -1.0, 2.0, -1.0, /* j=1 */
            0.0, -1.0, 2.0, -1.0, /* j=2 */
            0.0, -1.0, 2.0, 0.0   /* j=3 */
        };
        double b[4] = {1.0, 0.0, 0.0, 1.0};
        int ipiv[4] = {0};
        int info = 0;
        cblas_dgbsv(4, 1, 1, 1, ab, 4, ipiv, b, 4, &info);
        ASSERT_EQ_INT(info, 0, "DGBSV 4x4: info==0");
        ASSERT_TRUE(fabs(b[0] - 1.0) < 1e-10, "DGBSV 4x4: x[0]=1.0");
        ASSERT_TRUE(fabs(b[1] - 1.0) < 1e-10, "DGBSV 4x4: x[1]=1.0");
        ASSERT_TRUE(fabs(b[2] - 1.0) < 1e-10, "DGBSV 4x4: x[2]=1.0");
        ASSERT_TRUE(fabs(b[3] - 1.0) < 1e-10, "DGBSV 4x4: x[3]=1.0");
    }
}

/* ==========================================================================
 * Extended: SGEEV / SSYGV / DSYGV / CHEGV / ZHEGV / CGBSV / ZGBSV /
 *           CGESVD / ZGESVD
 * ========================================================================== */
static void test_geev_sygv_extended(void) {
    TEST_SUITE("LAPACK Drivers - SGEEV/SYGV/HEGV/CGBSV/CGESVD (Extended)");

    /* SGEEV: 2x2 diagonal A = diag(1,2) => eigenvalues [1,2], wi=[0,0] */
    TEST_CASE("SGEEV jobvl='N' jobvr='N': diag([1,2]) => wr sorted [1,2], wi=[0,0]");
    {
        /* Column-major: A[0][0]=1, A[1][1]=2 => a = {1,0,0,2} */
        float a[4] = {1.0f, 0.0f, 0.0f, 2.0f};
        float wr[2] = {0.0f, 0.0f};
        float wi[2] = {0.0f, 0.0f};
        int ret = cblas_sgeev(0, 'N', 'N', 2, a, 2, wr, wi, NULL, 1, NULL, 1);
        ASSERT_EQ_INT(ret, 0, "SGEEV: info==0");
        float ev0 = (wr[0] < wr[1]) ? wr[0] : wr[1];
        float ev1 = (wr[0] < wr[1]) ? wr[1] : wr[0];
        ASSERT_TRUE(fabsf(ev0 - 1.0f) < 1e-5f, "SGEEV: smaller eigenvalue=1.0");
        ASSERT_TRUE(fabsf(ev1 - 2.0f) < 1e-5f, "SGEEV: larger eigenvalue=2.0");
        ASSERT_TRUE(fabsf(wi[0]) < 1e-5f, "SGEEV: wi[0]=0");
        ASSERT_TRUE(fabsf(wi[1]) < 1e-5f, "SGEEV: wi[1]=0");
    }

    /* SSYGV: A=diag(2,6), B=diag(1,2), itype=1 => eigenvalues [2,3] (A*x=lam*B*x) */
    TEST_CASE("SSYGV itype=1 jobz='N' uplo=Upper: diag([2,6]) vs diag([1,2]) => w=[2,3]");
    {
        float a[4] = {2.0f, 0.0f, 0.0f, 6.0f};
        float b[4] = {1.0f, 0.0f, 0.0f, 2.0f};
        float w[2] = {0.0f, 0.0f};
        int ret = cblas_ssygv(0, 1, 'N', 121, 2, a, 2, b, 2, w);
        ASSERT_EQ_INT(ret, 0, "SSYGV: info==0");
        ASSERT_TRUE(fabsf(w[0] - 2.0f) < 1e-5f, "SSYGV: w[0]=2.0");
        ASSERT_TRUE(fabsf(w[1] - 3.0f) < 1e-5f, "SSYGV: w[1]=3.0");
    }

    /* DSYGV: same as SSYGV in double precision */
    TEST_CASE("DSYGV itype=1 jobz='N' uplo=Upper: diag([2,6]) vs diag([1,2]) => w=[2,3]");
    {
        double a[4] = {2.0, 0.0, 0.0, 6.0};
        double b[4] = {1.0, 0.0, 0.0, 2.0};
        double w[2] = {0.0, 0.0};
        int ret = cblas_dsygv(0, 1, 'N', 121, 2, a, 2, b, 2, w);
        ASSERT_EQ_INT(ret, 0, "DSYGV: info==0");
        ASSERT_TRUE(fabs(w[0] - 2.0) < 1e-12, "DSYGV: w[0]=2.0");
        ASSERT_TRUE(fabs(w[1] - 3.0) < 1e-12, "DSYGV: w[1]=3.0");
    }

    /* CHEGV: A=diag(2+0i,5+0i), B=I, itype=1 => eigenvalues [2,5] */
    TEST_CASE("CHEGV itype=1 jobz='N' uplo=Upper: diag([2,5]) vs I => w=[2,5]");
    {
        float _Complex a[4] = {
            MAKE_CFLOAT(2.0f, 0.0f), MAKE_CFLOAT(0.0f, 0.0f),
            MAKE_CFLOAT(0.0f, 0.0f), MAKE_CFLOAT(5.0f, 0.0f)
        };
        float _Complex b[4] = {
            MAKE_CFLOAT(1.0f, 0.0f), MAKE_CFLOAT(0.0f, 0.0f),
            MAKE_CFLOAT(0.0f, 0.0f), MAKE_CFLOAT(1.0f, 0.0f)
        };
        float w[2] = {0.0f, 0.0f};
        int ret = cblas_chegv(0, 1, 'N', 121, 2, a, 2, b, 2, w);
        ASSERT_EQ_INT(ret, 0, "CHEGV: info==0");
        ASSERT_TRUE(fabsf(w[0] - 2.0f) < 1e-5f, "CHEGV: w[0]=2.0");
        ASSERT_TRUE(fabsf(w[1] - 5.0f) < 1e-5f, "CHEGV: w[1]=5.0");
    }

    /* ZHEGV: A=diag(3+0i,7+0i), B=I, itype=1 => eigenvalues [3,7] */
    TEST_CASE("ZHEGV itype=1 jobz='N' uplo=Upper: diag([3,7]) vs I => w=[3,7]");
    {
        double _Complex a[4] = {
            MAKE_CDOUBLE(3.0, 0.0), MAKE_CDOUBLE(0.0, 0.0),
            MAKE_CDOUBLE(0.0, 0.0), MAKE_CDOUBLE(7.0, 0.0)
        };
        double _Complex b[4] = {
            MAKE_CDOUBLE(1.0, 0.0), MAKE_CDOUBLE(0.0, 0.0),
            MAKE_CDOUBLE(0.0, 0.0), MAKE_CDOUBLE(1.0, 0.0)
        };
        double w[2] = {0.0, 0.0};
        int ret = cblas_zhegv(0, 1, 'N', 121, 2, a, 2, b, 2, w);
        ASSERT_EQ_INT(ret, 0, "ZHEGV: info==0");
        ASSERT_TRUE(fabs(w[0] - 3.0) < 1e-12, "ZHEGV: w[0]=3.0");
        ASSERT_TRUE(fabs(w[1] - 7.0) < 1e-12, "ZHEGV: w[1]=7.0");
    }

    /* CGBSV: complex banded (same tridiagonal as SGBSV, real-valued data)
     * A = [[4,1,0],[1,4,1],[0,1,4]], b=[5+0i,6+0i,5+0i] => x=[1+0i,1+0i,1+0i] */
    TEST_CASE("CGBSV: 3x3 complex tridiag [[4,1,0],[1,4,1],[0,1,4]], b=[5,6,5]+0i => x=[1,1,1]+0i");
    {
        float _Complex ab[12] = {
            MAKE_CFLOAT(0.0f,0.0f), MAKE_CFLOAT(0.0f,0.0f),
            MAKE_CFLOAT(4.0f,0.0f), MAKE_CFLOAT(1.0f,0.0f),
            MAKE_CFLOAT(0.0f,0.0f), MAKE_CFLOAT(1.0f,0.0f),
            MAKE_CFLOAT(4.0f,0.0f), MAKE_CFLOAT(1.0f,0.0f),
            MAKE_CFLOAT(0.0f,0.0f), MAKE_CFLOAT(1.0f,0.0f),
            MAKE_CFLOAT(4.0f,0.0f), MAKE_CFLOAT(0.0f,0.0f)
        };
        float _Complex b[3] = {
            MAKE_CFLOAT(5.0f,0.0f), MAKE_CFLOAT(6.0f,0.0f), MAKE_CFLOAT(5.0f,0.0f)
        };
        int ipiv[3] = {0};
        int info = 0;
        cblas_cgbsv(3, 1, 1, 1, ab, 4, ipiv, b, 3, &info);
        ASSERT_EQ_INT(info, 0, "CGBSV: info==0");
        ASSERT_TRUE(cabsf(b[0] - MAKE_CFLOAT(1.0f, 0.0f)) < 1e-5f, "CGBSV: x[0]=1+0i");
        ASSERT_TRUE(cabsf(b[1] - MAKE_CFLOAT(1.0f, 0.0f)) < 1e-5f, "CGBSV: x[1]=1+0i");
        ASSERT_TRUE(cabsf(b[2] - MAKE_CFLOAT(1.0f, 0.0f)) < 1e-5f, "CGBSV: x[2]=1+0i");
    }

    /* ZGBSV: double complex banded (same tridiagonal, real-valued data) */
    TEST_CASE("ZGBSV: 3x3 complex tridiag [[4,1,0],[1,4,1],[0,1,4]], b=[5,6,5]+0i => x=[1,1,1]+0i");
    {
        double _Complex ab[12] = {
            MAKE_CDOUBLE(0.0,0.0), MAKE_CDOUBLE(0.0,0.0),
            MAKE_CDOUBLE(4.0,0.0), MAKE_CDOUBLE(1.0,0.0),
            MAKE_CDOUBLE(0.0,0.0), MAKE_CDOUBLE(1.0,0.0),
            MAKE_CDOUBLE(4.0,0.0), MAKE_CDOUBLE(1.0,0.0),
            MAKE_CDOUBLE(0.0,0.0), MAKE_CDOUBLE(1.0,0.0),
            MAKE_CDOUBLE(4.0,0.0), MAKE_CDOUBLE(0.0,0.0)
        };
        double _Complex b[3] = {
            MAKE_CDOUBLE(5.0,0.0), MAKE_CDOUBLE(6.0,0.0), MAKE_CDOUBLE(5.0,0.0)
        };
        int ipiv[3] = {0};
        int info = 0;
        cblas_zgbsv(3, 1, 1, 1, ab, 4, ipiv, b, 3, &info);
        ASSERT_EQ_INT(info, 0, "ZGBSV: info==0");
        ASSERT_TRUE(cabs(b[0] - MAKE_CDOUBLE(1.0, 0.0)) < 1e-12, "ZGBSV: x[0]=1+0i");
        ASSERT_TRUE(cabs(b[1] - MAKE_CDOUBLE(1.0, 0.0)) < 1e-12, "ZGBSV: x[1]=1+0i");
        ASSERT_TRUE(cabs(b[2] - MAKE_CDOUBLE(1.0, 0.0)) < 1e-12, "ZGBSV: x[2]=1+0i");
    }

    /* CGESVD: complex 2x2 diagonal [[3+0i,0],[0,2+0i]] => singular values [3,2] */
    TEST_CASE("CGESVD jobu='N' jobvt='N': complex diag([3,2]) => s=[3,2]");
    {
        float _Complex a[4] = {
            MAKE_CFLOAT(3.0f,0.0f), MAKE_CFLOAT(0.0f,0.0f),
            MAKE_CFLOAT(0.0f,0.0f), MAKE_CFLOAT(2.0f,0.0f)
        };
        float s[2] = {0.0f, 0.0f};
        float superb[1] = {0.0f};
        int ret = cblas_cgesvd(0, 'N', 'N', 2, 2, a, 2, s, NULL, 1, NULL, 2, superb);
        ASSERT_EQ_INT(ret, 0, "CGESVD: info==0");
        ASSERT_TRUE(fabsf(s[0] - 3.0f) < 1e-5f, "CGESVD: s[0]=3.0");
        ASSERT_TRUE(fabsf(s[1] - 2.0f) < 1e-5f, "CGESVD: s[1]=2.0");
    }

    /* ZGESVD: double complex 2x2 diagonal [[4+0i,0],[0,1+0i]] => singular values [4,1] */
    TEST_CASE("ZGESVD jobu='N' jobvt='N': complex diag([4,1]) => s=[4,1]");
    {
        double _Complex a[4] = {
            MAKE_CDOUBLE(4.0,0.0), MAKE_CDOUBLE(0.0,0.0),
            MAKE_CDOUBLE(0.0,0.0), MAKE_CDOUBLE(1.0,0.0)
        };
        double s[2] = {0.0, 0.0};
        double superb[1] = {0.0};
        int ret = cblas_zgesvd(0, 'N', 'N', 2, 2, a, 2, s, NULL, 1, NULL, 2, superb);
        ASSERT_EQ_INT(ret, 0, "ZGESVD: info==0");
        ASSERT_TRUE(fabs(s[0] - 4.0) < 1e-10, "ZGESVD: s[0]=4.0");
        ASSERT_TRUE(fabs(s[1] - 1.0) < 1e-10, "ZGESVD: s[1]=1.0");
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
    test_posv_ptsv_pbsv_ppsv_operations();
    test_syev_heev_operations();
    test_gesvd_gesdd_operations();
    test_gels_gbsv_operations();
    test_geev_sygv_extended();

    print_test_summary("LAPACK Drivers");

    return (global_stats.failed_tests > 0) ? 1 : 0;
}
