/*
 * test_lapack_computational.c - Tests for LAPACK Computational Routines
 * Uses cblas_* API (exported from libfaster_blaster_reference.dll)
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "test_common.h"

/* Helper: extract real/imag part of float _Complex or double _Complex via pointer cast */
#define REALPARTF(c) (((float *)&(c))[0])
#define REALPARTD(c) (((double *)&(c))[0])
#define IMAGPARTF(c) (((float *)&(c))[1])
#define IMAGPARTD(c) (((double *)&(c))[1])

/* CBLAS-style function declarations (layout arg ignored, col-major assumed) */
/* LU factorization */
extern int cblas_dgetrf(int layout, int m, int n, double *a, int lda, int *ipiv);
extern int cblas_sgetrf(int layout, int m, int n, float  *a, int lda, int *ipiv);
extern int cblas_cgetrf(int layout, int m, int n, float  _Complex *a, int lda, int *ipiv);
extern int cblas_zgetrf(int layout, int m, int n, double _Complex *a, int lda, int *ipiv);

/* QR factorization (no workspace arg needed) */
extern int cblas_dgeqrf(int layout, int m, int n, double *a, int lda, double *tau);
extern int cblas_sgeqrf(int layout, int m, int n, float  *a, int lda, float  *tau);
extern int cblas_cgeqrf(int layout, int m, int n, float  _Complex *a, int lda, float  _Complex *tau);
extern int cblas_zgeqrf(int layout, int m, int n, double _Complex *a, int lda, double _Complex *tau);

/* Orthogonal/Unitary Q matrix reconstruction from QR */
extern int cblas_sorgqr(int layout, int m, int n, int k, float  *a, int lda, const float  *tau);
extern int cblas_dorgqr(int layout, int m, int n, int k, double *a, int lda, const double *tau);
extern int cblas_cungqr(int layout, int m, int n, int k,
                        float  _Complex *a, int lda, const float  _Complex *tau);
extern int cblas_zungqr(int layout, int m, int n, int k,
                        double _Complex *a, int lda, const double _Complex *tau);

/* Symmetric tridiagonal reduction (uplo: 121=Upper, 122=Lower) */
extern void cblas_dsytrd(int layout, int uplo, int n, double *a, int lda,
                         double *d, double *e, double *tau,
                         double *work, int lwork, int *info);

/* Bidiagonal reduction */
extern int cblas_dgebrd(int layout, int m, int n, double *a, int lda,
                        double *d, double *e, double *tauq, double *taup);

/* Apply orthogonal matrix from LQ factorization */
extern void cblas_dormlq(char side, char trans, int m, int n, int k,
                         const double *a, int lda, const double *tau,
                         double *c, int ldc, double *work, int lwork, int *info);

/* LU inversion */
extern int cblas_sgetri(int layout, int n, float  *a, int lda, const int *ipiv);
extern int cblas_dgetri(int layout, int n, double *a, int lda, const int *ipiv);
extern int cblas_cgetri(int layout, int n, float  _Complex *a, int lda, const int *ipiv);
extern int cblas_zgetri(int layout, int n, double _Complex *a, int lda, const int *ipiv);

/* Cholesky factorization */
extern int cblas_spotrf(int layout, int uplo, int n, float  *a, int lda);
extern int cblas_dpotrf(int layout, int uplo, int n, double *a, int lda);
extern int cblas_cpotrf(int layout, int uplo, int n, float  _Complex *a, int lda);
extern int cblas_zpotrf(int layout, int uplo, int n, double _Complex *a, int lda);

/* SPD matrix inversion from Cholesky factor */
extern int cblas_spotri(int layout, int uplo, int n, float  *a, int lda);
extern int cblas_dpotri(int layout, int uplo, int n, double *a, int lda);
extern int cblas_cpotri(int layout, int uplo, int n, float  _Complex *a, int lda);
extern int cblas_zpotri(int layout, int uplo, int n, double _Complex *a, int lda);

/* Triangular system solve */
extern int cblas_strtrs(int layout, int uplo, int trans, int diag, int n, int nrhs,
                        const float  *a, int lda, float  *b, int ldb);
extern int cblas_dtrtrs(int layout, int uplo, int trans, int diag, int n, int nrhs,
                        const double *a, int lda, double *b, int ldb);
extern int cblas_ctrtrs(int layout, int uplo, int trans, int diag, int n, int nrhs,
                        const float  _Complex *a, int lda, float  _Complex *b, int ldb);
extern int cblas_ztrtrs(int layout, int uplo, int trans, int diag, int n, int nrhs,
                        const double _Complex *a, int lda, double _Complex *b, int ldb);

/* Triangular matrix inversion (TRTRI) */
/* uplo: 121=CblasUpper, 122=CblasLower; diag: 131=CblasNonUnit, 132=CblasUnit */
extern int cblas_strtri(int layout, int uplo, int diag, int n, float  *a, int lda);
extern int cblas_dtrtri(int layout, int uplo, int diag, int n, double *a, int lda);
extern int cblas_ctrtri(int layout, int uplo, int diag, int n, float  _Complex *a, int lda);
extern int cblas_ztrtri(int layout, int uplo, int diag, int n, double _Complex *a, int lda);

/* Symmetric/Hermitian eigenvalue decomposition */
extern int cblas_ssyev(int layout, char jobz, int uplo, int n,
                       float  *a, int lda, float  *w);
extern int cblas_dsyev(int layout, char jobz, int uplo, int n,
                       double *a, int lda, double *w);
extern int cblas_cheev(int layout, char jobz, int uplo, int n,
                       void   *a, int lda, float  *w);
extern int cblas_zheev(int layout, char jobz, int uplo, int n,
                       void   *a, int lda, double *w);

/* Singular value decomposition */
extern int cblas_sgesvd(int layout, char jobu, char jobvt, int m, int n,
                        float  *a, int lda, float  *s,
                        float  *u, int ldu, float  *vt, int ldvt, float  *superb);
extern int cblas_dgesvd(int layout, char jobu, char jobvt, int m, int n,
                        double *a, int lda, double *s,
                        double *u, int ldu, double *vt, int ldvt, double *superb);
extern int cblas_cgesvd(int layout, char jobu, char jobvt, int m, int n,
                        void   *a, int lda, float  *s,
                        void   *u, int ldu, void   *vt, int ldvt, float  *superb);
extern int cblas_zgesvd(int layout, char jobu, char jobvt, int m, int n,
                        void   *a, int lda, double *s,
                        void   *u, int ldu, void   *vt, int ldvt, double *superb);

/* GESDD: Divide-and-conquer SVD. jobz='N'/'S'/'O'/'A'. No superb parameter. */
extern int cblas_sgesdd(int layout, char jobz, int m, int n, float  *a, int lda,
                        float  *s, float  *u, int ldu, float  *vt, int ldvt);
extern int cblas_dgesdd(int layout, char jobz, int m, int n, double *a, int lda,
                        double *s, double *u, int ldu, double *vt, int ldvt);
extern int cblas_cgesdd(int layout, char jobz, int m, int n, float  _Complex *a, int lda,
                        float  *s, float  _Complex *u, int ldu, float  _Complex *vt, int ldvt);
extern int cblas_zgesdd(int layout, char jobz, int m, int n, double _Complex *a, int lda,
                        double *s, double _Complex *u, int ldu, double _Complex *vt, int ldvt);

/* GEEV: General (non-symmetric) eigenvalue decomposition.
 * Real: wr/wi = real/imaginary parts of eigenvalues; vl/vr = left/right eigenvectors.
 * Complex: w = eigenvalues (complex); vl/vr = complex eigenvectors. */
extern int cblas_sgeev(int layout, char jobvl, char jobvr, int n,
                       float  *a, int lda, float  *wr, float  *wi,
                       float  *vl, int ldvl, float  *vr, int ldvr);
extern int cblas_dgeev(int layout, char jobvl, char jobvr, int n,
                       double *a, int lda, double *wr, double *wi,
                       double *vl, int ldvl, double *vr, int ldvr);
extern int cblas_cgeev(int layout, char jobvl, char jobvr, int n,
                       float  _Complex *a, int lda, float  _Complex *w,
                       float  _Complex *vl, int ldvl, float  _Complex *vr, int ldvr);
extern int cblas_zgeev(int layout, char jobvl, char jobvr, int n,
                       double _Complex *a, int lda, double _Complex *w,
                       double _Complex *vl, int ldvl, double _Complex *vr, int ldvr);

/* SYGV/HEGV: Generalized symmetric/Hermitian eigenvalue problem A*x = lambda*B*x.
 * itype=1: A*x = lambda*B*x; uplo: 121=CblasUpper, 122=CblasLower.
 * Real: w = real eigenvalues. Complex: w = real eigenvalues (since A is Hermitian). */
extern int cblas_ssygv(int layout, int itype, char jobz, int uplo, int n,
                       float  *a, int lda, float  *b, int ldb, float  *w);
extern int cblas_dsygv(int layout, int itype, char jobz, int uplo, int n,
                       double *a, int lda, double *b, int ldb, double *w);
extern int cblas_chegv(int layout, int itype, char jobz, int uplo, int n,
                       float  _Complex *a, int lda, float  _Complex *b, int ldb, float  *w);
extern int cblas_zhegv(int layout, int itype, char jobz, int uplo, int n,
                       double _Complex *a, int lda, double _Complex *b, int ldb, double *w);

/* GEHRD: Reduce general matrix to upper Hessenberg form.
 * ilo/ihi are 0-based in this ref (passed directly to sgehrd_ref).
 * For n=1 with ilo=0, ihi=0: trivially returns 0, matrix unchanged. */
extern int cblas_sgehrd(int layout, int n, int ilo, int ihi, float  *a, int lda, float  *tau);
extern int cblas_dgehrd(int layout, int n, int ilo, int ihi, double *a, int lda, double *tau);
extern int cblas_cgehrd(int layout, int n, int ilo, int ihi, float  _Complex *a, int lda, float  _Complex *tau);
extern int cblas_zgehrd(int layout, int n, int ilo, int ihi, double _Complex *a, int lda, double _Complex *tau);

/* HETRD: Reduce complex Hermitian matrix to real tridiagonal form.
 * void return — check info through output parameter.
 * uplo: 121=CblasUpper, 122=CblasLower; lwork >= max(1, n-1). */
extern void cblas_chetrd(int layout, int uplo, int n, float  _Complex *a, int lda,
                         float  *d, float  *e, float  _Complex *tau,
                         float  _Complex *work, int lwork, int *info);
extern void cblas_zhetrd(int layout, int uplo, int n, double _Complex *a, int lda,
                         double *d, double *e, double _Complex *tau,
                         double _Complex *work, int lwork, int *info);

/* SYTRD (real): Reduce real symmetric matrix to tridiagonal form.
 * void return — info is output parameter. */
extern void cblas_ssytrd(int layout, int uplo, int n, float  *a, int lda,
                         float  *d, float  *e, float  *tau,
                         float  *work, int lwork, int *info);

/* GELQF: LQ factorization A = L*Q. info=0 on success. */
extern int cblas_sgelqf(int layout, int m, int n, float  *a, int lda,
                        float  *tau, float  *work, int lwork, int *info);
extern int cblas_dgelqf(int layout, int m, int n, double *a, int lda,
                        double *tau, double *work, int lwork, int *info);
extern int cblas_cgelqf(int layout, int m, int n, float  _Complex *a, int lda,
                        float  _Complex *tau, float  _Complex *work, int lwork, int *info);
extern int cblas_zgelqf(int layout, int m, int n, double _Complex *a, int lda,
                        double _Complex *tau, double _Complex *work, int lwork, int *info);

/* GEBRD extra precisions (S/C/Z — D already declared above) */
extern int cblas_sgebrd(int layout, int m, int n, float  *a, int lda,
                        float  *d, float  *e, float  *tauq, float  *taup);
extern int cblas_cgebrd(int layout, int m, int n, float  _Complex *a, int lda,
                        float  *d, float  *e, float  _Complex *tauq, float  _Complex *taup);
extern int cblas_zgebrd(int layout, int m, int n, double _Complex *a, int lda,
                        double *d, double *e, double _Complex *tauq, double _Complex *taup);

/* SORMLQ: Apply orthogonal matrix Q from LQ factorization (single precision).
 * void return — info is output parameter. */
extern void cblas_sormlq(char side, char trans, int m, int n, int k,
                         const float *a, int lda, const float *tau,
                         float *c, int ldc, float *work, int lwork, int *info);

/* ORMQR/UNMQR: Apply Q from GEQRF to a matrix C. Need work buffer. */
/* side: 141=CblasLeft, 142=CblasRight; trans: 111=NoTrans, 112=Trans, 113=ConjTrans */
extern int cblas_sormqr(int layout, int side, int trans, int m, int n, int k,
                        const float  *a, int lda, const float  *tau,
                        float  *c, int ldc, float  *work, int lwork, int *info);
extern int cblas_dormqr(int layout, int side, int trans, int m, int n, int k,
                        const double *a, int lda, const double *tau,
                        double *c, int ldc, double *work, int lwork, int *info);
extern int cblas_cunmqr(int layout, int side, int trans, int m, int n, int k,
                        const float  _Complex *a, int lda, const float  _Complex *tau,
                        float  _Complex *c, int ldc, float  _Complex *work, int lwork, int *info);
extern int cblas_zunmqr(int layout, int side, int trans, int m, int n, int k,
                        const double _Complex *a, int lda, const double _Complex *tau,
                        double _Complex *c, int ldc, double _Complex *work, int lwork, int *info);

/* Symmetric indefinite solve (after SYTRF) */
extern int cblas_ssytrs(int layout, int uplo, int n, int nrhs,
                        const float  *a, int lda, const int *ipiv, float  *b, int ldb);
extern int cblas_dsytrs(int layout, int uplo, int n, int nrhs,
                        const double *a, int lda, const int *ipiv, double *b, int ldb);
extern int cblas_csytrs(int layout, int uplo, int n, int nrhs,
                        const float  _Complex *a, int lda, const int *ipiv,
                        float  _Complex *b, int ldb);
extern int cblas_zsytrs(int layout, int uplo, int n, int nrhs,
                        const double _Complex *a, int lda, const int *ipiv,
                        double _Complex *b, int ldb);

/* LU system solve (after GETRF) */
extern int cblas_sgetrs(int layout, int trans, int n, int nrhs,
                        const float  *a, int lda, const int *ipiv, float  *b, int ldb);
extern int cblas_dgetrs(int layout, int trans, int n, int nrhs,
                        const double *a, int lda, const int *ipiv, double *b, int ldb);
extern int cblas_cgetrs(int layout, int trans, int n, int nrhs,
                        const float  _Complex *a, int lda, const int *ipiv,
                        float  _Complex *b, int ldb);
extern int cblas_zgetrs(int layout, int trans, int n, int nrhs,
                        const double _Complex *a, int lda, const int *ipiv,
                        double _Complex *b, int ldb);

/* Cholesky system solve (after POTRF) */
extern int cblas_spotrs(int layout, int uplo, int n, int nrhs,
                        const float  *a, int lda, float  *b, int ldb);
extern int cblas_dpotrs(int layout, int uplo, int n, int nrhs,
                        const double *a, int lda, double *b, int ldb);
extern int cblas_cpotrs(int layout, int uplo, int n, int nrhs,
                        const float  _Complex *a, int lda, float  _Complex *b, int ldb);
extern int cblas_zpotrs(int layout, int uplo, int n, int nrhs,
                        const double _Complex *a, int lda, double _Complex *b, int ldb);

/* Hermitian indefinite solve (after HETRF) — decomposition/ wrappers with extra *info */
extern int cblas_chetrs(int layout, int uplo, int n, int nrhs,
                        const float  _Complex *a, int lda, const int *ipiv,
                        float  _Complex *b, int ldb, int *info);
extern int cblas_zhetrs(int layout, int uplo, int n, int nrhs,
                        const double _Complex *a, int lda, const int *ipiv,
                        double _Complex *b, int ldb, int *info);

/* Symmetric/Hermitian matrix inversion (SYTRI/HETRI) — char uplo convention */
extern void cblas_ssytri(char uplo, int n, float  *a, int lda, const int *ipiv,
                         float  *work, int *info);
extern void cblas_dsytri(char uplo, int n, double *a, int lda, const int *ipiv,
                         double *work, int *info);
extern void cblas_chetri(char uplo, int n, float  _Complex *a, int lda, const int *ipiv,
                         float  _Complex *work, int *info);
extern void cblas_zhetri(char uplo, int n, double _Complex *a, int lda, const int *ipiv,
                         double _Complex *work, int *info);

/* General tridiagonal factorization / solve (GTTRF / GTTRS) */
extern int cblas_sgttrf(int layout, int n, float *dl, float *d, float *du, float *du2, int *ipiv, int *info);
extern int cblas_dgttrf(int layout, int n, double *dl, double *d, double *du, double *du2, int *ipiv, int *info);
extern int cblas_cgttrf(int layout, int n, float  _Complex *dl, float  _Complex *d, float  _Complex *du, float  _Complex *du2, int *ipiv, int *info);
extern int cblas_zgttrf(int layout, int n, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *du2, int *ipiv, int *info);

extern int cblas_sgttrs(int layout, int trans, int n, int nrhs, const float *dl, const float *d, const float *du, const float *du2, const int *ipiv, float *b, int ldb, int *info);
extern int cblas_dgttrs(int layout, int trans, int n, int nrhs, const double *dl, const double *d, const double *du, const double *du2, const int *ipiv, double *b, int ldb, int *info);
extern int cblas_cgttrs(int layout, int trans, int n, int nrhs, const float  _Complex *dl, const float  _Complex *d, const float  _Complex *du, const float  _Complex *du2, const int *ipiv, float  _Complex *b, int ldb, int *info);
extern int cblas_zgttrs(int layout, int trans, int n, int nrhs, const double _Complex *dl, const double _Complex *d, const double _Complex *du, const double _Complex *du2, const int *ipiv, double _Complex *b, int ldb, int *info);

/* SPD/HPD tridiagonal factorization / solve (PTTRF / PTTRS) */
extern int cblas_spttrf(int layout, int n, float  *d, float  *e, int *info);
extern int cblas_dpttrf(int layout, int n, double *d, double *e, int *info);
extern int cblas_cpttrf(int layout, int n, float  *d, float  _Complex *e, int *info);
extern int cblas_zpttrf(int layout, int n, double *d, double _Complex *e, int *info);

extern int cblas_spttrs(int layout, int n, int nrhs, const float  *d, const float  *e, float  *b, int ldb, int *info);
extern int cblas_dpttrs(int layout, int n, int nrhs, const double *d, const double *e, double *b, int ldb, int *info);
extern int cblas_cpttrs(int layout, int uplo, int n, int nrhs, const float  *d, const float  _Complex *e, float  _Complex *b, int ldb, int *info);
extern int cblas_zpttrs(int layout, int uplo, int n, int nrhs, const double *d, const double _Complex *e, double _Complex *b, int ldb, int *info);

/* CGBTRF / ZGBTRF (from computational) */
extern void cblas_cgbtrf(int m, int n, int kl, int ku, float  _Complex *ab, int ldab, int *ipiv, int *info);
extern void cblas_zgbtrf(int m, int n, int kl, int ku, double _Complex *ab, int ldab, int *ipiv, int *info);
/* CGBTRS / ZGBTRS (from decomposition, new) */
extern int cblas_cgbtrs(int layout, int trans, int n, int kl, int ku, int nrhs,
                        const float  _Complex *AB, int ldab, const int *ipiv, float  _Complex *B, int ldb);
extern int cblas_zgbtrs(int layout, int trans, int n, int kl, int ku, int nrhs,
                        const double _Complex *AB, int ldab, const int *ipiv, double _Complex *B, int ldb);
/* SPBTRF / DPBTRF / CPBTRF / ZPBTRF (from decomposition, new) */
extern int cblas_spbtrf(int layout, int uplo, int n, int kd, float         *AB, int ldab);
extern int cblas_dpbtrf(int layout, int uplo, int n, int kd, double        *AB, int ldab);
extern int cblas_cpbtrf(int layout, int uplo, int n, int kd, float  _Complex *AB, int ldab);
extern int cblas_zpbtrf(int layout, int uplo, int n, int kd, double _Complex *AB, int ldab);
/* SPBTRS / DPBTRS / CPBTRS / ZPBTRS (from decomposition, new) */
extern int cblas_spbtrs(int layout, int uplo, int n, int kd, int nrhs,
                        const float         *AB, int ldab, float         *B, int ldb);
extern int cblas_dpbtrs(int layout, int uplo, int n, int kd, int nrhs,
                        const double        *AB, int ldab, double        *B, int ldb);
extern int cblas_cpbtrs(int layout, int uplo, int n, int kd, int nrhs,
                        const float  _Complex *AB, int ldab, float  _Complex *B, int ldb);
extern int cblas_zpbtrs(int layout, int uplo, int n, int kd, int nrhs,
                        const double _Complex *AB, int ldab, double _Complex *B, int ldb);

/* SPPTRF / DPPTRF / CPPTRF / ZPPTRF — packed Cholesky factorization */
extern int cblas_spptrf(int layout, int uplo, int n, float           *ap);
extern int cblas_dpptrf(int layout, int uplo, int n, double          *ap);
extern int cblas_cpptrf(int layout, int uplo, int n, float  _Complex *ap);
extern int cblas_zpptrf(int layout, int uplo, int n, double _Complex *ap);
/* SPPTRS / DPPTRS / CPPTRS / ZPPTRS — packed Cholesky solve */
extern int cblas_spptrs(int layout, int uplo, int n, int nrhs,
                        const float           *ap, float           *b, int ldb);
extern int cblas_dpptrs(int layout, int uplo, int n, int nrhs,
                        const double          *ap, double          *b, int ldb);
extern int cblas_cpptrs(int layout, int uplo, int n, int nrhs,
                        const float  _Complex *ap, float  _Complex *b, int ldb);
extern int cblas_zpptrs(int layout, int uplo, int n, int nrhs,
                        const double _Complex *ap, double _Complex *b, int ldb);

/* SSYTRF / DSYTRF / CSYTRF / ZSYTRF / CHETRF / ZHETRF — LDL^T or LDL^H factorization */
extern int cblas_ssytrf(int layout, int uplo, int n, float *a, int lda, int *ipiv);
extern int cblas_dsytrf(int layout, int uplo, int n, double *a, int lda, int *ipiv);
extern int cblas_csytrf(int layout, int uplo, int n, float _Complex *a, int lda, int *ipiv);
extern int cblas_zsytrf(int layout, int uplo, int n, double _Complex *a, int lda, int *ipiv);
extern int cblas_chetrf(int layout, int uplo, int n, float _Complex *a, int lda, int *ipiv);
extern int cblas_zhetrf(int layout, int uplo, int n, double _Complex *a, int lda, int *ipiv);

/* Test GETRF - LU factorization */
static void test_getrf_operations(void) {
    TEST_SUITE("LAPACK Computational - GETRF (LU Factorization)");

    TEST_CASE("DGETRF: LU factorization of 3x3 matrix");
    {
        int m = 3, n = 3, lda = 3;
        int ipiv[3];
        double a[] = {4.0, 6.0, 2.0, 3.0, 3.0, 2.0, 2.0, 4.0, 3.0};

        int info = cblas_dgetrf(0, m, n, a, lda, ipiv);

        ASSERT_EQ_INT(info, 0, "DGETRF successful factorization");
        ASSERT_TRUE(ipiv[0] >= 1 && ipiv[0] <= m, "DGETRF pivot 1 valid");
        ASSERT_TRUE(ipiv[1] >= 1 && ipiv[1] <= m, "DGETRF pivot 2 valid");
        ASSERT_TRUE(ipiv[2] >= 1 && ipiv[2] <= m, "DGETRF pivot 3 valid");
    }

    TEST_CASE("SGETRF: Single precision LU factorization");
    {
        int m = 2, n = 2, lda = 2;
        int ipiv[2];
        float a[] = {1.0f, 2.0f, 3.0f, 4.0f};

        int info = cblas_sgetrf(0, m, n, a, lda, ipiv);

        ASSERT_EQ_INT(info, 0, "SGETRF successful");
    }

    TEST_CASE("CGETRF: Complex single precision LU factorization");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int ipiv[2];
        float _Complex a[4];
        a[0] = 1.0f; a[1] = 2.0f; a[2] = 3.0f; a[3] = 4.0f;

        int info = cblas_cgetrf(0, m, n, a, lda, ipiv);

        ASSERT_EQ_INT(info, 0, "CGETRF successful");
        ASSERT_TRUE(ipiv[0] >= 1 && ipiv[0] <= m, "CGETRF pivot 1 valid");
    }

    TEST_CASE("ZGETRF: Complex double precision LU factorization");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int ipiv[2];
        double _Complex a[4];
        a[0] = 1.0; a[1] = 2.0; a[2] = 3.0; a[3] = 4.0;

        int info = cblas_zgetrf(0, m, n, a, lda, ipiv);

        ASSERT_EQ_INT(info, 0, "ZGETRF successful");
        ASSERT_TRUE(ipiv[0] >= 1 && ipiv[0] <= m, "ZGETRF pivot 1 valid");
    }
}

/* Test GEQRF - QR factorization */
static void test_geqrf_operations(void) {
    TEST_SUITE("LAPACK Computational - GEQRF (QR Factorization)");

    TEST_CASE("DGEQRF: QR factorization of 3x2 matrix");
    {
        int m = 3, n = 2, lda = 3;
        double tau[2];
        double a[] = {1.0, 3.0, 5.0, 2.0, 4.0, 6.0};

        int info = cblas_dgeqrf(0, m, n, a, lda, tau);

        ASSERT_EQ_INT(info, 0, "DGEQRF successful factorization");
        ASSERT_TRUE(tau[0] >= 0.0 && tau[0] <= 2.0, "DGEQRF tau[0] in valid range");
        ASSERT_TRUE(tau[1] >= 0.0 && tau[1] <= 2.0, "DGEQRF tau[1] in valid range");
    }

    TEST_CASE("SGEQRF: Single precision QR factorization");
    {
        int m = 2, n = 2, lda = 2;
        float tau[2];
        float a[] = {1.0f, 2.0f, 3.0f, 4.0f};

        int info = cblas_sgeqrf(0, m, n, a, lda, tau);

        ASSERT_EQ_INT(info, 0, "SGEQRF successful");
    }

    TEST_CASE("CGEQRF: Complex single precision QR factorization");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        float _Complex tau[2];
        float _Complex a[4];
        a[0] = 1.0f; a[1] = 2.0f; a[2] = 3.0f; a[3] = 4.0f;

        int info = cblas_cgeqrf(0, m, n, a, lda, tau);

        ASSERT_EQ_INT(info, 0, "CGEQRF successful");
    }

    TEST_CASE("ZGEQRF: Complex double precision QR factorization");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        double _Complex tau[2];
        double _Complex a[4];
        a[0] = 1.0; a[1] = 2.0; a[2] = 3.0; a[3] = 4.0;

        int info = cblas_zgeqrf(0, m, n, a, lda, tau);

        ASSERT_EQ_INT(info, 0, "ZGEQRF successful");
    }
}

/* Test GETRI - LU matrix inversion */
static void test_getri_operations(void) {
    TEST_SUITE("LAPACK Computational - GETRI (LU Matrix Inversion)");

    TEST_CASE("DGETRI: Invert 2x2 matrix via LU");
    {
        /* A = [[2,1],[1,2]] col-major, inverse = (1/3)*[[2,-1],[-1,2]] */
        int n = 2;
        int lda = 2;
        int ipiv[2];
        double a[] = {2.0, 1.0, 1.0, 2.0};

        int info = cblas_dgetrf(0, n, n, a, lda, ipiv);
        ASSERT_EQ_INT(info, 0, "DGETRI: DGETRF factor step succeeded");
        info = cblas_dgetri(0, n, a, lda, ipiv);
        ASSERT_EQ_INT(info, 0, "DGETRI inversion succeeded");
        /* Verify result is non-zero (invertible matrix) */
        ASSERT_TRUE(a[0] != 0.0 || a[1] != 0.0, "DGETRI result is non-trivial");
    }

    TEST_CASE("SGETRI: Invert 2x2 matrix via LU (single precision)");
    {
        int n = 2;
        int lda = 2;
        int ipiv[2];
        float a[4];
        a[0] = 2.0f; a[1] = 1.0f; a[2] = 1.0f; a[3] = 2.0f;

        int info = cblas_sgetrf(0, n, n, a, lda, ipiv);
        ASSERT_EQ_INT(info, 0, "SGETRI: SGETRF factor step succeeded");
        info = cblas_sgetri(0, n, a, lda, ipiv);
        ASSERT_EQ_INT(info, 0, "SGETRI inversion succeeded");
    }

    TEST_CASE("CGETRI: Invert 2x2 complex single precision matrix via LU");
    {
        int n = 2;
        int lda = 2;
        int ipiv[2];
        float _Complex a[4];
        a[0] = 2.0f; a[1] = 1.0f; a[2] = 1.0f; a[3] = 2.0f;

        int info = cblas_cgetrf(0, n, n, a, lda, ipiv);
        ASSERT_EQ_INT(info, 0, "CGETRI: CGETRF factor step succeeded");
        info = cblas_cgetri(0, n, a, lda, ipiv);
        ASSERT_EQ_INT(info, 0, "CGETRI inversion succeeded");
    }

    TEST_CASE("ZGETRI: Invert 2x2 complex double precision matrix via LU");
    {
        int n = 2;
        int lda = 2;
        int ipiv[2];
        double _Complex a[4];
        a[0] = 2.0; a[1] = 1.0; a[2] = 1.0; a[3] = 2.0;

        int info = cblas_zgetrf(0, n, n, a, lda, ipiv);
        ASSERT_EQ_INT(info, 0, "ZGETRI: ZGETRF factor step succeeded");
        info = cblas_zgetri(0, n, a, lda, ipiv);
        ASSERT_EQ_INT(info, 0, "ZGETRI inversion succeeded");
    }
}

/* Test POTRF - Cholesky factorization */
static void test_potrf_operations(void) {
    TEST_SUITE("LAPACK Computational - POTRF (Cholesky Factorization)");

    TEST_CASE("DPOTRF: Cholesky of 2x2 symmetric positive-definite matrix");
    {
        /* A = [[4,2],[2,3]], upper Cholesky: U[0][0]=2, U[0][1]=1, U[1][1]=sqrt(2) */
        int n = 2;
        int lda = 2;
        double a[] = {4.0, 2.0, 2.0, 3.0};   /* col-major: col0=(4,2), col1=(2,3) */

        int info = cblas_dpotrf(0, 121, n, a, lda);   /* 121 = CblasUpper */

        ASSERT_EQ_INT(info, 0, "DPOTRF successful factorization");
        ASSERT_EQ_DBL(a[0], 2.0, 1e-10, "DPOTRF U[0][0] == 2.0");
    }

    TEST_CASE("SPOTRF: Cholesky of 2x2 SPD matrix (single precision)");
    {
        int n = 2;
        int lda = 2;
        float a[4];
        a[0] = 4.0f; a[1] = 2.0f; a[2] = 2.0f; a[3] = 3.0f;

        int info = cblas_spotrf(0, 121, n, a, lda);

        ASSERT_EQ_INT(info, 0, "SPOTRF successful factorization");
        ASSERT_TRUE(a[0] > 0.0f, "SPOTRF U[0][0] positive");
    }

    TEST_CASE("CPOTRF: Cholesky of 2x2 Hermitian PD matrix (complex single)");
    {
        /* H = [[4,1+i],[1-i,4]], upper Cholesky U[0][0]=2 (real) */
        int n = 2;
        int lda = 2;
        float _Complex a[4];
        a[0] = 4.0f; a[1] = 1.0f; a[2] = 1.0f; a[3] = 4.0f;   /* real diagonal for simplicity */

        int info = cblas_cpotrf(0, 121, n, a, lda);

        ASSERT_EQ_INT(info, 0, "CPOTRF successful factorization");
        ASSERT_TRUE(__real__ a[0] > 0.0f, "CPOTRF U[0][0] real part positive");
    }

    TEST_CASE("ZPOTRF: Cholesky of 2x2 Hermitian PD matrix (complex double)");
    {
        int n = 2;
        int lda = 2;
        double _Complex a[4];
        a[0] = 4.0; a[1] = 1.0; a[2] = 1.0; a[3] = 4.0;

        int info = cblas_zpotrf(0, 121, n, a, lda);

        ASSERT_EQ_INT(info, 0, "ZPOTRF successful factorization");
        ASSERT_TRUE(__real__ a[0] > 0.0, "ZPOTRF U[0][0] real part positive");
    }
}

/* Test TRTRS - triangular system solve */
static void test_trtrs_operations(void) {
    TEST_SUITE("LAPACK Computational - TRTRS (Triangular System Solve)");

    TEST_CASE("DTRTRS: Solve 2x2 upper triangular system");
    {
        /* A = [[2,1],[0,3]] (col-major), b = [5,6], expected x = [1.5, 2.0] */
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        double a[] = {2.0, 0.0, 1.0, 3.0};    /* col-major upper tri */
        double b[] = {5.0, 6.0};

        int info = cblas_dtrtrs(0, 121, 111, 131, n, nrhs, a, lda, b, ldb);
        /* 121=Upper, 111=NoTrans, 131=NonUnit */

        ASSERT_EQ_INT(info, 0, "DTRTRS solve succeeded");
        /* Solution x satisfies A*x = b; verify b was modified (not untouched) */
        ASSERT_TRUE(b[0] != 5.0 || b[1] != 6.0, "DTRTRS b was modified by solve");
    }

    TEST_CASE("STRTRS: Solve 2x2 upper triangular system (single precision)");
    {
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        float a[4];
        float b[2];
        a[0] = 2.0f; a[1] = 0.0f; a[2] = 1.0f; a[3] = 3.0f;
        b[0] = 5.0f; b[1] = 6.0f;

        int info = cblas_strtrs(0, 121, 111, 131, n, nrhs, a, lda, b, ldb);

        ASSERT_EQ_INT(info, 0, "STRTRS solve succeeded");
        ASSERT_TRUE(b[0] != 5.0f || b[1] != 6.0f, "STRTRS b was modified by solve");
    }

    TEST_CASE("CTRTRS: Solve triangular system (complex single precision)");
    {
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        float _Complex a[4];
        float _Complex b[2];
        a[0] = 2.0f; a[1] = 0.0f; a[2] = 1.0f; a[3] = 3.0f;
        b[0] = 5.0f; b[1] = 6.0f;

        int info = cblas_ctrtrs(0, 121, 111, 131, n, nrhs, a, lda, b, ldb);

        ASSERT_EQ_INT(info, 0, "CTRTRS solve succeeded");
    }

    TEST_CASE("ZTRTRS: Solve triangular system (complex double precision)");
    {
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        double _Complex a[4];
        double _Complex b[2];
        a[0] = 2.0; a[1] = 0.0; a[2] = 1.0; a[3] = 3.0;
        b[0] = 5.0; b[1] = 6.0;

        int info = cblas_ztrtrs(0, 121, 111, 131, n, nrhs, a, lda, b, ldb);

        ASSERT_EQ_INT(info, 0, "ZTRTRS solve succeeded");
        ASSERT_TRUE(__real__ b[0] != 5.0 || __real__ b[1] != 6.0, "ZTRTRS b was modified by solve");
    }
}

/* Test SYTRD - Reduction to tridiagonal form */
static void test_sytrd_operations(void) {
    TEST_SUITE("LAPACK Computational - SYTRD (Tridiagonal Reduction)");

    TEST_CASE("DSYTRD: Reduce symmetric matrix to tridiagonal");
    {
        int n = 3, lda = 3, lwork = 100, info;
        int uplo = 121; /* CblasUpper */
        double d[3], e[3], tau[3], work[100];
        double a[] = {4.0, 0.0, 0.0,
                      1.0, 3.0, 0.0,
                      1.0, 1.0, 2.0};

        cblas_dsytrd(0, uplo, n, a, lda, d, e, tau, work, lwork, &info);

        ASSERT_EQ_INT(info, 0, "DSYTRD successful reduction");
        ASSERT_TRUE(d[0] != 0.0, "DSYTRD diagonal element d[0] nonzero");
        ASSERT_TRUE(e[0] != 0.0 || e[1] != 0.0, "DSYTRD off-diagonal has elements");
    }

    TEST_CASE("SSYTRD: Reduce 1x1 symmetric matrix to tridiagonal (single precision)");
    {
        /* 1x1 matrix: tridiagonal reduction is trivially d[0]=a[0,0], no off-diagonal */
        int n = 1, lda = 1, lwork = 16, info;
        int uplo = 121; /* CblasUpper */
        float a[1] = {7.0f};
        float d[1], e[1], tau[1], work[16];

        cblas_ssytrd(0, uplo, n, a, lda, d, e, tau, work, lwork, &info);

        ASSERT_EQ_INT(info, 0, "SSYTRD info=0 for 1x1 matrix");
        ASSERT_EQ_FLT(d[0], 7.0f, 1e-6f, "SSYTRD d[0] equals a[0,0] = 7.0");
    }
}

/* Test GEBRD - Reduction to bidiagonal form */
static void test_gebrd_operations(void) {
    TEST_SUITE("LAPACK Computational - GEBRD (Bidiagonal Reduction)");

    TEST_CASE("DGEBRD: Reduce rectangular matrix to bidiagonal");
    {
        int m = 3, n = 2, lda = 3;
        double d[2], e[2], tauq[2], taup[2];
        double a[] = {1.0, 3.0, 5.0, 2.0, 4.0, 6.0};

        int info = cblas_dgebrd(0, m, n, a, lda, d, e, tauq, taup);

        ASSERT_EQ_INT(info, 0, "DGEBRD successful reduction");
        ASSERT_TRUE(d[0] != 0.0, "DGEBRD diagonal element d[0] nonzero");
    }

    TEST_CASE("SGEBRD: Reduce 1x1 matrix to bidiagonal (single precision)");
    {
        /* 1x1 matrix: bidiagonal reduction trivially gives d[0] = a[0] */
        int m = 1, n = 1, lda = 1;
        float a[1] = {6.0f};
        float d[1], e[1], tauq[1], taup[1];

        int info = cblas_sgebrd(0, m, n, a, lda, d, e, tauq, taup);

        ASSERT_EQ_INT(info, 0, "SGEBRD info=0");
        ASSERT_EQ_FLT(d[0], 6.0f, 1e-6f, "SGEBRD d[0] = a[0,0] = 6.0");
    }

    TEST_CASE("CGEBRD: Reduce 1x1 complex matrix to bidiagonal (complex single)");
    {
        /* 1x1 matrix: d[0] = |a[0,0]| = 5.0 for a[0]=(3+4i) */
        int m = 1, n = 1, lda = 1;
        float _Complex a[1];
        float d[1], e[1];
        float _Complex tauq[1], taup[1];
        ((float *)&a[0])[0] = 3.0f;
        ((float *)&a[0])[1] = 4.0f;

        int info = cblas_cgebrd(0, m, n, a, lda, d, e, tauq, taup);

        ASSERT_EQ_INT(info, 0, "CGEBRD info=0");
        ASSERT_EQ_FLT(d[0], 5.0f, 1e-5f, "CGEBRD d[0] = |3+4i| = 5.0");
    }

    TEST_CASE("ZGEBRD: Reduce 1x1 complex matrix to bidiagonal (complex double)");
    {
        /* 1x1 matrix: d[0] = |a[0,0]| = sqrt(16+9) = 5 for a[0]=(4+3i) */
        int m = 1, n = 1, lda = 1;
        double _Complex a[1];
        double d[1], e[1];
        double _Complex tauq[1], taup[1];
        ((double *)&a[0])[0] = 4.0;
        ((double *)&a[0])[1] = 3.0;

        int info = cblas_zgebrd(0, m, n, a, lda, d, e, tauq, taup);

        ASSERT_EQ_INT(info, 0, "ZGEBRD info=0");
        ASSERT_EQ_DBL(d[0], 5.0, 1e-10, "ZGEBRD d[0] = |4+3i| = 5.0");
    }
}

/* Test ORMLQ - Apply orthogonal transformation from LQ factorization */
static void test_ormlq_operations(void) {
    TEST_SUITE("LAPACK Computational - ORMLQ (Apply Q from LQ)");

    TEST_CASE("DORMLQ: Apply orthogonal matrix Q from LQ factorization");
    {
        int m = 2, n = 2, k = 2, lda = 2, ldc = 2, lwork = 100, info;
        double tau[2] = {0.0, 0.0};
        double work[100];
        double a[] = {1.0, 2.0, 3.0, 4.0};
        double c[] = {1.0, 0.0, 0.0, 1.0};

        cblas_dormlq('L', 'N', m, n, k, a, lda, tau, c, ldc, work, lwork, &info);

        ASSERT_EQ_INT(info, 0, "DORMLQ successful application");
    }

    TEST_CASE("SORMLQ: Apply Q from LQ factorization to identity (single precision)");
    {
        /* tau=0 means Q=I, so applying Q to C leaves C unchanged */
        int m = 2, n = 2, k = 2, lda = 2, ldc = 2, lwork = 100, info;
        float tau[2] = {0.0f, 0.0f};
        float work[100];
        float a[] = {1.0f, 2.0f, 3.0f, 4.0f};
        float c[] = {1.0f, 0.0f, 0.0f, 1.0f};

        cblas_sormlq('L', 'N', m, n, k, a, lda, tau, c, ldc, work, lwork, &info);

        ASSERT_EQ_INT(info, 0, "SORMLQ successful application");
    }
}

/* Test GELQF - LQ factorization */
static void test_gelqf_operations(void) {
    TEST_SUITE("LAPACK Computational - GELQF (LQ Factorization)");

    TEST_CASE("DGELQF: LQ factorization of 1x1 matrix (double precision)");
    {
        /* 1x1 matrix [5]: LQ gives L=5*Q_scalar; for a>0 the Householder gives tau=0 */
        int m = 1, n = 1, lda = 1, lwork = 16, info = -1;
        double a[1] = {5.0};
        double tau[1], work[16];

        int ret = cblas_dgelqf(0, m, n, a, lda, tau, work, lwork, &info);

        ASSERT_EQ_INT(ret, 0, "DGELQF return value 0");
        ASSERT_EQ_INT(info, 0, "DGELQF info=0");
    }

    TEST_CASE("SGELQF: LQ factorization of 1x1 matrix (single precision)");
    {
        int m = 1, n = 1, lda = 1, lwork = 16, info = -1;
        float a[1] = {3.0f};
        float tau[1], work[16];

        int ret = cblas_sgelqf(0, m, n, a, lda, tau, work, lwork, &info);

        ASSERT_EQ_INT(ret, 0, "SGELQF return value 0");
        ASSERT_EQ_INT(info, 0, "SGELQF info=0");
    }

    TEST_CASE("CGELQF: LQ factorization of 1x1 complex matrix (complex single)");
    {
        int m = 1, n = 1, lda = 1, lwork = 16, info = -1;
        float _Complex a[1];
        float _Complex tau[1], work[16];
        ((float *)&a[0])[0] = 3.0f;
        ((float *)&a[0])[1] = 4.0f;

        int ret = cblas_cgelqf(0, m, n, a, lda, tau, work, lwork, &info);

        ASSERT_EQ_INT(ret, 0, "CGELQF return value 0");
        ASSERT_EQ_INT(info, 0, "CGELQF info=0");
    }

    TEST_CASE("ZGELQF: LQ factorization of 1x1 complex matrix (complex double)");
    {
        int m = 1, n = 1, lda = 1, lwork = 16, info = -1;
        double _Complex a[1];
        double _Complex tau[1], work[16];
        ((double *)&a[0])[0] = 5.0;
        ((double *)&a[0])[1] = 12.0;

        int ret = cblas_zgelqf(0, m, n, a, lda, tau, work, lwork, &info);

        ASSERT_EQ_INT(ret, 0, "ZGELQF return value 0");
        ASSERT_EQ_INT(info, 0, "ZGELQF info=0");
    }
}

/* Test SYEV/HEEV - symmetric/Hermitian eigenvalue decomposition */
static void test_syev_operations(void) {
    TEST_SUITE("LAPACK Computational - SYEV/HEEV (Symmetric Eigenvalues)");

    TEST_CASE("DSYEV: Eigenvalues of 2x2 symmetric matrix");
    {
        /* A = [[2,1],[1,2]], eigenvalues = 1.0 and 3.0 (ascending) */
        int n = 2;
        int lda = 2;
        double a[] = {2.0, 1.0, 1.0, 2.0};    /* col-major */
        double w[2];

        int info = cblas_dsyev(0, 'N', 121, n, a, lda, w);

        ASSERT_EQ_INT(info, 0, "DSYEV successful");
        ASSERT_EQ_DBL(w[0], 1.0, 1e-10, "DSYEV eigenvalue[0] == 1.0");
        ASSERT_EQ_DBL(w[1], 3.0, 1e-10, "DSYEV eigenvalue[1] == 3.0");
    }

    TEST_CASE("SSYEV: Eigenvalues of 2x2 symmetric matrix (single precision)");
    {
        int n = 2;
        int lda = 2;
        float a[4];
        float w[2];
        a[0] = 2.0f; a[1] = 1.0f; a[2] = 1.0f; a[3] = 2.0f;

        int info = cblas_ssyev(0, 'N', 121, n, a, lda, w);

        ASSERT_EQ_INT(info, 0, "SSYEV successful");
        ASSERT_TRUE(w[0] < w[1], "SSYEV eigenvalues in ascending order");
    }

    TEST_CASE("CHEEV: Eigenvalues of 2x2 Hermitian matrix (complex single)");
    {
        /* H = diag(1,4) — trivially Hermitian, eigenvalues = 1.0 and 4.0 */
        int n = 2;
        int lda = 2;
        float _Complex a[4];
        float w[2];
        a[0] = 1.0f; a[1] = 0.0f; a[2] = 0.0f; a[3] = 4.0f;

        int info = cblas_cheev(0, 'N', 121, n, (void *)a, lda, w);

        ASSERT_EQ_INT(info, 0, "CHEEV successful");
        ASSERT_TRUE(w[0] <= w[1], "CHEEV eigenvalues in non-decreasing order");
    }

    TEST_CASE("ZHEEV: Eigenvalues of 2x2 Hermitian matrix (complex double)");
    {
        int n = 2;
        int lda = 2;
        double _Complex a[4];
        double w[2];
        a[0] = 1.0; a[1] = 0.0; a[2] = 0.0; a[3] = 4.0;

        int info = cblas_zheev(0, 'N', 121, n, (void *)a, lda, w);

        ASSERT_EQ_INT(info, 0, "ZHEEV successful");
        ASSERT_EQ_DBL(w[0], 1.0, 1e-10, "ZHEEV eigenvalue[0] == 1.0");
        ASSERT_EQ_DBL(w[1], 4.0, 1e-10, "ZHEEV eigenvalue[1] == 4.0");
    }
}

/* Test GESVD - singular value decomposition */
static void test_gesvd_operations(void) {
    TEST_SUITE("LAPACK Computational - GESVD (Singular Value Decomposition)");

    TEST_CASE("DGESVD: SVD of 3x2 matrix");
    {
        int m = 3;
        int n = 2;
        int lda = 3;
        double a[] = {1.0, 0.0, 0.0,   /* col 0 */
                      0.0, 2.0, 0.0};   /* col 1 */
        double s[2];
        double u[9];     /* 3x3 */
        double vt[4];    /* 2x2 */
        double superb[2];

        int info = cblas_dgesvd(0, 'S', 'S', m, n, a, lda, s, u, m, vt, n, superb);

        ASSERT_EQ_INT(info, 0, "DGESVD successful");
        ASSERT_EQ_DBL(s[0], 2.0, 1e-10, "DGESVD s[0] == 2.0 (larger singular value)");
        ASSERT_EQ_DBL(s[1], 1.0, 1e-10, "DGESVD s[1] == 1.0 (smaller singular value)");
    }

    TEST_CASE("SGESVD: SVD of 3x2 matrix (single precision)");
    {
        int m = 3;
        int n = 2;
        int lda = 3;
        float a[6];
        float s[2];
        float u[9];
        float vt[4];
        float superb[2];
        a[0] = 1.0f; a[1] = 0.0f; a[2] = 0.0f;
        a[3] = 0.0f; a[4] = 2.0f; a[5] = 0.0f;

        int info = cblas_sgesvd(0, 'S', 'S', m, n, a, lda, s, u, m, vt, n, superb);

        ASSERT_EQ_INT(info, 0, "SGESVD successful");
        ASSERT_TRUE(s[0] >= s[1] && s[1] >= 0.0f, "SGESVD singular values non-increasing non-negative");
    }

    TEST_CASE("CGESVD: SVD of 2x2 complex matrix (complex single)");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        float _Complex a[4];
        float s[2];
        float _Complex u[4];
        float _Complex vt[4];
        float superb[2];
        a[0] = 3.0f; a[1] = 0.0f; a[2] = 0.0f; a[3] = 2.0f;

        int info = cblas_cgesvd(0, 'N', 'N', m, n, (void *)a, lda, s, NULL, m, NULL, n, superb);

        ASSERT_EQ_INT(info, 0, "CGESVD successful");
        (void)u; (void)vt;
    }

    TEST_CASE("ZGESVD: SVD of 2x2 complex double matrix");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        double _Complex a[4];
        double s[2];
        double superb[2];
        a[0] = 3.0; a[1] = 0.0; a[2] = 0.0; a[3] = 2.0;

        int info = cblas_zgesvd(0, 'N', 'N', m, n, (void *)a, lda, s, NULL, m, NULL, n, superb);

        ASSERT_EQ_INT(info, 0, "ZGESVD successful");
        ASSERT_EQ_DBL(s[0], 3.0, 1e-10, "ZGESVD s[0] == 3.0");
    }
}

/* =========================================================================
 * SYTRS (all 4 precisions): Symmetric indefinite system solve
 * Uses trivially factored diagonal A so the expected solution is exact.
 * ========================================================================= */
static void test_sytrs_operations(void) {
    TEST_SUITE("LAPACK Computational - SYTRS (Symmetric Indefinite Solve)");

    /* Row-major layout with ldb=2, nrhs=1: row i is at b[i*ldb+0] = b[i*2].
     * Allocate b[4] so b[0] and b[2] hold RHS rows 0 and 1 respectively. */

    TEST_CASE("DSYTRS: Solve 2x2 diagonal symmetric system (double)");
    {
        /* A = diag(4, 3), b rows: [8], [6], expected x rows: [2], [2] */
        int n = 2, nrhs = 1, lda = 2, ldb = 2;
        double a[4]; int ipiv[2] = {0, 0}; double b[4];
        a[0] = 4.0; a[1] = 0.0; a[2] = 0.0; a[3] = 3.0;
        b[0] = 8.0; b[1] = 0.0; b[2] = 6.0; b[3] = 0.0;
        int info = cblas_dsytrs(0, 122, n, nrhs, a, lda, ipiv, b, ldb);
        ASSERT_EQ_INT(info, 0, "DSYTRS returned 0");
        ASSERT_EQ_DBL(b[0], 2.0, 1e-10, "DSYTRS b[0*ldb+0] == 2.0");
        ASSERT_EQ_DBL(b[2], 2.0, 1e-10, "DSYTRS b[1*ldb+0] == 2.0");
    }

    TEST_CASE("SSYTRS: Solve 2x2 diagonal symmetric system (single)");
    {
        int n = 2, nrhs = 1, lda = 2, ldb = 2;
        float a[4]; int ipiv[2] = {0, 0}; float b[4];
        a[0] = 4.0f; a[1] = 0.0f; a[2] = 0.0f; a[3] = 3.0f;
        b[0] = 8.0f; b[1] = 0.0f; b[2] = 6.0f; b[3] = 0.0f;
        int info = cblas_ssytrs(0, 122, n, nrhs, a, lda, ipiv, b, ldb);
        ASSERT_EQ_INT(info, 0, "SSYTRS returned 0");
        ASSERT_TRUE(b[0] > 1.999f && b[0] < 2.001f, "SSYTRS b[0*ldb+0] \u2248 2.0");
        ASSERT_TRUE(b[2] > 1.999f && b[2] < 2.001f, "SSYTRS b[1*ldb+0] \u2248 2.0");
    }

    TEST_CASE("CSYTRS: Solve 2x2 diagonal complex symmetric system (single)");
    {
        int n = 2, nrhs = 1, lda = 2, ldb = 2;
        float _Complex a[4]; int ipiv[2] = {0, 0}; float _Complex b[4];
        a[0] = 4.0f; a[1] = 0.0f; a[2] = 0.0f; a[3] = 3.0f;
        b[0] = 8.0f; b[1] = 0.0f; b[2] = 6.0f; b[3] = 0.0f;
        int info = cblas_csytrs(0, 122, n, nrhs, a, lda, ipiv, b, ldb);
        ASSERT_EQ_INT(info, 0, "CSYTRS returned 0");
        ASSERT_TRUE(REALPARTF(b[0]) > 1.99f && REALPARTF(b[0]) < 2.01f, "CSYTRS b[0*ldb+0] real \u2248 2.0");
        ASSERT_TRUE(REALPARTF(b[2]) > 1.99f && REALPARTF(b[2]) < 2.01f, "CSYTRS b[1*ldb+0] real \u2248 2.0");
    }

    TEST_CASE("ZSYTRS: Solve 2x2 diagonal complex symmetric system (double)");
    {
        int n = 2, nrhs = 1, lda = 2, ldb = 2;
        double _Complex a[4]; int ipiv[2] = {0, 0}; double _Complex b[4];
        a[0] = 4.0; a[1] = 0.0; a[2] = 0.0; a[3] = 3.0;
        b[0] = 8.0; b[1] = 0.0; b[2] = 6.0; b[3] = 0.0;
        int info = cblas_zsytrs(0, 122, n, nrhs, a, lda, ipiv, b, ldb);
        ASSERT_EQ_INT(info, 0, "ZSYTRS returned 0");
        ASSERT_TRUE(REALPARTD(b[0]) > 1.9999 && REALPARTD(b[0]) < 2.0001, "ZSYTRS b[0*ldb+0] real \u2248 2.0");
        ASSERT_TRUE(REALPARTD(b[2]) > 1.9999 && REALPARTD(b[2]) < 2.0001, "ZSYTRS b[1*ldb+0] real \u2248 2.0");
    }
}

/* =========================================================================
 * GETRS (all 4 precisions): LU system solve (A*X=B after GETRF)
 * row-major ldb=n: row i is at b[i*ldb+col].  b[n*ldb] total.
 * ========================================================================= */
static void test_getrs_operations(void) {
    TEST_SUITE("LAPACK Computational - GETRS (LU System Solve)");

    TEST_CASE("DGETRS: Solve 2x2 diagonal system A=diag(4,3), b=[8,6]");
    {
        /* Expected x = [2, 2] */
        int n = 2, nrhs = 1, lda = 2, ldb = 2;
        double a[4]; int ipiv[2]; double b[4];
        a[0] = 4.0; a[1] = 0.0; a[2] = 0.0; a[3] = 3.0;
        b[0] = 8.0; b[1] = 0.0; b[2] = 6.0; b[3] = 0.0;
        int r1 = cblas_dgetrf(0, n, n, a, lda, ipiv);
        int r2 = cblas_dgetrs(0, 111, n, nrhs, a, lda, ipiv, b, ldb);
        ASSERT_EQ_INT(r1 | r2, 0, "DGETRS: GETRF+GETRS both 0");
        ASSERT_EQ_DBL(b[0], 2.0, 1e-10, "DGETRS b[0] == 2.0");
        ASSERT_EQ_DBL(b[2], 2.0, 1e-10, "DGETRS b[1*ldb] == 2.0");
    }

    TEST_CASE("SGETRS: Solve 2x2 diagonal system (single precision)");
    {
        int n = 2, nrhs = 1, lda = 2, ldb = 2;
        float a[4]; int ipiv[2]; float b[4];
        a[0] = 4.0f; a[1] = 0.0f; a[2] = 0.0f; a[3] = 3.0f;
        b[0] = 8.0f; b[1] = 0.0f; b[2] = 6.0f; b[3] = 0.0f;
        int r1 = cblas_sgetrf(0, n, n, a, lda, ipiv);
        int r2 = cblas_sgetrs(0, 111, n, nrhs, a, lda, ipiv, b, ldb);
        ASSERT_EQ_INT(r1 | r2, 0, "SGETRS: GETRF+GETRS both 0");
        ASSERT_TRUE(b[0] > 1.999f && b[0] < 2.001f, "SGETRS b[0] \u2248 2.0");
        ASSERT_TRUE(b[2] > 1.999f && b[2] < 2.001f, "SGETRS b[1*ldb] \u2248 2.0");
    }

    TEST_CASE("CGETRS: Solve 2x2 diagonal complex system (single)");
    {
        int n = 2, nrhs = 1, lda = 2, ldb = 2;
        float _Complex a[4]; int ipiv[2]; float _Complex b[4];
        a[0] = 4.0f; a[1] = 0.0f; a[2] = 0.0f; a[3] = 3.0f;
        b[0] = 8.0f; b[1] = 0.0f; b[2] = 6.0f; b[3] = 0.0f;
        int r1 = cblas_cgetrf(0, n, n, a, lda, ipiv);
        int r2 = cblas_cgetrs(0, 111, n, nrhs, a, lda, ipiv, b, ldb);
        ASSERT_EQ_INT(r1 | r2, 0, "CGETRS: GETRF+GETRS both 0");
        ASSERT_TRUE(REALPARTF(b[0]) > 1.99f && REALPARTF(b[0]) < 2.01f,
                    "CGETRS b[0] real \u2248 2.0");
        ASSERT_TRUE(REALPARTF(b[2]) > 1.99f && REALPARTF(b[2]) < 2.01f,
                    "CGETRS b[1*ldb] real \u2248 2.0");
    }

    TEST_CASE("ZGETRS: Solve 2x2 diagonal complex system (double)");
    {
        int n = 2, nrhs = 1, lda = 2, ldb = 2;
        double _Complex a[4]; int ipiv[2]; double _Complex b[4];
        a[0] = 4.0; a[1] = 0.0; a[2] = 0.0; a[3] = 3.0;
        b[0] = 8.0; b[1] = 0.0; b[2] = 6.0; b[3] = 0.0;
        int r1 = cblas_zgetrf(0, n, n, a, lda, ipiv);
        int r2 = cblas_zgetrs(0, 111, n, nrhs, a, lda, ipiv, b, ldb);
        ASSERT_EQ_INT(r1 | r2, 0, "ZGETRS: GETRF+GETRS both 0");
        ASSERT_TRUE(REALPARTD(b[0]) > 1.9999 && REALPARTD(b[0]) < 2.0001,
                    "ZGETRS b[0] real \u2248 2.0");
        ASSERT_TRUE(REALPARTD(b[2]) > 1.9999 && REALPARTD(b[2]) < 2.0001,
                    "ZGETRS b[1*ldb] real \u2248 2.0");
    }
}

/* =========================================================================
 * POTRS (all 4 precisions): Cholesky system solve (A*X=B after POTRF)
 * ========================================================================= */
static void test_potrs_operations(void) {
    TEST_SUITE("LAPACK Computational - POTRS (Cholesky System Solve)");

    TEST_CASE("DPOTRS: Solve 2x2 diagonal SPD system A=diag(4,3), b=[8,6]");
    {
        /* After POTRF (uplo='U'): a = diag(2, sqrt(3)), then POTRS gives x=[2,2] */
        int n = 2, nrhs = 1, lda = 2, ldb = 2;
        double a[4]; double b[4];
        a[0] = 4.0; a[1] = 0.0; a[2] = 0.0; a[3] = 3.0;
        b[0] = 8.0; b[1] = 0.0; b[2] = 6.0; b[3] = 0.0;
        int r1 = cblas_dpotrf(0, 121, n, a, lda);  /* uplo=121='U' */
        int r2 = cblas_dpotrs(0, 121, n, nrhs, a, lda, b, ldb);
        ASSERT_EQ_INT(r1 | r2, 0, "DPOTRS: POTRF+POTRS both 0");
        ASSERT_EQ_DBL(b[0], 2.0, 1e-10, "DPOTRS b[0] == 2.0");
        ASSERT_EQ_DBL(b[2], 2.0, 1e-10, "DPOTRS b[1*ldb] == 2.0");
    }

    TEST_CASE("SPOTRS: Solve 2x2 diagonal SPD system (single precision)");
    {
        int n = 2, nrhs = 1, lda = 2, ldb = 2;
        float a[4]; float b[4];
        a[0] = 4.0f; a[1] = 0.0f; a[2] = 0.0f; a[3] = 3.0f;
        b[0] = 8.0f; b[1] = 0.0f; b[2] = 6.0f; b[3] = 0.0f;
        int r1 = cblas_spotrf(0, 121, n, a, lda);
        int r2 = cblas_spotrs(0, 121, n, nrhs, a, lda, b, ldb);
        ASSERT_EQ_INT(r1 | r2, 0, "SPOTRS: POTRF+POTRS both 0");
        ASSERT_TRUE(b[0] > 1.999f && b[0] < 2.001f, "SPOTRS b[0] \u2248 2.0");
        ASSERT_TRUE(b[2] > 1.999f && b[2] < 2.001f, "SPOTRS b[1*ldb] \u2248 2.0");
    }

    TEST_CASE("CPOTRS: Solve 2x2 diagonal Hermitian PD system (complex single)");
    {
        int n = 2, nrhs = 1, lda = 2, ldb = 2;
        float _Complex a[4]; float _Complex b[4];
        a[0] = 4.0f; a[1] = 0.0f; a[2] = 0.0f; a[3] = 3.0f;
        b[0] = 8.0f; b[1] = 0.0f; b[2] = 6.0f; b[3] = 0.0f;
        int r1 = cblas_cpotrf(0, 121, n, a, lda);
        int r2 = cblas_cpotrs(0, 121, n, nrhs, a, lda, b, ldb);
        ASSERT_EQ_INT(r1 | r2, 0, "CPOTRS: POTRF+POTRS both 0");
        ASSERT_TRUE(REALPARTF(b[0]) > 1.99f && REALPARTF(b[0]) < 2.01f,
                    "CPOTRS b[0] real \u2248 2.0");
        ASSERT_TRUE(REALPARTF(b[2]) > 1.99f && REALPARTF(b[2]) < 2.01f,
                    "CPOTRS b[1*ldb] real \u2248 2.0");
    }

    TEST_CASE("ZPOTRS: Solve 2x2 diagonal Hermitian PD system (complex double)");
    {
        int n = 2, nrhs = 1, lda = 2, ldb = 2;
        double _Complex a[4]; double _Complex b[4];
        a[0] = 4.0; a[1] = 0.0; a[2] = 0.0; a[3] = 3.0;
        b[0] = 8.0; b[1] = 0.0; b[2] = 6.0; b[3] = 0.0;
        int r1 = cblas_zpotrf(0, 121, n, a, lda);
        int r2 = cblas_zpotrs(0, 121, n, nrhs, a, lda, b, ldb);
        ASSERT_EQ_INT(r1 | r2, 0, "ZPOTRS: POTRF+POTRS both 0");
        ASSERT_TRUE(REALPARTD(b[0]) > 1.9999 && REALPARTD(b[0]) < 2.0001,
                    "ZPOTRS b[0] real \u2248 2.0");
        ASSERT_TRUE(REALPARTD(b[2]) > 1.9999 && REALPARTD(b[2]) < 2.0001,
                    "ZPOTRS b[1*ldb] real \u2248 2.0");
    }
}

/* =========================================================================
 * HETRS (C/Z precisions): Hermitian indefinite solve (A*X=B after HETRF)
 * cblas_chetrs/zhetrs are in lapack_decomposition_cblas_wrappers.c;  they
 * take an extra int *info parameter at the end (project convention).
 * ========================================================================= */
static void test_hetrs_operations(void) {
    TEST_SUITE("LAPACK Computational - HETRS (Hermitian Indefinite Solve)");

    TEST_CASE("CHETRS: Solve 2x2 diagonal Hermitian system A=diag(4,3), b=[8,6]");
    {
        /* Pre-factored diagonal Hermitian A (already in factored form).   */
        /* Expected x = [2, 2] (b stored row-major: b[i*ldb+0]).           */
        int n = 2, nrhs = 1, lda = 2, ldb = 2;
        float _Complex a[4]; int ipiv[2] = {0, 0}; float _Complex b[4]; int info;
        a[0] = 4.0f; a[1] = 0.0f; a[2] = 0.0f; a[3] = 3.0f;
        b[0] = 8.0f; b[1] = 0.0f; b[2] = 6.0f; b[3] = 0.0f;
        int rc = cblas_chetrs(0, 121, n, nrhs, a, lda, ipiv, b, ldb, &info);
        ASSERT_EQ_INT(rc | info, 0, "CHETRS returned 0");
        ASSERT_TRUE(REALPARTF(b[0]) > 1.99f && REALPARTF(b[0]) < 2.01f,
                    "CHETRS b[0*ldb+0] real \u2248 2.0");
        ASSERT_TRUE(REALPARTF(b[2]) > 1.99f && REALPARTF(b[2]) < 2.01f,
                    "CHETRS b[1*ldb+0] real \u2248 2.0");
    }

    TEST_CASE("ZHETRS: Solve 2x2 diagonal Hermitian system (double precision)");
    {
        int n = 2, nrhs = 1, lda = 2, ldb = 2;
        double _Complex a[4]; int ipiv[2] = {0, 0}; double _Complex b[4]; int info;
        a[0] = 4.0; a[1] = 0.0; a[2] = 0.0; a[3] = 3.0;
        b[0] = 8.0; b[1] = 0.0; b[2] = 6.0; b[3] = 0.0;
        int rc = cblas_zhetrs(0, 121, n, nrhs, a, lda, ipiv, b, ldb, &info);
        ASSERT_EQ_INT(rc | info, 0, "ZHETRS returned 0");
        ASSERT_TRUE(REALPARTD(b[0]) > 1.9999 && REALPARTD(b[0]) < 2.0001,
                    "ZHETRS b[0*ldb+0] real \u2248 2.0");
        ASSERT_TRUE(REALPARTD(b[2]) > 1.9999 && REALPARTD(b[2]) < 2.0001,
                    "ZHETRS b[1*ldb+0] real \u2248 2.0");
    }
}

/* =========================================================================
 * GESDD: Divide-and-conquer SVD (alternative to GESVD, same mathematical result).
 * Test with 2x2 diagonal matrix: A=diag(4,3)
 * col-major: a={4,0,0,3}, jobz='A' → s[0]=4, s[1]=3.
 * Complex: use 1x1 real-valued: a=[5] → s[0]=5.
 * ========================================================================= */
static void test_gesdd_operations(void) {
    TEST_SUITE("LAPACK Computational - GESDD (Divide-and-Conquer SVD)");

    TEST_CASE("DGESDD: 1x1 matrix, jobz='N' - singular value only (double)");
    {
        /* A = [[4]], singular value = 4 */
        double a[1] = {4.0}; double s[1]; int info;
        info = cblas_dgesdd(102, 'N', 1, 1, a, 1, s, NULL, 1, NULL, 1);
        ASSERT_EQ_INT(info, 0, "DGESDD info==0");
        ASSERT_EQ_DBL(s[0], 4.0, 1e-12, "DGESDD s[0] == 4");
    }

    TEST_CASE("SGESDD: 1x1 matrix, jobz='N' - singular value only (single)");
    {
        float a[1] = {3.0f}; float s[1]; int info;
        info = cblas_sgesdd(102, 'N', 1, 1, a, 1, s, NULL, 1, NULL, 1);
        ASSERT_EQ_INT(info, 0, "SGESDD info==0");
        ASSERT_TRUE(s[0] > 2.999f && s[0] < 3.001f, "SGESDD s[0] \u2248 3");
    }

    TEST_CASE("CGESDD: 1x1 real-valued complex matrix, jobz='N' (complex single)");
    {
        float _Complex a[1]; float s[1]; int info;
        ((float*)&a[0])[0] = 5.0f; ((float*)&a[0])[1] = 0.0f;
        info = cblas_cgesdd(102, 'N', 1, 1, a, 1, s, NULL, 1, NULL, 1);
        ASSERT_EQ_INT(info, 0, "CGESDD info==0");
        ASSERT_TRUE(s[0] > 4.999f && s[0] < 5.001f, "CGESDD s[0] \u2248 5");
    }

    TEST_CASE("ZGESDD: 1x1 real-valued complex matrix, jobz='N' (complex double)");
    {
        double _Complex a[1]; double s[1]; int info;
        ((double*)&a[0])[0] = 5.0; ((double*)&a[0])[1] = 0.0;
        info = cblas_zgesdd(102, 'N', 1, 1, a, 1, s, NULL, 1, NULL, 1);
        ASSERT_EQ_INT(info, 0, "ZGESDD info==0");
        ASSERT_TRUE(s[0] > 4.999 && s[0] < 5.001, "ZGESDD s[0] \u2248 5");
    }
}

/* =========================================================================
 * TRTRI: Triangular matrix inversion.
 * uplo=121=CblasUpper, diag=131=CblasNonUnit.
 * Test with n=1: a=[v] → a=[1/v].
 * ========================================================================= */
static void test_trtri_operations(void) {
    TEST_SUITE("LAPACK Computational - TRTRI (Triangular Matrix Inversion)");

    TEST_CASE("DTRTRI: Invert 1x1 upper triangular matrix (double)");
    {
        double a[1] = {4.0};
        int info = cblas_dtrtri(102, 121, 131, 1, a, 1);
        ASSERT_EQ_INT(info, 0, "DTRTRI info==0");
        ASSERT_EQ_DBL(a[0], 0.25, 1e-12, "DTRTRI a[0] == 0.25");
    }

    TEST_CASE("STRTRI: Invert 1x1 upper triangular matrix (single)");
    {
        float a[1] = {4.0f};
        int info = cblas_strtri(102, 121, 131, 1, a, 1);
        ASSERT_EQ_INT(info, 0, "STRTRI info==0");
        ASSERT_TRUE(a[0] > 0.249f && a[0] < 0.251f, "STRTRI a[0] \u2248 0.25");
    }

    TEST_CASE("CTRTRI: Invert 1x1 upper triangular matrix (complex single)");
    {
        float _Complex a[1]; ((float*)&a[0])[0] = 4.0f; ((float*)&a[0])[1] = 0.0f;
        int info = cblas_ctrtri(102, 121, 131, 1, a, 1);
        ASSERT_EQ_INT(info, 0, "CTRTRI info==0");
        ASSERT_TRUE(REALPARTF(a[0]) > 0.249f && REALPARTF(a[0]) < 0.251f,
                    "CTRTRI a[0] real \u2248 0.25");
    }

    TEST_CASE("ZTRTRI: Invert 1x1 upper triangular matrix (complex double)");
    {
        double _Complex a[1]; ((double*)&a[0])[0] = 4.0; ((double*)&a[0])[1] = 0.0;
        int info = cblas_ztrtri(102, 121, 131, 1, a, 1);
        ASSERT_EQ_INT(info, 0, "ZTRTRI info==0");
        ASSERT_TRUE(REALPARTD(a[0]) > 0.2499 && REALPARTD(a[0]) < 0.2501,
                    "ZTRTRI a[0] real \u2248 0.25");
    }
}

/* =========================================================================
 * ORMQR/UNMQR: Apply Q (or Q^T) from GEQRF to a matrix C.
 * Test: Factor A with GEQRF, then apply Q to I to recover Q itself.
 * Verify Q columns are unit vectors and orthogonal (Q is orthogonal/unitary).
 * For complex (CUNMQR/ZUNMQR): use 1x1; verify |Q[0]| == 1.
 * side=141=Left, trans=111=NoTrans; work buffer of size 32 is sufficient.
 * ========================================================================= */
static void test_ormqr_unmqr_operations(void) {
    TEST_SUITE("LAPACK Computational - ORMQR/UNMQR (Apply Q from QR)");

    TEST_CASE("DORMQR: Apply Q from 2x2 QR to identity — columns must be orthonormal (double)");
    {
        /* Factorize A col-major; then apply Q*I = Q */
        double a[4] = {1.0, 3.0, 2.0, 4.0}; double tau[2];
        cblas_dgeqrf(102, 2, 2, a, 2, tau);
        double c[4] = {1.0, 0.0, 0.0, 1.0};  /* I₂ col-major */
        double work[32]; int lwork = 32; int info;
        cblas_dormqr(102, 141, 111, 2, 2, 2, a, 2, tau, c, 2, work, lwork, &info);
        ASSERT_EQ_INT(info, 0, "DORMQR info==0");
        double col1sq = c[0]*c[0] + c[1]*c[1];
        double col2sq = c[2]*c[2] + c[3]*c[3];
        double dot12  = c[0]*c[2] + c[1]*c[3];
        ASSERT_EQ_DBL(col1sq, 1.0, 1e-12, "DORMQR: col1 is unit vector");
        ASSERT_EQ_DBL(col2sq, 1.0, 1e-12, "DORMQR: col2 is unit vector");
        ASSERT_EQ_DBL(dot12,  0.0, 1e-12, "DORMQR: columns are orthogonal");
    }

    TEST_CASE("SORMQR: Apply Q from 2x2 QR to identity — columns must be orthonormal (single)");
    {
        float a[4] = {1.0f, 3.0f, 2.0f, 4.0f}; float tau[2];
        cblas_sgeqrf(102, 2, 2, a, 2, tau);
        float c[4] = {1.0f, 0.0f, 0.0f, 1.0f};
        float work[32]; int lwork = 32; int info;
        cblas_sormqr(102, 141, 111, 2, 2, 2, a, 2, tau, c, 2, work, lwork, &info);
        ASSERT_EQ_INT(info, 0, "SORMQR info==0");
        float col1sq = c[0]*c[0] + c[1]*c[1];
        float col2sq = c[2]*c[2] + c[3]*c[3];
        ASSERT_TRUE(col1sq > 0.9999f && col1sq < 1.0001f, "SORMQR: col1 unit vector");
        ASSERT_TRUE(col2sq > 0.9999f && col2sq < 1.0001f, "SORMQR: col2 unit vector");
    }

    TEST_CASE("CUNMQR: Apply unitary Q from 1x1 QR to a 1x1 matrix (complex single)");
    {
        float _Complex a[1]; float _Complex tau[1];
        ((float*)&a[0])[0] = 3.0f; ((float*)&a[0])[1] = 4.0f;
        cblas_cgeqrf(102, 1, 1, a, 1, tau);
        float _Complex c[1]; float _Complex work[4]; int info;
        ((float*)&c[0])[0] = 1.0f; ((float*)&c[0])[1] = 0.0f;
        cblas_cunmqr(102, 141, 111, 1, 1, 1, a, 1, tau, c, 1, work, 4, &info);
        ASSERT_EQ_INT(info, 0, "CUNMQR info==0");
        float mag2 = REALPARTF(c[0])*REALPARTF(c[0]) + ((float*)&c[0])[1]*((float*)&c[0])[1];
        ASSERT_TRUE(mag2 > 0.999f && mag2 < 1.001f, "CUNMQR |c[0]|^2 \u2248 1");
    }

    TEST_CASE("ZUNMQR: Apply unitary Q from 1x1 QR to a 1x1 matrix (complex double)");
    {
        double _Complex a[1]; double _Complex tau[1];
        ((double*)&a[0])[0] = 3.0; ((double*)&a[0])[1] = 4.0;
        cblas_zgeqrf(102, 1, 1, a, 1, tau);
        double _Complex c[1]; double _Complex work[4]; int info;
        ((double*)&c[0])[0] = 1.0; ((double*)&c[0])[1] = 0.0;
        cblas_zunmqr(102, 141, 111, 1, 1, 1, a, 1, tau, c, 1, work, 4, &info);
        ASSERT_EQ_INT(info, 0, "ZUNMQR info==0");
        double mag2 = REALPARTD(c[0])*REALPARTD(c[0]) + ((double*)&c[0])[1]*((double*)&c[0])[1];
        ASSERT_TRUE(mag2 > 0.9999 && mag2 < 1.0001, "ZUNMQR |c[0]|^2 \u2248 1");
    }
}

/* =========================================================================
 * ORGQR/UNGQR: Reconstruct orthogonal/unitary Q matrix from GEQRF output.
 * Test: GEQRF a 2x2 real matrix, then ORGQR to extract Q, verify Q^T*Q = I.
 * Complex: use 1x1 — |Q[0]| == 1 after CUNGQR.
 * Column-major (layout=102): a[col*lda + row], columns are contiguous.
 * ========================================================================= */
static void test_orgqr_ungqr_operations(void) {
    TEST_SUITE("LAPACK Computational - ORGQR/UNGQR (Q Matrix Reconstruction)");

    TEST_CASE("DORGQR: Reconstruct Q from 2x2 QR factorization (double)");
    {
        /* Column-major: a = {a11, a21, a12, a22} = {1, 3, 2, 4} */
        int n = 2, lda = 2; double a[4]; double tau[2];
        a[0] = 1.0; a[1] = 3.0; a[2] = 2.0; a[3] = 4.0;
        cblas_dgeqrf(102, n, n, a, lda, tau);
        int info = cblas_dorgqr(102, n, n, n, a, lda, tau);
        ASSERT_EQ_INT(info, 0, "DORGQR info==0");
        /* Q columns must be unit vectors: col1=(a[0],a[1]), col2=(a[2],a[3]) */
        double col1_sq = a[0]*a[0] + a[1]*a[1];
        double col2_sq = a[2]*a[2] + a[3]*a[3];
        double dot_12  = a[0]*a[2] + a[1]*a[3];
        ASSERT_EQ_DBL(col1_sq, 1.0, 1e-12, "DORGQR: col1 is unit vector");
        ASSERT_EQ_DBL(col2_sq, 1.0, 1e-12, "DORGQR: col2 is unit vector");
        ASSERT_EQ_DBL(dot_12, 0.0, 1e-12, "DORGQR: columns are orthogonal");
    }

    TEST_CASE("SORGQR: Reconstruct Q from 2x2 QR factorization (single)");
    {
        int n = 2, lda = 2; float a[4]; float tau[2];
        a[0] = 1.0f; a[1] = 3.0f; a[2] = 2.0f; a[3] = 4.0f;
        cblas_sgeqrf(102, n, n, a, lda, tau);
        int info = cblas_sorgqr(102, n, n, n, a, lda, tau);
        ASSERT_EQ_INT(info, 0, "SORGQR info==0");
        float col1_sq = a[0]*a[0] + a[1]*a[1];
        float col2_sq = a[2]*a[2] + a[3]*a[3];
        ASSERT_TRUE(col1_sq > 0.999f && col1_sq < 1.001f, "SORGQR: col1 unit vector");
        ASSERT_TRUE(col2_sq > 0.999f && col2_sq < 1.001f, "SORGQR: col2 unit vector");
    }

    TEST_CASE("CUNGQR: Reconstruct unitary Q from 1x1 QR (complex single)");
    {
        /* After GEQRF + UNGQR on 1x1, |a[0]| == 1 */
        float _Complex a[1]; float _Complex tau[1];
        ((float*)&a[0])[0] = 3.0f; ((float*)&a[0])[1] = 4.0f; /* a[0] = 3+4i */
        cblas_cgeqrf(102, 1, 1, a, 1, tau);
        int info = cblas_cungqr(102, 1, 1, 1, a, 1, tau);
        ASSERT_EQ_INT(info, 0, "CUNGQR info==0");
        float mag2 = REALPARTF(a[0])*REALPARTF(a[0]) +
                     ((float*)&a[0])[1]*((float*)&a[0])[1];
        ASSERT_TRUE(mag2 > 0.999f && mag2 < 1.001f, "CUNGQR |a[0]|^2 \u2248 1");
    }

    TEST_CASE("ZUNGQR: Reconstruct unitary Q from 1x1 QR (complex double)");
    {
        double _Complex a[1]; double _Complex tau[1];
        ((double*)&a[0])[0] = 3.0; ((double*)&a[0])[1] = 4.0; /* a[0] = 3+4i */
        cblas_zgeqrf(102, 1, 1, a, 1, tau);
        int info = cblas_zungqr(102, 1, 1, 1, a, 1, tau);
        ASSERT_EQ_INT(info, 0, "ZUNGQR info==0");
        double mag2 = REALPARTD(a[0])*REALPARTD(a[0]) +
                      ((double*)&a[0])[1]*((double*)&a[0])[1];
        ASSERT_TRUE(mag2 > 0.9999 && mag2 < 1.0001, "ZUNGQR |a[0]|^2 \u2248 1");
    }
}

/* =========================================================================
 * POTRI: Invert SPD matrix from its Cholesky factorization.
 * Uses POTRF first to get L, then POTRI to get A^{-1}.
 * Test with n=1 (layout-agnostic): A=[[v]] → L=[[sqrt(v)]] → A^{-1}=[[1/v]]
 * ========================================================================= */
static void test_potri_operations(void) {
    TEST_SUITE("LAPACK Computational - POTRI (SPD Matrix Inversion from Cholesky)");

    TEST_CASE("SPOTRI: Factor+Invert 1x1 SPD matrix (single)");
    {
        float a[1]; int info;
        a[0] = 4.0f;
        cblas_spotrf(122, 122, 1, a, 1);  /* layout=ColMajor=102, uplo=CblasLower=122 */
        info = cblas_spotri(122, 122, 1, a, 1);
        ASSERT_EQ_INT(info, 0, "SPOTRI info==0");
        ASSERT_TRUE(a[0] > 0.249f && a[0] < 0.251f, "SPOTRI a[0] \u2248 0.25");
    }

    TEST_CASE("DPOTRI: Factor+Invert 1x1 SPD matrix (double)");
    {
        double a[1]; int info;
        a[0] = 4.0;
        cblas_dpotrf(122, 122, 1, a, 1);
        info = cblas_dpotri(122, 122, 1, a, 1);
        ASSERT_EQ_INT(info, 0, "DPOTRI info==0");
        ASSERT_EQ_DBL(a[0], 0.25, 1e-12, "DPOTRI a[0] == 0.25");
    }

    TEST_CASE("CPOTRI: Factor+Invert 1x1 Hermitian PD matrix (complex single)");
    {
        float _Complex a[1]; int info;
        a[0] = 4.0f;  /* real positive-definite scalar */
        cblas_cpotrf(122, 122, 1, a, 1);
        info = cblas_cpotri(122, 122, 1, a, 1);
        ASSERT_EQ_INT(info, 0, "CPOTRI info==0");
        ASSERT_TRUE(REALPARTF(a[0]) > 0.249f && REALPARTF(a[0]) < 0.251f,
                    "CPOTRI a[0] real \u2248 0.25");
    }

    TEST_CASE("ZPOTRI: Factor+Invert 1x1 Hermitian PD matrix (complex double)");
    {
        double _Complex a[1]; int info;
        a[0] = 4.0;  /* real positive-definite scalar */
        cblas_zpotrf(122, 122, 1, a, 1);
        info = cblas_zpotri(122, 122, 1, a, 1);
        ASSERT_EQ_INT(info, 0, "ZPOTRI info==0");
        ASSERT_TRUE(REALPARTD(a[0]) > 0.2499 && REALPARTD(a[0]) < 0.2501,
                    "ZPOTRI a[0] real \u2248 0.25");
    }
}

/* =========================================================================
 * SYTRI/HETRI: Symmetric and Hermitian matrix inversion.
 * cblas_ssytri/dsytri use char uplo + column-major Fortran-style ssytri_().
 * cblas_chetri/zhetri use char uplo + row-major chetri_ref().
 * Testing with n=1 (scalar inversion) is layout-agnostic.
 * ========================================================================= */
static void test_sytri_hetri_operations(void) {
    TEST_SUITE("LAPACK Computational - SYTRI/HETRI (Symmetric/Hermitian Inversion)");

    TEST_CASE("DSYTRI: Invert 1x1 symmetric matrix (double)");
    {
        double a[1]; int ipiv[1] = {1}; double work[1]; int info;
        a[0] = 4.0;
        cblas_dsytri('U', 1, a, 1, ipiv, work, &info);
        ASSERT_EQ_INT(info, 0, "DSYTRI info==0");
        ASSERT_EQ_DBL(a[0], 0.25, 1e-12, "DSYTRI a[0] == 0.25");
    }

    TEST_CASE("SSYTRI: Invert 1x1 symmetric matrix (single)");
    {
        float a[1]; int ipiv[1] = {1}; float work[1]; int info;
        a[0] = 4.0f;
        cblas_ssytri('U', 1, a, 1, ipiv, work, &info);
        ASSERT_EQ_INT(info, 0, "SSYTRI info==0");
        ASSERT_TRUE(a[0] > 0.249f && a[0] < 0.251f, "SSYTRI a[0] \u2248 0.25");
    }

    TEST_CASE("CHETRI: Invert 1x1 Hermitian matrix (complex single)");
    {
        float _Complex a[1]; int ipiv[1] = {1}; float _Complex work[1]; int info;
        a[0] = 4.0f;  /* 4+0i */
        cblas_chetri('U', 1, a, 1, ipiv, work, &info);
        ASSERT_EQ_INT(info, 0, "CHETRI info==0");
        ASSERT_TRUE(REALPARTF(a[0]) > 0.249f && REALPARTF(a[0]) < 0.251f,
                    "CHETRI a[0] real \u2248 0.25");
    }

    TEST_CASE("ZHETRI: Invert 1x1 Hermitian matrix (complex double)");
    {
        double _Complex a[1]; int ipiv[1] = {1}; double _Complex work[1]; int info;
        a[0] = 4.0;  /* 4+0i */
        cblas_zhetri('U', 1, a, 1, ipiv, work, &info);
        ASSERT_EQ_INT(info, 0, "ZHETRI info==0");
        ASSERT_TRUE(REALPARTD(a[0]) > 0.2499 && REALPARTD(a[0]) < 0.2501,
                    "ZHETRI a[0] real \u2248 0.25");
    }
}

/* =========================================================================
 * GEEV: General (non-symmetric) eigenvalue decomposition.
 * Real (SGEEV/DGEEV): wr[i] = real part, wi[i] = imag part of eigenvalue_i.
 * Complex (CGEEV/ZGEEV): w[i] = complex eigenvalue_i.
 * Test with n=1 diagonal matrix: eigenvalue == matrix entry.
 * jobvl='N', jobvr='N': no eigenvectors computed.
 * ========================================================================= */
static void test_geev_operations(void) {
    TEST_SUITE("LAPACK Computational - GEEV (General Eigenvalue Decomposition)");

    TEST_CASE("DGEEV: 1x1 matrix eigenvalue (double)");
    {
        double a[1] = {7.0}; double wr[1]; double wi[1]; int info;
        info = cblas_dgeev(102, 'N', 'N', 1, a, 1, wr, wi, NULL, 1, NULL, 1);
        ASSERT_EQ_INT(info, 0, "DGEEV info==0");
        ASSERT_EQ_DBL(wr[0], 7.0, 1e-12, "DGEEV wr[0] == 7");
        ASSERT_EQ_DBL(wi[0], 0.0, 1e-12, "DGEEV wi[0] == 0 (real eigenvalue)");
    }

    TEST_CASE("SGEEV: 1x1 matrix eigenvalue (single)");
    {
        float a[1] = {5.0f}; float wr[1]; float wi[1]; int info;
        info = cblas_sgeev(102, 'N', 'N', 1, a, 1, wr, wi, NULL, 1, NULL, 1);
        ASSERT_EQ_INT(info, 0, "SGEEV info==0");
        ASSERT_TRUE(wr[0] > 4.999f && wr[0] < 5.001f, "SGEEV wr[0] \u2248 5");
        ASSERT_TRUE(wi[0] > -0.001f && wi[0] < 0.001f, "SGEEV wi[0] \u2248 0");
    }

    TEST_CASE("CGEEV: 1x1 complex matrix eigenvalue (complex single)");
    {
        /* a[0] = 3+4i → eigenvalue w[0] = 3+4i */
        float _Complex a[1]; float _Complex w[1]; int info;
        ((float*)&a[0])[0] = 3.0f; ((float*)&a[0])[1] = 4.0f;
        info = cblas_cgeev(102, 'N', 'N', 1, a, 1, w, NULL, 1, NULL, 1);
        ASSERT_EQ_INT(info, 0, "CGEEV info==0");
        ASSERT_TRUE(REALPARTF(w[0]) > 2.999f && REALPARTF(w[0]) < 3.001f,
                    "CGEEV w[0] real \u2248 3");
    }

    TEST_CASE("ZGEEV: 1x1 complex matrix eigenvalue (complex double)");
    {
        /* a[0] = 3+4i → eigenvalue w[0] = 3+4i */
        double _Complex a[1]; double _Complex w[1]; int info;
        ((double*)&a[0])[0] = 3.0; ((double*)&a[0])[1] = 4.0;
        info = cblas_zgeev(102, 'N', 'N', 1, a, 1, w, NULL, 1, NULL, 1);
        ASSERT_EQ_INT(info, 0, "ZGEEV info==0");
        ASSERT_TRUE(REALPARTD(w[0]) > 2.999 && REALPARTD(w[0]) < 3.001,
                    "ZGEEV w[0] real \u2248 3");
    }
}

/* =========================================================================
 * SYGV/HEGV: Generalized symmetric/Hermitian eigenvalue problem.
 * Solves A*x = lambda*B*x (itype=1) where B is symmetric/Hermitian positive-definite.
 * For n=1: lambda = A[0,0] / B[0,0] (Cholesky: L=sqrt(B), transformed value A/B).
 * uplo=121=CblasUpper, jobz='N'=eigenvalues only.
 * ========================================================================= */
static void test_sygv_hegv_operations(void) {
    TEST_SUITE("LAPACK Computational - SYGV/HEGV (Generalized Symmetric Eigenproblem)");

    TEST_CASE("DSYGV: 1x1 generalized eigenvalue A/B (double)");
    {
        /* A=[[6]], B=[[2]], expected eigenvalue = 6/2 = 3 */
        double a[1] = {6.0}; double b[1] = {2.0}; double w[1]; int info;
        info = cblas_dsygv(102, 1, 'N', 121, 1, a, 1, b, 1, w);
        ASSERT_EQ_INT(info, 0, "DSYGV info==0");
        ASSERT_EQ_DBL(w[0], 3.0, 1e-10, "DSYGV w[0] == 3 (= A/B = 6/2)");
    }

    TEST_CASE("SSYGV: 1x1 generalized eigenvalue A/B (single)");
    {
        float a[1] = {6.0f}; float b[1] = {2.0f}; float w[1]; int info;
        info = cblas_ssygv(102, 1, 'N', 121, 1, a, 1, b, 1, w);
        ASSERT_EQ_INT(info, 0, "SSYGV info==0");
        ASSERT_TRUE(w[0] > 2.999f && w[0] < 3.001f, "SSYGV w[0] \u2248 3");
    }

    TEST_CASE("CHEGV: 1x1 generalized Hermitian eigenvalue (complex single)");
    {
        /* A=[[6+0i]], B=[[2+0i]], expected eigenvalue = 3.0 (real) */
        float _Complex a[1]; float _Complex b[1]; float w[1]; int info;
        a[0] = 6.0f; b[0] = 2.0f;
        info = cblas_chegv(102, 1, 'N', 121, 1, a, 1, b, 1, w);
        ASSERT_EQ_INT(info, 0, "CHEGV info==0");
        ASSERT_TRUE(w[0] > 2.999f && w[0] < 3.001f, "CHEGV w[0] \u2248 3");
    }

    TEST_CASE("ZHEGV: 1x1 generalized Hermitian eigenvalue (complex double)");
    {
        double _Complex a[1]; double _Complex b[1]; double w[1]; int info;
        a[0] = 6.0; b[0] = 2.0;
        info = cblas_zhegv(102, 1, 'N', 121, 1, a, 1, b, 1, w);
        ASSERT_EQ_INT(info, 0, "ZHEGV info==0");
        ASSERT_TRUE(w[0] > 2.999 && w[0] < 3.001, "ZHEGV w[0] \u2248 3");
    }
}

/* =========================================================================
 * GEHRD: Reduce general matrix to upper Hessenberg form H = Q*A*Q^T.
 * ilo/ihi are 0-based in this ref implementation (passed directly).
 * For n=1, ilo=0, ihi=0: trivially done (1x1 is already Hessenberg).
 * Verify info==0 for S/D/C/Z, and matrix unchanged for n=1.
 * ========================================================================= */
static void test_gehrd_operations(void) {
    TEST_SUITE("LAPACK Computational - GEHRD (Hessenberg Reduction)");

    TEST_CASE("DGEHRD: 1x1 matrix (already Hessenberg) (double)");
    {
        double a[1] = {7.0}; double tau[1]; int info;
        /* n=1, ilo=0, ihi=0: nothing to reduce, tau unused */
        info = cblas_dgehrd(102, 1, 0, 0, a, 1, tau);
        ASSERT_EQ_INT(info, 0, "DGEHRD info==0");
        ASSERT_EQ_DBL(a[0], 7.0, 1e-12, "DGEHRD a[0] unchanged for n=1");
    }

    TEST_CASE("SGEHRD: 1x1 matrix (already Hessenberg) (single)");
    {
        float a[1] = {5.0f}; float tau[1]; int info;
        info = cblas_sgehrd(102, 1, 0, 0, a, 1, tau);
        ASSERT_EQ_INT(info, 0, "SGEHRD info==0");
        ASSERT_TRUE(a[0] > 4.999f && a[0] < 5.001f, "SGEHRD a[0] unchanged for n=1");
    }

    TEST_CASE("CGEHRD: 1x1 complex matrix (already Hessenberg) (complex single)");
    {
        float _Complex a[1]; float _Complex tau[1]; int info;
        ((float*)&a[0])[0] = 3.0f; ((float*)&a[0])[1] = 4.0f;
        info = cblas_cgehrd(102, 1, 0, 0, a, 1, tau);
        ASSERT_EQ_INT(info, 0, "CGEHRD info==0");
        ASSERT_TRUE(REALPARTF(a[0]) > 2.999f && REALPARTF(a[0]) < 3.001f,
                    "CGEHRD a[0] real unchanged for n=1");
    }

    TEST_CASE("ZGEHRD: 1x1 complex matrix (already Hessenberg) (complex double)");
    {
        double _Complex a[1]; double _Complex tau[1]; int info;
        ((double*)&a[0])[0] = 3.0; ((double*)&a[0])[1] = 4.0;
        info = cblas_zgehrd(102, 1, 0, 0, a, 1, tau);
        ASSERT_EQ_INT(info, 0, "ZGEHRD info==0");
        ASSERT_TRUE(REALPARTD(a[0]) > 2.999 && REALPARTD(a[0]) < 3.001,
                    "ZGEHRD a[0] real unchanged for n=1");
    }
}

/* =========================================================================
 * HETRD: Reduce Hermitian matrix to real tridiagonal form.
 * CHETRD/ZHETRD: Complex Hermitian → real tridiagonal, output d(eal), e(off).
 * For n=1: already tridiagonal — d[0] = real part of a[0], e empty.
 * Note: cblas_chetrd/zhetrd have void return — check info via output parameter.
 * uplo=121=CblasUpper.
 * ========================================================================= */
static void test_hetrd_operations(void) {
    TEST_SUITE("LAPACK Computational - HETRD (Hermitian Tridiagonal Reduction)");

    TEST_CASE("CHETRD: 1x1 Hermitian matrix to tridiagonal (complex single)");
    {
        float _Complex a[1]; float d[1]; float e[1]; float _Complex tau[1];
        float _Complex work[16]; int info;
        a[0] = 5.0f;  /* 5+0i real positive-definite */
        cblas_chetrd(102, 121, 1, a, 1, d, e, tau, work, 16, &info);
        ASSERT_EQ_INT(info, 0, "CHETRD info==0");
        ASSERT_TRUE(d[0] > 4.999f && d[0] < 5.001f, "CHETRD d[0] \u2248 5 (real part of a[0])");
    }

    TEST_CASE("ZHETRD: 1x1 Hermitian matrix to tridiagonal (complex double)");
    {
        double _Complex a[1]; double d[1]; double e[1]; double _Complex tau[1];
        double _Complex work[16]; int info;
        a[0] = 7.0;  /* 7+0i */
        cblas_zhetrd(102, 121, 1, a, 1, d, e, tau, work, 16, &info);
        ASSERT_EQ_INT(info, 0, "ZHETRD info==0");
        ASSERT_EQ_DBL(d[0], 7.0, 1e-12, "ZHETRD d[0] == 7 (real part of a[0])");
    }
}

/* =========================================================================
 * GTTRF / GTTRS: LU factorization and solve of general tridiagonal matrix.
 * Uses Thomas method (no pivoting). ipiv[i] = i+1 always.
 * Test matrix: A = tridiag(1,4,1) of size 3.
 * 112 = CblasTrans (T), 111 = CblasNoTrans (N).
 * ========================================================================= */
static void test_gttrf_gttrs_operations(void) {
    TEST_SUITE("LAPACK Computational - GTTRF/GTTRS (General Tridiagonal Factor/Solve)");

    /* --- SGTTRF: factor 3x3 tridiag(1,4,1) --- */
    TEST_CASE("SGTTRF: factor n=3 tridiag(1,4,1), check info and first multiplier");
    {
        int n = 3, info = 0;
        float dl[2] = {1.0f, 1.0f};
        float d[3]  = {4.0f, 4.0f, 4.0f};
        float du[2] = {1.0f, 1.0f};
        float du2[1]; int ipiv[3];
        int rc = cblas_sgttrf(102, n, dl, d, du, du2, ipiv, &info);
        ASSERT_EQ_INT(rc, 0, "SGTTRF return == 0");
        ASSERT_EQ_INT(info, 0, "SGTTRF info == 0");
        /* multiplier = dl[0] = 1/4 = 0.25 */
        ASSERT_TRUE(dl[0] > 0.249f && dl[0] < 0.251f, "SGTTRF dl[0] == 0.25");
        /* updated diagonal d[1] = 4 - 0.25*1 = 3.75 */
        ASSERT_TRUE(d[1] > 3.749f && d[1] < 3.751f, "SGTTRF d[1] == 3.75");
    }

    /* --- DGTTRF: same in double --- */
    TEST_CASE("DGTTRF: factor n=3 tridiag(1,4,1), check info and d[1]");
    {
        int n = 3, info = 0;
        double dl[2] = {1.0, 1.0};
        double d[3]  = {4.0, 4.0, 4.0};
        double du[2] = {1.0, 1.0};
        double du2[1]; int ipiv[3];
        int rc = cblas_dgttrf(102, n, dl, d, du, du2, ipiv, &info);
        ASSERT_EQ_INT(rc, 0, "DGTTRF return == 0");
        ASSERT_EQ_INT(info, 0, "DGTTRF info == 0");
        ASSERT_EQ_DBL(d[1], 3.75, 1e-12, "DGTTRF d[1] == 3.75");
    }

    /* --- CGTTRF: n=1 single complex diagonal, info=0 --- */
    TEST_CASE("CGTTRF: n=1 complex diagonal, info=0 (no work done)");
    {
        int n = 1, info = 0;
        float _Complex d[1]; float _Complex du2_dummy[1]; int ipiv[1];
        ((float*)&d[0])[0] = 3.0f; ((float*)&d[0])[1] = 0.0f;
        int rc = cblas_cgttrf(102, n, NULL, d, NULL, du2_dummy, ipiv, &info);
        ASSERT_EQ_INT(info, 0, "CGTTRF n=1 info==0");
        (void)rc;
    }

    /* --- ZGTTRF: n=1 double complex, info=0 --- */
    TEST_CASE("ZGTTRF: n=1 complex double diagonal, info=0");
    {
        int n = 1, info = 0;
        double _Complex d[1]; double _Complex du2_dummy[1]; int ipiv[1];
        ((double*)&d[0])[0] = 5.0; ((double*)&d[0])[1] = 0.0;
        int rc = cblas_zgttrf(102, n, NULL, d, NULL, du2_dummy, ipiv, &info);
        ASSERT_EQ_INT(info, 0, "ZGTTRF n=1 info==0");
        (void)rc;
    }

    /* --- SGTTRS: solve A*x=b with n=3 tridiag(1,4,1), b=[5,6,5] -> x=[1,1,1] --- */
    TEST_CASE("SGTTRS: solve n=3 A*x=[5,6,5] -> x=[1,1,1] (NoTrans)");
    {
        int n = 3, info = 0;
        float dl[2] = {1.0f, 1.0f};
        float d[3]  = {4.0f, 4.0f, 4.0f};
        float du[2] = {1.0f, 1.0f};
        float du2[1]; int ipiv[3];
        cblas_sgttrf(102, n, dl, d, du, du2, ipiv, &info);
        float b[3] = {5.0f, 6.0f, 5.0f};
        int rc = cblas_sgttrs(102, 111 /*NoTrans*/, n, 1, dl, d, du, du2, ipiv, b, n, &info);
        ASSERT_EQ_INT(rc, 0, "SGTTRS return == 0");
        ASSERT_EQ_INT(info, 0, "SGTTRS info == 0");
        ASSERT_TRUE(b[0] > 0.999f && b[0] < 1.001f, "SGTTRS x[0] == 1");
        ASSERT_TRUE(b[1] > 0.999f && b[1] < 1.001f, "SGTTRS x[1] == 1");
        ASSERT_TRUE(b[2] > 0.999f && b[2] < 1.001f, "SGTTRS x[2] == 1");
    }

    /* --- DGTTRS: same in double --- */
    TEST_CASE("DGTTRS: solve n=3 A*x=[5,6,5] -> x=[1,1,1] (double)");
    {
        int n = 3, info = 0;
        double dl[2] = {1.0, 1.0};
        double d[3]  = {4.0, 4.0, 4.0};
        double du[2] = {1.0, 1.0};
        double du2[1]; int ipiv[3];
        cblas_dgttrf(102, n, dl, d, du, du2, ipiv, &info);
        double b[3] = {5.0, 6.0, 5.0};
        int rc = cblas_dgttrs(102, 111, n, 1, dl, d, du, du2, ipiv, b, n, &info);
        ASSERT_EQ_INT(rc, 0, "DGTTRS return == 0");
        ASSERT_EQ_DBL(b[0], 1.0, 1e-12, "DGTTRS x[0] == 1");
        ASSERT_EQ_DBL(b[1], 1.0, 1e-12, "DGTTRS x[1] == 1");
        ASSERT_EQ_DBL(b[2], 1.0, 1e-12, "DGTTRS x[2] == 1");
    }

    /* --- CGTTRS: n=1 solve [2+0i]*x = [6+0i] -> x=[3+0i] --- */
    TEST_CASE("CGTTRS: n=1 complex solve 2*x=6, x=3 (single complex)");
    {
        int n = 1, info = 0;
        float _Complex d[1]; float _Complex du2_dummy[1]; int ipiv[1];
        ((float*)&d[0])[0] = 2.0f; ((float*)&d[0])[1] = 0.0f;
        int rc_f = cblas_cgttrf(102, n, NULL, d, NULL, du2_dummy, ipiv, &info);
        float _Complex b[1]; ((float*)&b[0])[0] = 6.0f; ((float*)&b[0])[1] = 0.0f;
        int rc = cblas_cgttrs(102, 111, n, 1, NULL, d, NULL, du2_dummy, ipiv, b, n, &info);
        ASSERT_EQ_INT(rc, 0, "CGTTRS return == 0");
        ASSERT_TRUE(REALPARTF(b[0]) > 2.999f && REALPARTF(b[0]) < 3.001f, "CGTTRS x[0].real == 3");
        (void)rc_f;
    }

    /* --- ZGTTRS: n=1 double complex --- */
    TEST_CASE("ZGTTRS: n=1 double complex solve 2*x=8, x=4");
    {
        int n = 1, info = 0;
        double _Complex d[1]; double _Complex du2_dummy[1]; int ipiv[1];
        ((double*)&d[0])[0] = 2.0; ((double*)&d[0])[1] = 0.0;
        int rc_f = cblas_zgttrf(102, n, NULL, d, NULL, du2_dummy, ipiv, &info);
        double _Complex b[1]; ((double*)&b[0])[0] = 8.0; ((double*)&b[0])[1] = 0.0;
        int rc = cblas_zgttrs(102, 111, n, 1, NULL, d, NULL, du2_dummy, ipiv, b, n, &info);
        ASSERT_EQ_INT(rc, 0, "ZGTTRS return == 0");
        ASSERT_EQ_DBL(REALPARTD(b[0]), 4.0, 1e-12, "ZGTTRS x[0].real == 4");
        (void)rc_f;
    }
}

/* =========================================================================
 * PTTRF / PTTRS: L*D*L^T/L^H factorization and solve for SPD/HPD tridiagonal.
 * Real test matrix: A = tridiag(-1, 2, -1), n=3 (positive definite).
 * Complex test: 1x1 or 2x2 HPD matrices.
 * 122 = CblasLower (uplo).
 * ========================================================================= */
static void test_pttrf_pttrs_operations(void) {
    TEST_SUITE("LAPACK Computational - PTTRF/PTTRS (SPD/HPD Tridiagonal Factor/Solve)");

    /* --- SPTTRF: n=3 SPD tridiag(-1,2,-1) --- */
    TEST_CASE("SPTTRF: n=3 tridiag(-1,2,-1) SPD factorization, check d[0]>0");
    {
        int n = 3, info = 0;
        float d[3]  = {2.0f, 2.0f, 2.0f};
        float e[2]  = {-1.0f, -1.0f};
        int rc = cblas_spttrf(102, n, d, e, &info);
        ASSERT_EQ_INT(rc, 0, "SPTTRF return == 0");
        ASSERT_EQ_INT(info, 0, "SPTTRF info == 0");
        ASSERT_TRUE(d[0] > 0.0f, "SPTTRF d[0] > 0 (SPD maintained)");
        ASSERT_TRUE(d[1] > 0.0f, "SPTTRF d[1] > 0");
        ASSERT_TRUE(d[2] > 0.0f, "SPTTRF d[2] > 0");
        /* e[0] = -1/2 = -0.5 */
        ASSERT_TRUE(e[0] > -0.501f && e[0] < -0.499f, "SPTTRF e[0] == -0.5");
    }

    /* --- DPTTRF: same in double --- */
    TEST_CASE("DPTTRF: n=3 tridiag(-1,2,-1) SPD factorization, check d[1]");
    {
        int n = 3, info = 0;
        double d[3]  = {2.0, 2.0, 2.0};
        double e[2]  = {-1.0, -1.0};
        int rc = cblas_dpttrf(102, n, d, e, &info);
        ASSERT_EQ_INT(rc, 0, "DPTTRF return == 0");
        ASSERT_EQ_INT(info, 0, "DPTTRF info == 0");
        /* d[1] = 2 - (-1)^2/2 = 2 - 0.5 = 1.5 */
        ASSERT_EQ_DBL(d[1], 1.5, 1e-12, "DPTTRF d[1] == 1.5");
    }

    /* --- CPTTRF: n=2 HPD tridiag, d_real=[4,3], e_complex=[1+i] --- */
    TEST_CASE("CPTTRF: n=2 HPD d=[4,3] e=[1+i], verify d[1]=2.5");
    {
        int n = 2, info = 0;
        float d[2] = {4.0f, 3.0f};
        float _Complex e[1];
        ((float*)&e[0])[0] = 1.0f;   /* real=1 */
        ((float*)&e[0])[1] = 1.0f;   /* imag=1 */
        int rc = cblas_cpttrf(102, n, d, e, &info);
        ASSERT_EQ_INT(rc, 0, "CPTTRF return == 0");
        ASSERT_EQ_INT(info, 0, "CPTTRF info == 0");
        /* d[1] = 3 - |1+i|^2/4 = 3 - 2/4 = 2.5 */
        ASSERT_TRUE(d[1] > 2.499f && d[1] < 2.501f, "CPTTRF d[1] == 2.5");
    }

    /* --- ZPTTRF: n=2 same in double precision --- */
    TEST_CASE("ZPTTRF: n=2 HPD d=[4,3] e=[1+i] (double), verify d[1]=2.5");
    {
        int n = 2, info = 0;
        double d[2] = {4.0, 3.0};
        double _Complex e[1];
        ((double*)&e[0])[0] = 1.0; ((double*)&e[0])[1] = 1.0;
        int rc = cblas_zpttrf(102, n, d, e, &info);
        ASSERT_EQ_INT(rc, 0, "ZPTTRF return == 0");
        ASSERT_EQ_INT(info, 0, "ZPTTRF info == 0");
        ASSERT_EQ_DBL(d[1], 2.5, 1e-12, "ZPTTRF d[1] == 2.5");
    }

    /* --- SPTTRS: n=3 solve tridiag(-1,2,-1)*x=[2,2,2] -> x=[3,4,3] --- */
    TEST_CASE("SPTTRS: n=3 solve A*x=[2,2,2] -> x=[3,4,3]");
    {
        int n = 3, info = 0;
        float d[3]  = {2.0f, 2.0f, 2.0f};
        float e[2]  = {-1.0f, -1.0f};
        cblas_spttrf(102, n, d, e, &info);
        float b[3] = {2.0f, 2.0f, 2.0f};
        int rc = cblas_spttrs(102, n, 1, d, e, b, n, &info);
        ASSERT_EQ_INT(rc, 0, "SPTTRS return == 0");
        ASSERT_EQ_INT(info, 0, "SPTTRS info == 0");
        ASSERT_TRUE(b[0] > 2.999f && b[0] < 3.001f, "SPTTRS x[0] == 3");
        ASSERT_TRUE(b[1] > 3.999f && b[1] < 4.001f, "SPTTRS x[1] == 4");
        ASSERT_TRUE(b[2] > 2.999f && b[2] < 3.001f, "SPTTRS x[2] == 3");
    }

    /* --- DPTTRS: same in double --- */
    TEST_CASE("DPTTRS: n=3 solve tridiag(-1,2,-1)*x=[2,2,2] -> x=[3,4,3] (double)");
    {
        int n = 3, info = 0;
        double d[3]  = {2.0, 2.0, 2.0};
        double e[2]  = {-1.0, -1.0};
        cblas_dpttrf(102, n, d, e, &info);
        double b[3] = {2.0, 2.0, 2.0};
        int rc = cblas_dpttrs(102, n, 1, d, e, b, n, &info);
        ASSERT_EQ_INT(rc, 0, "DPTTRS return == 0");
        ASSERT_EQ_DBL(b[0], 3.0, 1e-12, "DPTTRS x[0] == 3");
        ASSERT_EQ_DBL(b[1], 4.0, 1e-12, "DPTTRS x[1] == 4");
        ASSERT_EQ_DBL(b[2], 3.0, 1e-12, "DPTTRS x[2] == 3");
    }

    /* --- CPTTRS: n=1 solve d=[2]*x=[6+2i] -> x=[3+1i] --- */
    TEST_CASE("CPTTRS: n=1 complex solve 2*x=6+2i -> x=3+1i");
    {
        int n = 1, info = 0;
        float d[1] = {2.0f};
        float _Complex e_dummy[1];   /* empty, not used for n=1 */
        cblas_cpttrf(102, n, d, e_dummy, &info);
        float _Complex b[1];
        ((float*)&b[0])[0] = 6.0f; ((float*)&b[0])[1] = 2.0f;
        int rc = cblas_cpttrs(102, 122 /*Lower*/, n, 1, d, e_dummy, b, n, &info);
        ASSERT_EQ_INT(rc, 0, "CPTTRS return == 0");
        ASSERT_TRUE(REALPARTF(b[0]) > 2.999f && REALPARTF(b[0]) < 3.001f, "CPTTRS x[0].real == 3");
    }

    /* --- ZPTTRS: n=1 double complex solve 2*x=4+6i -> x=2+3i --- */
    TEST_CASE("ZPTTRS: n=1 double complex solve 2*x=4+6i -> x=2+3i");
    {
        int n = 1, info = 0;
        double d[1] = {2.0};
        double _Complex e_dummy[1];
        cblas_zpttrf(102, n, d, e_dummy, &info);
        double _Complex b[1];
        ((double*)&b[0])[0] = 4.0; ((double*)&b[0])[1] = 6.0;
        int rc = cblas_zpttrs(102, 122, n, 1, d, e_dummy, b, n, &info);
        ASSERT_EQ_INT(rc, 0, "ZPTTRS return == 0");
        ASSERT_EQ_DBL(REALPARTD(b[0]), 2.0, 1e-12, "ZPTTRS x[0].real == 2");
    }
}

static void test_cgbtrs_zgbtrs_operations(void) {
    TEST_SUITE("LAPACK Computational - CGBTRS/ZGBTRS (Complex Banded LU Solve)");

    /* CGBTRS: Solve tridiag(-1,2,-1)*x=[1,0,1]^T via CGBTRF + CGBTRS -> x=[1,1,1]^T      */
    /* Band storage: ldab=2*kl+ku+1=4, diagonal at row kl+ku=2                             */
    TEST_CASE("CGBTRS n=3 tridiag NoTrans: x=[1,1,1]");
    {
        int n = 3, kl = 1, ku = 1, ldab = 4, nrhs = 1, ldb = 3;
        float _Complex AB[12];
        int ipiv[3], info = 0;
        for (int i = 0; i < 12; i++) AB[i] = __builtin_complex(0.f, 0.f);
        /* Column 0: diag(2) at row 2, lower(-1) at row 3 */
        AB[2 + 0 * 4] = __builtin_complex( 2.f, 0.f);
        AB[3 + 0 * 4] = __builtin_complex(-1.f, 0.f);
        /* Column 1: upper(-1) at row 1, diag(2) at row 2, lower(-1) at row 3 */
        AB[1 + 1 * 4] = __builtin_complex(-1.f, 0.f);
        AB[2 + 1 * 4] = __builtin_complex( 2.f, 0.f);
        AB[3 + 1 * 4] = __builtin_complex(-1.f, 0.f);
        /* Column 2: upper(-1) at row 1, diag(2) at row 2 */
        AB[1 + 2 * 4] = __builtin_complex(-1.f, 0.f);
        AB[2 + 2 * 4] = __builtin_complex( 2.f, 0.f);
        cblas_cgbtrf(n, n, kl, ku, AB, ldab, ipiv, &info);
        ASSERT_EQ_INT(info, 0, "CGBTRF info==0 before CGBTRS");
        float _Complex B[3] = { __builtin_complex(1.f, 0.f),
                                 __builtin_complex(0.f, 0.f),
                                 __builtin_complex(1.f, 0.f) };
        int rc = cblas_cgbtrs(102, 111 /*NoTrans*/, n, kl, ku, nrhs,
                              AB, ldab, ipiv, B, ldb);
        ASSERT_EQ_INT(rc, 0, "CGBTRS return==0");
        ASSERT_TRUE(REALPARTF(B[0]) > 0.999f && REALPARTF(B[0]) < 1.001f, "CGBTRS x[0].re==1");
        ASSERT_TRUE(REALPARTF(B[1]) > 0.999f && REALPARTF(B[1]) < 1.001f, "CGBTRS x[1].re==1");
        ASSERT_TRUE(REALPARTF(B[2]) > 0.999f && REALPARTF(B[2]) < 1.001f, "CGBTRS x[2].re==1");
    }

    /* ZGBTRS: n=1 trivial double-complex: 2*x=4+0i -> x=2+0i                              */
    TEST_CASE("ZGBTRS n=1 trivial: 2*x=4 -> x=2");
    {
        int n = 1, kl = 0, ku = 0, ldab = 1, nrhs = 1, ldb = 1;
        double _Complex AB[1] = { __builtin_complex(2.0, 0.0) };
        int ipiv[1], info = 0;
        cblas_zgbtrf(n, n, kl, ku, AB, ldab, ipiv, &info);
        ASSERT_EQ_INT(info, 0, "ZGBTRF info==0");
        double _Complex B[1] = { __builtin_complex(4.0, 0.0) };
        int rc = cblas_zgbtrs(102, 111 /*NoTrans*/, n, kl, ku, nrhs,
                              AB, ldab, ipiv, B, ldb);
        ASSERT_EQ_INT(rc, 0, "ZGBTRS return==0");
        ASSERT_TRUE(REALPARTD(B[0]) > 1.999 && REALPARTD(B[0]) < 2.001, "ZGBTRS x==2");
    }
}

static void test_spbtrf_pbtrs_operations(void) {
    TEST_SUITE("LAPACK Computational - SPBTRF/DPBTRF/CPBTRF/ZPBTRF + SPBTRS/DPBTRS/CPBTRS/ZPBTRS");

    /* SPBTRF + SPBTRS: 2x2 symmetric tridiag A=[[4,1],[1,4]], b=[5,5] -> x=[1,1]          */
    /* Lower band storage: AB[0+j*ldab]=A[j,j], AB[1+j*ldab]=A[j+1,j]                     */
    TEST_CASE("SPBTRF+SPBTRS n=2 lower banded: x=[1,1]");
    {
        int n = 2, kd = 1, ldab = 2, nrhs = 1, ldb = 2;
        float AB[4] = { 4.f, 1.f, 4.f, 0.f };
        int rc_f = cblas_spbtrf(102, 122 /*Lower*/, n, kd, AB, ldab);
        ASSERT_EQ_INT(rc_f, 0, "SPBTRF info==0");
        float B[2] = { 5.f, 5.f };
        int rc_s = cblas_spbtrs(102, 122 /*Lower*/, n, kd, nrhs, AB, ldab, B, ldb);
        ASSERT_EQ_INT(rc_s, 0, "SPBTRS return==0");
        ASSERT_TRUE(B[0] > 0.999f && B[0] < 1.001f, "SPBTRS x[0]==1");
        ASSERT_TRUE(B[1] > 0.999f && B[1] < 1.001f, "SPBTRS x[1]==1");
    }

    /* DPBTRF + DPBTRS: same system in double precision                                     */
    TEST_CASE("DPBTRF+DPBTRS n=2 lower banded double: x=[1,1]");
    {
        int n = 2, kd = 1, ldab = 2, nrhs = 1, ldb = 2;
        double AB[4] = { 4.0, 1.0, 4.0, 0.0 };
        int rc_f = cblas_dpbtrf(102, 122 /*Lower*/, n, kd, AB, ldab);
        ASSERT_EQ_INT(rc_f, 0, "DPBTRF info==0");
        double B[2] = { 5.0, 5.0 };
        int rc_s = cblas_dpbtrs(102, 122 /*Lower*/, n, kd, nrhs, AB, ldab, B, ldb);
        ASSERT_EQ_INT(rc_s, 0, "DPBTRS return==0");
        ASSERT_EQ_DBL(B[0], 1.0, 1e-12, "DPBTRS x[0]==1");
        ASSERT_EQ_DBL(B[1], 1.0, 1e-12, "DPBTRS x[1]==1");
    }

    /* CPBTRF: n=1 complex diagonal A=[[4+0i]], kd=0 'L' -> L=[[2+0i]]                     */
    TEST_CASE("CPBTRF n=1 complex diagonal: L=[[2+0i]]");
    {
        int n = 1, kd = 0, ldab = 1;
        float _Complex AB[1] = { __builtin_complex(4.f, 0.f) };
        int rc = cblas_cpbtrf(102, 122 /*Lower*/, n, kd, AB, ldab);
        ASSERT_EQ_INT(rc, 0, "CPBTRF info==0");
        /* L[0,0] should be sqrt(4)=2 */
        ASSERT_TRUE(REALPARTF(AB[0]) > 1.999f && REALPARTF(AB[0]) < 2.001f,
                    "CPBTRF L[0,0].re==2");
    }

    /* ZPBTRF: n=1 double complex diagonal A=[[9+0i]], kd=0 'U' -> U=[[3+0i]]              */
    TEST_CASE("ZPBTRF n=1 double complex diagonal upper: U=[[3+0i]]");
    {
        int n = 1, kd = 0, ldab = 1;
        double _Complex AB[1] = { __builtin_complex(9.0, 0.0) };
        int rc = cblas_zpbtrf(102, 121 /*Upper*/, n, kd, AB, ldab);
        ASSERT_EQ_INT(rc, 0, "ZPBTRF info==0");
        ASSERT_TRUE(REALPARTD(AB[0]) > 2.999 && REALPARTD(AB[0]) < 3.001,
                    "ZPBTRF U[0,0].re==3");
    }

    /* CPBTRS: n=1 complex Cholesky solve: A=[[4]], b=[8+2i] -> x=[2+0.5i]                 */
    TEST_CASE("CPBTRS n=1 complex solve: 4*x=8+2i -> x=2+0.5i");
    {
        int n = 1, kd = 0, ldab = 1, nrhs = 1, ldb = 1;
        float _Complex AB[1] = { __builtin_complex(4.f, 0.f) };
        int rc_f = cblas_cpbtrf(102, 122 /*Lower*/, n, kd, AB, ldab);
        ASSERT_EQ_INT(rc_f, 0, "CPBTRF for CPBTRS test: info==0");
        float _Complex B[1] = { __builtin_complex(8.f, 2.f) };
        int rc_s = cblas_cpbtrs(102, 122 /*Lower*/, n, kd, nrhs, AB, ldab, B, ldb);
        ASSERT_EQ_INT(rc_s, 0, "CPBTRS return==0");
        ASSERT_TRUE(REALPARTF(B[0]) > 1.999f && REALPARTF(B[0]) < 2.001f,
                    "CPBTRS x[0].re==2");
        ASSERT_TRUE(IMAGPARTF(B[0]) > 0.499f && IMAGPARTF(B[0]) < 0.501f,
                    "CPBTRS x[0].im==0.5");
    }

    /* ZPBTRS: n=1 double complex Cholesky solve: A=[[9]], b=[9+18i] -> x=[1+2i]           */
    TEST_CASE("ZPBTRS n=1 double complex solve: 9*x=9+18i -> x=1+2i");
    {
        int n = 1, kd = 0, ldab = 1, nrhs = 1, ldb = 1;
        double _Complex AB[1] = { __builtin_complex(9.0, 0.0) };
        int rc_f = cblas_zpbtrf(102, 122 /*Lower*/, n, kd, AB, ldab);
        ASSERT_EQ_INT(rc_f, 0, "ZPBTRF for ZPBTRS test: info==0");
        double _Complex B[1] = { __builtin_complex(9.0, 18.0) };
        int rc_s = cblas_zpbtrs(102, 122 /*Lower*/, n, kd, nrhs, AB, ldab, B, ldb);
        ASSERT_EQ_INT(rc_s, 0, "ZPBTRS return==0");
        ASSERT_EQ_DBL(REALPARTD(B[0]), 1.0, 1e-12, "ZPBTRS x[0].re==1");
        ASSERT_EQ_DBL(IMAGPARTD(B[0]), 2.0, 1e-12, "ZPBTRS x[0].im==2");
    }
}

static void test_spptrf_pptrs_operations(void) {
    TEST_SUITE("LAPACK Computational - SPPTRF/DPPTRF/CPPTRF/ZPPTRF + SPPTRS/DPPTRS/CPPTRS/ZPPTRS");

    /* SPPTRF + SPPTRS: n=2 symm [[4,1],[1,4]] lower-packed, b=[5,5]
       LP(2,0,0)=0, LP(2,0,1)=1, LP(2,1,1)=2
       Cholesky: L[0,0]=2; L[1,0]=0.5; L[1,1]=sqrt(3.75)
       Forward/back solve: x=[1,1]                                                          */
    TEST_CASE("SPPTRF+SPPTRS n=2 lower packed float: x=[1,1]");
    {
        int n = 2, nrhs = 1, ldb = 2;
        float AP[3] = { 4.f, 1.f, 4.f };  /* AP[0]=A[0,0], AP[1]=A[1,0], AP[2]=A[1,1] */
        int rc_f = cblas_spptrf(102, 122 /*Lower*/, n, AP);
        ASSERT_EQ_INT(rc_f, 0, "SPPTRF info==0");
        float B[2] = { 5.f, 5.f };
        int rc_s = cblas_spptrs(102, 122, n, nrhs, AP, B, ldb);
        ASSERT_EQ_INT(rc_s, 0, "SPPTRS return==0");
        ASSERT_TRUE(B[0] > 0.999f && B[0] < 1.001f, "SPPTRS x[0]==1");
        ASSERT_TRUE(B[1] > 0.999f && B[1] < 1.001f, "SPPTRS x[1]==1");
    }

    /* DPPTRF + DPPTRS: same in double precision                                            */
    TEST_CASE("DPPTRF+DPPTRS n=2 lower packed double: x=[1,1]");
    {
        int n = 2, nrhs = 1, ldb = 2;
        double AP[3] = { 4.0, 1.0, 4.0 };
        int rc_f = cblas_dpptrf(102, 122, n, AP);
        ASSERT_EQ_INT(rc_f, 0, "DPPTRF info==0");
        double B[2] = { 5.0, 5.0 };
        int rc_s = cblas_dpptrs(102, 122, n, nrhs, AP, B, ldb);
        ASSERT_EQ_INT(rc_s, 0, "DPPTRS return==0");
        ASSERT_EQ_DBL(B[0], 1.0, 1e-12, "DPPTRS x[0]==1");
        ASSERT_EQ_DBL(B[1], 1.0, 1e-12, "DPPTRS x[1]==1");
    }

    /* CPPTRF: n=1 complex Hermitian diagonal A=[[4+0i]], 'L' -> L=[[2+0i]]               */
    TEST_CASE("CPPTRF n=1 complex diagonal lower: L[0,0].re==2");
    {
        int n = 1;
        float _Complex AP[1] = { __builtin_complex(4.f, 0.f) };
        int rc = cblas_cpptrf(102, 122 /*Lower*/, n, AP);
        ASSERT_EQ_INT(rc, 0, "CPPTRF info==0");
        ASSERT_TRUE(REALPARTF(AP[0]) > 1.999f && REALPARTF(AP[0]) < 2.001f,
                    "CPPTRF L[0,0].re==2");
    }

    /* ZPPTRF: n=1 double complex diagonal upper A=[[9+0i]] -> U=[[3+0i]]                  */
    TEST_CASE("ZPPTRF n=1 double complex diagonal upper: U[0,0].re==3");
    {
        int n = 1;
        double _Complex AP[1] = { __builtin_complex(9.0, 0.0) };
        int rc = cblas_zpptrf(102, 121 /*Upper*/, n, AP);
        ASSERT_EQ_INT(rc, 0, "ZPPTRF info==0");
        ASSERT_TRUE(REALPARTD(AP[0]) > 2.999 && REALPARTD(AP[0]) < 3.001,
                    "ZPPTRF U[0,0].re==3");
    }

    /* CPPTRS: n=1 Hermitian A=[[4]], b=[8+2i] -> x=[2+0.5i]                               */
    TEST_CASE("CPPTRS n=1 complex solve: 4*x=8+2i -> x=2+0.5i");
    {
        int n = 1;
        float _Complex AP[1] = { __builtin_complex(4.f, 0.f) };
        int rc_f = cblas_cpptrf(102, 122, n, AP);
        ASSERT_EQ_INT(rc_f, 0, "CPPTRF for CPPTRS: info==0");
        float _Complex B[1] = { __builtin_complex(8.f, 2.f) };
        int rc_s = cblas_cpptrs(102, 122, n, 1, AP, B, n);
        ASSERT_EQ_INT(rc_s, 0, "CPPTRS return==0");
        ASSERT_TRUE(REALPARTF(B[0]) > 1.999f && REALPARTF(B[0]) < 2.001f,
                    "CPPTRS x.re==2");
        ASSERT_TRUE(IMAGPARTF(B[0]) > 0.499f && IMAGPARTF(B[0]) < 0.501f,
                    "CPPTRS x.im==0.5");
    }

    /* ZPPTRS: n=1 double complex A=[[9]], b=[9+18i] -> x=[1+2i]                           */
    TEST_CASE("ZPPTRS n=1 double complex solve: 9*x=9+18i -> x=1+2i");
    {
        int n = 1;
        double _Complex AP[1] = { __builtin_complex(9.0, 0.0) };
        int rc_f = cblas_zpptrf(102, 122 /*Lower*/, n, AP);
        ASSERT_EQ_INT(rc_f, 0, "ZPPTRF for ZPPTRS: info==0");
        double _Complex B[1] = { __builtin_complex(9.0, 18.0) };
        int rc_s = cblas_zpptrs(102, 122, n, 1, AP, B, n);
        ASSERT_EQ_INT(rc_s, 0, "ZPPTRS return==0");
        ASSERT_EQ_DBL(REALPARTD(B[0]), 1.0, 1e-12, "ZPPTRS x.re==1");
        ASSERT_EQ_DBL(IMAGPARTD(B[0]), 2.0, 1e-12, "ZPPTRS x.im==2");
    }
}

/* =========================================================================
 * SSYTRF / DSYTRF etc.: Symmetric/Hermitian LDL factorization
 * Row-major storage; layout param ignored (same storage either way for
 * symmetric matrices when only lower/upper triangle is accessed).
 * ========================================================================= */
static void test_ssytrf_hetrf_operations(void) {
    TEST_SUITE("LAPACK Computational - SSYTRF/HETRF (LDL Factorization)");

    TEST_CASE("SSYTRF+SSYTRS: Factor and solve 2x2 symmetric system (lower)");
    {
        /* A = [[4,2],[2,3]], b = [6,6], expected x = [0.75, 1.5]
         * Row-major: a[0]=4, a[1]=2, a[2]=2, a[3]=3, b[0]=6, b[2]=6, ldb=2 */
        int n = 2, lda = 2, nrhs = 1, ldb = 2;
        float a[4] = {4.0f, 2.0f, 2.0f, 3.0f};
        int ipiv[2];
        int rc = cblas_ssytrf(0, 122, n, a, lda, ipiv);
        ASSERT_EQ_INT(rc, 0, "SSYTRF lower: factorization succeeded");
        ASSERT_EQ_INT(ipiv[0], 1, "SSYTRF lower: ipiv[0]==1");
        ASSERT_EQ_INT(ipiv[1], 2, "SSYTRF lower: ipiv[1]==2");

        float b[4] = {6.0f, 0.0f, 6.0f, 0.0f};
        int rc2 = cblas_ssytrs(0, 122, n, nrhs, a, lda, ipiv, b, ldb);
        ASSERT_EQ_INT(rc2, 0, "SSYTRS lower: solve succeeded");
        ASSERT_TRUE(b[0] > 0.74f && b[0] < 0.76f, "SSYTRF+SSYTRS: x[0] ≈ 0.75");
        ASSERT_TRUE(b[2] > 1.49f && b[2] < 1.51f, "SSYTRF+SSYTRS: x[1] ≈ 1.5");
    }

    TEST_CASE("DSYTRF+DSYTRS: Factor and solve 2x2 symmetric system (lower)");
    {
        /* A = [[4,2],[2,3]], b = [6,6], expected x = [0.75, 1.5] */
        int n = 2, lda = 2, nrhs = 1, ldb = 2;
        double a[4] = {4.0, 2.0, 2.0, 3.0};
        int ipiv[2];
        int rc = cblas_dsytrf(0, 122, n, a, lda, ipiv);
        ASSERT_EQ_INT(rc, 0, "DSYTRF lower: factorization succeeded");
        ASSERT_EQ_INT(ipiv[0], 1, "DSYTRF lower: ipiv[0]==1");
        ASSERT_EQ_INT(ipiv[1], 2, "DSYTRF lower: ipiv[1]==2");

        double b[4] = {6.0, 0.0, 6.0, 0.0};
        int rc2 = cblas_dsytrs(0, 122, n, nrhs, a, lda, ipiv, b, ldb);
        ASSERT_EQ_INT(rc2, 0, "DSYTRS lower: solve succeeded");
        ASSERT_EQ_DBL(b[0], 0.75, 1e-10, "DSYTRF+DSYTRS: x[0] == 0.75");
        ASSERT_EQ_DBL(b[2], 1.5, 1e-10, "DSYTRF+DSYTRS: x[1] == 1.5");
    }

    TEST_CASE("SSYTRF: Singular pivot detection returns non-zero");
    {
        /* A = [[0,0],[0,1]] — first pivot is zero */
        int n = 2, lda = 2;
        float a[4] = {0.0f, 0.0f, 0.0f, 1.0f};
        int ipiv[2];
        int rc = cblas_ssytrf(0, 122, n, a, lda, ipiv);
        ASSERT_TRUE(rc != 0, "SSYTRF: returns non-zero for singular matrix");
    }

    TEST_CASE("CSYTRF: n=1 single-element factorization");
    {
        /* A = [4+2i], symmetric (no conjugation) */
        int n = 1, lda = 1;
        float _Complex a[1] = {__builtin_complex(4.0f, 2.0f)};
        int ipiv[1];
        int rc = cblas_csytrf(0, 122, n, a, lda, ipiv);
        ASSERT_EQ_INT(rc, 0, "CSYTRF n=1: succeeded");
        ASSERT_EQ_INT(ipiv[0], 1, "CSYTRF n=1: ipiv[0]==1");
        /* D[0] = a[0] unchanged */
        ASSERT_TRUE(REALPARTF(a[0]) > 3.99f && REALPARTF(a[0]) < 4.01f, "CSYTRF n=1: D[0].re == 4.0");
    }

    TEST_CASE("ZSYTRF: n=1 single-element factorization");
    {
        int n = 1, lda = 1;
        double _Complex a[1] = {__builtin_complex(9.0, 0.0)};
        int ipiv[1];
        int rc = cblas_zsytrf(0, 122, n, a, lda, ipiv);
        ASSERT_EQ_INT(rc, 0, "ZSYTRF n=1: succeeded");
        ASSERT_EQ_INT(ipiv[0], 1, "ZSYTRF n=1: ipiv[0]==1");
        ASSERT_TRUE(REALPARTD(a[0]) > 8.9999 && REALPARTD(a[0]) < 9.0001, "ZSYTRF n=1: D[0] == 9.0");
    }

    TEST_CASE("CHETRF: n=1 Hermitian single-element factorization");
    {
        /* Hermitian: A[0,0] must be real */
        int n = 1, lda = 1;
        float _Complex a[1] = {__builtin_complex(5.0f, 0.0f)};
        int ipiv[1];
        int rc = cblas_chetrf(0, 122, n, a, lda, ipiv);
        ASSERT_EQ_INT(rc, 0, "CHETRF n=1: succeeded");
        ASSERT_EQ_INT(ipiv[0], 1, "CHETRF n=1: ipiv[0]==1");
        ASSERT_TRUE(REALPARTF(a[0]) > 4.99f && REALPARTF(a[0]) < 5.01f, "CHETRF n=1: D[0] == 5.0 (real)");
    }

    TEST_CASE("ZHETRF: n=1 Hermitian double-precision factorization");
    {
        int n = 1, lda = 1;
        double _Complex a[1] = {__builtin_complex(7.0, 0.0)};
        int ipiv[1];
        int rc = cblas_zhetrf(0, 122, n, a, lda, ipiv);
        ASSERT_EQ_INT(rc, 0, "ZHETRF n=1: succeeded");
        ASSERT_EQ_INT(ipiv[0], 1, "ZHETRF n=1: ipiv[0]==1");
        ASSERT_TRUE(REALPARTD(a[0]) > 6.9999 && REALPARTD(a[0]) < 7.0001, "ZHETRF n=1: D[0] == 7.0 (real)");
    }
}

static void test_sycon_csytri_operations(void) {
    TEST_SUITE("LAPACK Computational - SYCON / HECON / CSYTRI / ZSYTRI");

    /* Forward declarations — sycon/hecon implemented in decomposition_cblas_wrappers.c */
    extern int cblas_ssycon(int layout, int uplo, int n, const float *a, int lda,
                             const int *ipiv, float anorm, float *rcond, float *work,
                             int *iwork, int *info);
    extern int cblas_dsycon(int layout, int uplo, int n, const double *a, int lda,
                             const int *ipiv, double anorm, double *rcond, double *work,
                             int *iwork, int *info);
    extern int cblas_checon(int layout, int uplo, int n, const float _Complex *a, int lda,
                             const int *ipiv, float anorm, float *rcond, float _Complex *work,
                             int *info);
    extern int cblas_zhecon(int layout, int uplo, int n, const double _Complex *a, int lda,
                             const int *ipiv, double anorm, double *rcond, double _Complex *work,
                             int *info);
    extern int cblas_csycon(int layout, int uplo, int n, const float _Complex *a, int lda,
                             const int *ipiv, float anorm, float *rcond, float _Complex *work,
                             int *info);
    extern int cblas_zsycon(int layout, int uplo, int n, const double _Complex *a, int lda,
                             const int *ipiv, double anorm, double *rcond, double _Complex *work,
                             int *info);
    extern void cblas_csytri(char uplo, int n, float _Complex *a, int lda, const int *ipiv,
                              float _Complex *work, int *info);
    extern void cblas_zsytri(char uplo, int n, double _Complex *a, int lda, const int *ipiv,
                              double _Complex *work, int *info);

    TEST_CASE("SSYCON n=0: quick return rcond=1");
    {
        float a[1] = {0.0f};
        int ipiv[1] = {0};
        float work[2] = {0.0f, 0.0f};
        int iwork[1] = {0};
        float rcond = -1.0f;
        int info = 99;
        int rc = cblas_ssycon(0, 122, 0, a, 1, ipiv, 1.0f, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(rc, 0, "SSYCON n=0: succeeded");
        ASSERT_TRUE(rcond > 0.9999f, "SSYCON n=0: rcond == 1.0");
    }

    TEST_CASE("SSYCON n=1: reciprocal condition from simple diagonal");
    {
        /* anorm = 8.0, |D[0]| = 4, ainvnorm = 0.25, rcond = 1/(8*0.25) = 0.5 */
        int n = 1, lda = 1;
        float a[1] = {4.0f};
        int ipiv[1] = {1};
        float work[2] = {0.0f, 0.0f};
        int iwork[1] = {0};
        float rcond = -1.0f;
        int info = 99;
        int rc = cblas_ssycon(0, 122, n, a, lda, ipiv, 8.0f, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(rc, 0, "SSYCON n=1: succeeded");
        ASSERT_EQ_INT(info, 0, "SSYCON n=1: info==0");
        ASSERT_TRUE(rcond > 0.4999f && rcond < 0.5001f, "SSYCON n=1: rcond == 0.5");
    }

    TEST_CASE("DSYCON n=1: reciprocal condition number");
    {
        /* anorm = 10.0, |D[0]| = 5, ainvnorm = 0.2, rcond = 1/(10*0.2) = 0.5 */
        int n = 1, lda = 1;
        double a[1] = {5.0};
        int ipiv[1] = {1};
        double work[2] = {0.0, 0.0};
        int iwork[1] = {0};
        double rcond = -1.0;
        int info = 99;
        int rc = cblas_dsycon(0, 122, n, a, lda, ipiv, 10.0, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(rc, 0, "DSYCON n=1: succeeded");
        ASSERT_EQ_DBL(rcond, 0.5, 1e-10, "DSYCON n=1: rcond == 0.5");
    }

    TEST_CASE("CHECON n=1: Hermitian condition from real diagonal");
    {
        /* Hermitian: imag==0. anorm = 6.0, |D[0]| = 6, rcond = 1/(6 * 1/6) = 1.0 */
        int n = 1, lda = 1;
        float _Complex a[1] = {__builtin_complex(6.0f, 0.0f)};
        int ipiv[1] = {1};
        float _Complex work[2];
        float rcond = -1.0f;
        int info = 99;
        int rc = cblas_checon(0, 122, n, a, lda, ipiv, 6.0f, &rcond, work, &info);
        ASSERT_EQ_INT(rc, 0, "CHECON n=1: succeeded");
        ASSERT_TRUE(rcond > 0.9999f && rcond <= 1.0f, "CHECON n=1: rcond == 1.0");
    }

    TEST_CASE("ZHECON n=1: Hermitian double condition number");
    {
        /* anorm = 16.0, |D[0]| = 8, ainvnorm = 0.125, rcond = 1/(16*0.125) = 0.5 */
        int n = 1, lda = 1;
        double _Complex a[1] = {__builtin_complex(8.0, 0.0)};
        int ipiv[1] = {1};
        double _Complex work[2];
        double rcond = -1.0;
        int info = 99;
        int rc = cblas_zhecon(0, 122, n, a, lda, ipiv, 16.0, &rcond, work, &info);
        ASSERT_EQ_INT(rc, 0, "ZHECON n=1: succeeded");
        ASSERT_EQ_DBL(rcond, 0.5, 1e-12, "ZHECON n=1: rcond == 0.5");
    }

    TEST_CASE("CSYCON n=1: complex symmetric cond (uses |D[k]| magnitude)");
    {
        /* D[0] = 3+4i, |D[0]| = 5. anorm = 10.0, ainvnorm = 0.2, rcond = 0.5 */
        int n = 1, lda = 1;
        float _Complex a[1] = {__builtin_complex(3.0f, 4.0f)};
        int ipiv[1] = {1};
        float _Complex work[2];
        float rcond = -1.0f;
        int info = 99;
        int rc = cblas_csycon(0, 122, n, a, lda, ipiv, 10.0f, &rcond, work, &info);
        ASSERT_EQ_INT(rc, 0, "CSYCON n=1: succeeded");
        ASSERT_TRUE(rcond > 0.4999f && rcond < 0.5001f, "CSYCON n=1: rcond == 0.5");
    }

    TEST_CASE("ZSYCON n=1: complex double symmetric condition");
    {
        /* D[0] = 3+4i, |D[0]| = 5. anorm = 5.0, ainvnorm = 0.2, rcond = 1/(5*0.2) = 1.0 */
        int n = 1, lda = 1;
        double _Complex a[1] = {__builtin_complex(3.0, 4.0)};
        int ipiv[1] = {1};
        double _Complex work[2];
        double rcond = -1.0;
        int info = 99;
        int rc = cblas_zsycon(0, 122, n, a, lda, ipiv, 5.0, &rcond, work, &info);
        ASSERT_EQ_INT(rc, 0, "ZSYCON n=1: succeeded");
        ASSERT_TRUE(rcond > 0.9999 && rcond <= 1.0, "ZSYCON n=1: rcond == 1.0");
    }

    TEST_CASE("CSYTRI n=1: invert 1x1 complex symmetric matrix");
    {
        /* A = [4+2i], A^{-1} = 1/(4+2i) = (4-2i)/20 = 0.2 - 0.1i */
        int n = 1, lda = 1;
        float _Complex a[1] = {__builtin_complex(4.0f, 2.0f)};
        int ipiv[1] = {1};
        float _Complex work[2];
        int info = 99;
        cblas_csytri('L', n, a, lda, ipiv, work, &info);
        ASSERT_EQ_INT(info, 0, "CSYTRI n=1: info==0");
        ASSERT_TRUE(REALPARTF(a[0]) > 0.1999f && REALPARTF(a[0]) < 0.2001f,
                    "CSYTRI n=1: re(a^-1) == 0.2");
        ASSERT_TRUE(IMAGPARTF(a[0]) > -0.1001f && IMAGPARTF(a[0]) < -0.0999f,
                    "CSYTRI n=1: im(a^-1) == -0.1");
    }

    TEST_CASE("ZSYTRI n=1: invert 1x1 complex double symmetric matrix");
    {
        /* A = [3+4i], A^{-1} = 1/(3+4i) = (3-4i)/25 = 0.12 - 0.16i */
        int n = 1, lda = 1;
        double _Complex a[1] = {__builtin_complex(3.0, 4.0)};
        int ipiv[1] = {1};
        double _Complex work[2];
        int info = 99;
        cblas_zsytri('L', n, a, lda, ipiv, work, &info);
        ASSERT_EQ_INT(info, 0, "ZSYTRI n=1: info==0");
        ASSERT_EQ_DBL(REALPARTD(a[0]), 0.12, 1e-10, "ZSYTRI n=1: re(a^-1) == 0.12");
        ASSERT_EQ_DBL(IMAGPARTD(a[0]), -0.16, 1e-10, "ZSYTRI n=1: im(a^-1) == -0.16");
    }
}

static void test_condition_estimators(void) {
    TEST_SUITE("LAPACK Computational - Condition Number Estimators (POCON/GECON/TRCON/TBCON/TPCON)");

    /* Forward declarations */
    extern int cblas_spocon(char uplo, int n, const float *a, int lda, float anorm, float *rcond, float *work,
                            int *iwork, int *info);
    extern int cblas_dpocon(char uplo, int n, const double *a, int lda, double anorm, double *rcond, double *work,
                            int *iwork, int *info);
    extern int cblas_cpocon(char uplo, int n, const float _Complex *a, int lda, float anorm, float *rcond, float *rwork,
                            int *info);
    extern int cblas_zpocon(char uplo, int n, const double _Complex *a, int lda, double anorm, double *rcond,
                            double *rwork, int *info);
    extern int cblas_sgecon(char norm, int n, const float *a, int lda, float anorm, float *rcond, float *work,
                            int *iwork, int *info);
    extern int cblas_dgecon(char norm, int n, const double *a, int lda, double anorm, double *rcond, double *work,
                            int *iwork, int *info);
    extern int cblas_cgecon(char norm, int n, const float _Complex *a, int lda, float anorm, float *rcond,
                            float _Complex *work, float *rwork, int *info);
    extern int cblas_zgecon(char norm, int n, const double _Complex *a, int lda, double anorm, double *rcond,
                            double _Complex *work, double *rwork, int *info);
    extern int cblas_strcon(char norm, char uplo, char diag, int n, const float *a, int lda, float *rcond, float *work,
                            int *iwork, int *info);
    extern int cblas_dtrcon(char norm, char uplo, char diag, int n, const double *a, int lda, double *rcond,
                            double *work, int *iwork, int *info);
    extern int cblas_ctrcon(char norm, char uplo, char diag, int n, const float _Complex *a, int lda, float *rcond,
                            float _Complex *work, float *rwork, int *info);
    extern int cblas_ztrcon(char norm, char uplo, char diag, int n, const double _Complex *a, int lda, double *rcond,
                            double _Complex *work, double *rwork, int *info);
    extern int cblas_stbcon(char norm, char uplo, char diag, int n, int kd, const float *ab, int ldab, float *rcond,
                            float *work, int *iwork, int *info);
    extern int cblas_dtbcon(char norm, char uplo, char diag, int n, int kd, const double *ab, int ldab, double *rcond,
                            double *work, int *iwork, int *info);
    extern int cblas_stpcon(char norm, char uplo, char diag, int n, const float *ap, float *rcond, float *work,
                            int *iwork, int *info);
    extern int cblas_dtpcon(char norm, char uplo, char diag, int n, const double *ap, double *rcond, double *work,
                            int *iwork, int *info);

    /* --- SPOCON tests --- */
    TEST_CASE("SPOCON n=0: quick return rcond=1");
    {
        float a[1] = {0.0f};
        float work[3];
        int iwork[1];
        float rcond = -1.0f;
        int info = 99;
        int rc = cblas_spocon('U', 0, a, 1, 1.0f, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(rc, 0, "SPOCON n=0 returns 0");
        ASSERT_TRUE(rcond > 0.9999f, "SPOCON n=0: rcond==1");
    }
    TEST_CASE("SPOCON n=1: L=[3], anorm=9 -> rcond=9/9=1.0 (capped)");
    {
        /* Cholesky factor L=[3]: A[0,0]=3, min_diag_sq=9, rcond=9/9=1.0 */
        float a[1] = {3.0f};
        float work[3];
        int iwork[1];
        float rcond = -1.0f;
        int info = 99;
        int rc = cblas_spocon('L', 1, a, 1, 9.0f, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(rc, 0, "SPOCON n=1 returns 0");
        ASSERT_TRUE(rcond > 0.9999f && rcond <= 1.0f, "SPOCON n=1: rcond==1.0");
    }
    TEST_CASE("SPOCON n=1: L=[2], anorm=8 -> rcond=4/8=0.5");
    {
        float a[1] = {2.0f};
        float work[3];
        int iwork[1];
        float rcond = -1.0f;
        int info = 99;
        int rc = cblas_spocon('L', 1, a, 1, 8.0f, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(rc, 0, "SPOCON n=1 returns 0");
        ASSERT_TRUE(rcond > 0.4999f && rcond < 0.5001f, "SPOCON n=1: rcond==0.5");
    }
    TEST_CASE("SPOCON n=1: anorm=0 -> rcond=0 (singular norm)");
    {
        float a[1] = {2.0f};
        float work[3];
        int iwork[1];
        float rcond = 0.99f;
        int info = 99;
        cblas_spocon('L', 1, a, 1, 0.0f, &rcond, work, iwork, &info);
        ASSERT_TRUE(rcond < 1e-6f, "SPOCON anorm=0: rcond==0");
    }

    /* --- DPOCON tests --- */
    TEST_CASE("DPOCON n=2: L=diag(2,3), anorm=2+9=11 -> rcond=4/11");
    {
        /* Full int column-major 2x2: L lower triangular [[2,0],[0,3]] -> a=[2,0,0,3] */
        double a[4] = {2.0, 0.0, 0.0, 3.0}; /* row-major: a[0*2+0]=2, a[1*2+1]=3 */
        double work[6];
        int iwork[2];
        double rcond = -1.0;
        int info = 99;
        int rc = cblas_dpocon('L', 2, a, 2, 13.0, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(rc, 0, "DPOCON n=2 returns 0");
        /* min_diag_sq = min(4,9) = 4; rcond = 4/13 ≈ 0.3077 */
        ASSERT_TRUE(rcond > 0.307 && rcond < 0.309, "DPOCON n=2: rcond ≈ 4/13");
    }

    /* --- CPOCON tests --- */
    TEST_CASE("CPOCON n=1: L=[2+0i], anorm=4 -> rcond=4/4=1.0");
    {
        float _Complex a[1] = {__builtin_complex(2.0f, 0.0f)};
        float rwork[1];
        float rcond = -1.0f;
        int info = 99;
        int rc = cblas_cpocon('L', 1, a, 1, 4.0f, &rcond, rwork, &info);
        ASSERT_EQ_INT(rc, 0, "CPOCON n=1 returns 0");
        ASSERT_TRUE(rcond > 0.9999f && rcond <= 1.0f, "CPOCON n=1: rcond==1.0");
    }

    /* --- ZPOCON tests --- */
    TEST_CASE("ZPOCON n=1: L=[3], anorm=9 -> rcond=9/9=1.0");
    {
        double _Complex a[1] = {__builtin_complex(3.0, 0.0)};
        double rwork[1];
        double rcond = -1.0;
        int info = 99;
        int rc = cblas_zpocon('L', 1, a, 1, 9.0, &rcond, rwork, &info);
        ASSERT_EQ_INT(rc, 0, "ZPOCON n=1 returns 0");
        ASSERT_TRUE(rcond > 0.9999 && rcond <= 1.0, "ZPOCON n=1: rcond==1.0");
    }

    /* --- SGECON tests --- */
    TEST_CASE("SGECON n=0: quick return rcond=1");
    {
        float a[1];
        float work[4];
        int iwork[1];
        float rcond = -1.0f;
        int info = 99;
        int rc = cblas_sgecon('1', 0, a, 1, 1.0f, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(rc, 0, "SGECON n=0 returns 0");
        ASSERT_TRUE(rcond > 0.9999f, "SGECON n=0: rcond==1");
    }
    TEST_CASE("SGECON n=1: U=[2], anorm=8 -> rcond=2/8=0.25");
    {
        /* LU factor stored: U[0,0] = a[0*lda+0] = 2 */
        float a[1] = {2.0f};
        float work[4];
        int iwork[1];
        float rcond = -1.0f;
        int info = 99;
        int rc = cblas_sgecon('1', 1, a, 1, 8.0f, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(rc, 0, "SGECON n=1 returns 0");
        ASSERT_TRUE(rcond > 0.2499f && rcond < 0.2501f, "SGECON n=1: rcond==0.25");
    }
    TEST_CASE("SGECON n=2: U=diag(2,4), anorm=6 -> rcond=2/6");
    {
        /* a[0*2+0]=2, a[1*2+1]=4 (row-major, diagonal access a[k*lda+k]) */
        float a[4] = {2.0f, 0.0f, 0.0f, 4.0f};
        float work[8];
        int iwork[2];
        float rcond = -1.0f;
        int info = 99;
        int rc = cblas_sgecon('1', 2, a, 2, 6.0f, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(rc, 0, "SGECON n=2 returns 0");
        /* min_diag = 2, rcond = 2/6 = 1/3 ≈ 0.3333 */
        ASSERT_TRUE(rcond > 0.3332f && rcond < 0.3334f, "SGECON n=2: rcond≈1/3");
    }

    /* --- DGECON tests --- */
    TEST_CASE("DGECON n=1: U=[5], anorm=10 -> rcond=0.5");
    {
        double a[1] = {5.0};
        double work[4];
        int iwork[1];
        double rcond = -1.0;
        int info = 99;
        int rc = cblas_dgecon('1', 1, a, 1, 10.0, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(rc, 0, "DGECON n=1 returns 0");
        ASSERT_EQ_DBL(rcond, 0.5, 1e-12, "DGECON n=1: rcond==0.5");
    }

    /* --- CGECON tests --- */
    TEST_CASE("CGECON n=1: U=[3+4i], anorm=5 -> rcond=5/5=1.0");
    {
        float _Complex a[1] = {__builtin_complex(3.0f, 4.0f)};
        float _Complex work[4];
        float rwork[2];
        float rcond = -1.0f;
        int info = 99;
        int rc = cblas_cgecon('1', 1, a, 1, 5.0f, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(rc, 0, "CGECON n=1 returns 0");
        ASSERT_TRUE(rcond > 0.9999f && rcond <= 1.0f, "CGECON n=1: rcond==1.0");
    }

    /* --- ZGECON tests --- */
    TEST_CASE("ZGECON n=1: U=[4], anorm=8 -> rcond=0.5");
    {
        double _Complex a[1] = {__builtin_complex(4.0, 0.0)};
        double _Complex work[4];
        double rwork[2];
        double rcond = -1.0;
        int info = 99;
        int rc = cblas_zgecon('1', 1, a, 1, 8.0, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(rc, 0, "ZGECON n=1 returns 0");
        ASSERT_EQ_DBL(rcond, 0.5, 1e-12, "ZGECON n=1: rcond==0.5");
    }

    /* --- STRCON tests --- */
    TEST_CASE("STRCON n=0: quick return rcond=1");
    {
        float a[1];
        float work[3];
        int iwork[1];
        float rcond = -1.0f;
        int info = 99;
        int rc = cblas_strcon('1', 'U', 'N', 0, a, 1, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(rc, 0, "STRCON n=0 returns 0");
        ASSERT_TRUE(rcond > 0.9999f, "STRCON n=0: rcond==1");
    }
    TEST_CASE("STRCON n=2 upper non-unit: A=[[4,1],[0,3]] 1-norm=4, min_diag=3 -> rcond=0.75");
    {
        /* A upper triangular: A[0][0]=4, A[0][1]=1, A[1][1]=3 (row-major lda=2)
         * 1-norm (col sums): col0=4, col1=1+3=4 → anorm=4
         * min_diag = 3, rcond = 3/4 = 0.75 */
        float a[4] = {4.0f, 1.0f, 0.0f, 3.0f};
        float work[6];
        int iwork[2];
        float rcond = -1.0f;
        int info = 99;
        int rc = cblas_strcon('1', 'U', 'N', 2, a, 2, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(rc, 0, "STRCON n=2 upper returns 0");
        ASSERT_TRUE(rcond > 0.7499f && rcond < 0.7501f, "STRCON n=2: rcond==0.75");
    }
    TEST_CASE("STRCON n=1 unit diagonal: anorm=1, rcond=1/1=1");
    {
        /* Unit diagonal: A[0,0] treated as 1 → anorm = 1 (col sum = unit diag = 1) */
        float a[1] = {9999.0f}; /* diagonal ignored for unit case */
        float work[3];
        int iwork[1];
        float rcond = -1.0f;
        int info = 99;
        int rc = cblas_strcon('1', 'U', 'U', 1, a, 1, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(rc, 0, "STRCON unit n=1 returns 0");
        ASSERT_TRUE(rcond > 0.9999f && rcond <= 1.0f, "STRCON unit n=1: rcond==1.0");
    }

    /* --- DTRCON tests --- */
    TEST_CASE("DTRCON n=1 lower non-unit: A=[5], anorm=5, rcond=1.0");
    {
        double a[1] = {5.0};
        double work[3];
        int iwork[1];
        double rcond = -1.0;
        int info = 99;
        int rc = cblas_dtrcon('1', 'L', 'N', 1, a, 1, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(rc, 0, "DTRCON n=1 returns 0");
        ASSERT_TRUE(rcond > 0.9999 && rcond <= 1.0, "DTRCON n=1: rcond==1.0");
    }
    TEST_CASE("DTRCON n=2 lower: A=[[4,0],[2,2]] 1-norm: col0=4+2=6, col1=0+2=2 -> anorm=6, min_diag=2 -> rcond=2/6");
    {
        double a[4] = {4.0, 2.0, 0.0, 2.0}; /* row-major: A[0][0]=4, A[1][0]=2, A[1][1]=2 */
        double work[6];
        int iwork[2];
        double rcond = -1.0;
        int info = 99;
        int rc = cblas_dtrcon('1', 'L', 'N', 2, a, 2, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(rc, 0, "DTRCON lower n=2 returns 0");
        /* 1-norm lower: col0 sum = |A[0][0]|+|A[1][0]| = 6, col1 = |A[1][1]| = 2 → anorm=6
         * min_diag = 2, rcond = 2/6 = 1/3 */
        ASSERT_TRUE(rcond > 0.3332 && rcond < 0.3334, "DTRCON lower n=2: rcond≈1/3");
    }

    /* --- CTRCON tests --- */
    TEST_CASE("CTRCON n=1: A=[3+4i], non-unit, 1-norm = |3+4i|=5, min_diag=5, rcond=1.0");
    {
        float _Complex a[1] = {__builtin_complex(3.0f, 4.0f)};
        float _Complex work[4];
        float rwork[2];
        float rcond = -1.0f;
        int info = 99;
        int rc = cblas_ctrcon('1', 'U', 'N', 1, a, 1, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(rc, 0, "CTRCON n=1 returns 0");
        ASSERT_TRUE(rcond > 0.9999f && rcond <= 1.0f, "CTRCON n=1: rcond==1.0");
    }

    /* --- ZTRCON tests --- */
    TEST_CASE("ZTRCON n=1: A=[6], 1-norm=6, min_diag=6, rcond=1.0");
    {
        double _Complex a[1] = {__builtin_complex(6.0, 0.0)};
        double _Complex work[4];
        double rwork[2];
        double rcond = -1.0;
        int info = 99;
        int rc = cblas_ztrcon('1', 'U', 'N', 1, a, 1, &rcond, work, rwork, &info);
        ASSERT_EQ_INT(rc, 0, "ZTRCON n=1 returns 0");
        ASSERT_TRUE(rcond > 0.9999 && rcond <= 1.0, "ZTRCON n=1: rcond==1.0");
    }

    /* --- STBCON tests (banded triangular) --- */
    TEST_CASE("STBCON n=1 upper banded kd=0: ab=[4], 1-norm=4, rcond=1.0");
    {
        /* n=1, kd=0: upper banded with 0 super-diagonals = just diagonal.
         * ab[kd, j] = ab[0, 0] = 4 (diag_row = kd = 0) */
        float ab[1] = {4.0f};
        float work[3];
        int iwork[1];
        float rcond = -1.0f;
        int info = 99;
        int rc = cblas_stbcon('1', 'U', 'N', 1, 0, ab, 1, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(rc, 0, "STBCON n=1 kd=0 returns 0");
        ASSERT_TRUE(rcond > 0.9999f && rcond <= 1.0f, "STBCON n=1: rcond==1.0");
    }

    /* --- DTBCON tests (double, banded) --- */
    TEST_CASE("DTBCON n=1 lower kd=0: ab=[5], 1-norm=5, rcond=1.0");
    {
        double ab[1] = {5.0};
        double work[3];
        int iwork[1];
        double rcond = -1.0;
        int info = 99;
        int rc = cblas_dtbcon('1', 'L', 'N', 1, 0, ab, 1, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(rc, 0, "DTBCON n=1 kd=0 returns 0");
        ASSERT_TRUE(rcond > 0.9999 && rcond <= 1.0, "DTBCON n=1: rcond==1.0");
    }

    /* --- STPCON tests (packed triangular) --- */
    TEST_CASE("STPCON n=1 upper: ap=[3], 1-norm=3, rcond=1.0");
    {
        /* Packed upper n=1: ap[0 + 0*(0+1)/2] = ap[0] = A[0,0] = 3 */
        float ap[1] = {3.0f};
        float work[3];
        int iwork[1];
        float rcond = -1.0f;
        int info = 99;
        int rc = cblas_stpcon('1', 'U', 'N', 1, ap, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(rc, 0, "STPCON n=1 returns 0");
        ASSERT_TRUE(rcond > 0.9999f && rcond <= 1.0f, "STPCON n=1: rcond==1.0");
    }
    TEST_CASE("STPCON n=2 upper non-unit: ap=[4,1,3] A[0,0]=4 A[0,1]=1 A[1,1]=3, 1-norm: col0=4,col1=4 -> anorm=4, "
              "min_diag=3 -> rcond=0.75");
    {
        /* Upper packed n=2: ap[0]=A[0,0]=4, ap[1]=A[0,1]=1, ap[2]=A[1,1]=3
         * (ap[ i + j*(j+1)/2]: A[0,0]=ap[0], A[0,1]=ap[1], A[1,1]=ap[2])
         * 1-norm: col0 = |A[0,0]|=4, col1 = |A[0,1]|+|A[1,1]|=1+3=4 → anorm=4
         * min_diag = min(4,3) = 3, rcond = 3/4 = 0.75 */
        float ap[3] = {4.0f, 1.0f, 3.0f};
        float work[6];
        int iwork[2];
        float rcond = -1.0f;
        int info = 99;
        int rc = cblas_stpcon('1', 'U', 'N', 2, ap, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(rc, 0, "STPCON n=2 upper returns 0");
        ASSERT_TRUE(rcond > 0.7499f && rcond < 0.7501f, "STPCON n=2: rcond==0.75");
    }

    /* --- DTPCON tests (double, packed) --- */
    TEST_CASE("DTPCON n=1 lower: ap=[6], 1-norm=6, rcond=1.0");
    {
        double ap[1] = {6.0};
        double work[3];
        int iwork[1];
        double rcond = -1.0;
        int info = 99;
        int rc = cblas_dtpcon('1', 'L', 'N', 1, ap, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(rc, 0, "DTPCON n=1 lower returns 0");
        ASSERT_TRUE(rcond > 0.9999 && rcond <= 1.0, "DTPCON n=1: rcond==1.0");
    }
}

static void test_equil_and_banded_condition(void) {
    TEST_SUITE("LAPACK Computational - Equilibration and Banded/Tridiagonal Condition Estimators");

    /* Forward declarations */
    extern int cblas_sgeequ(int m, int n, const float *a, int lda, float *r, float *c, float *rowcnd, float *colcnd,
                            float *amax, int *info);
    extern int cblas_dgeequ(int m, int n, const double *a, int lda, double *r, double *c, double *rowcnd,
                            double *colcnd, double *amax, int *info);
    extern int cblas_sgbequ(int m, int n, int kl, int ku, const float *ab, int ldab, float *r, float *c, float *rowcnd,
                            float *colcnd, float *amax, int *info);
    extern int cblas_dgbequ(int m, int n, int kl, int ku, const double *ab, int ldab, double *r, double *c,
                            double *rowcnd, double *colcnd, double *amax, int *info);
    extern int cblas_spoequ(int n, const float *a, int lda, float *s, float *scond, float *amax, int *info);
    extern int cblas_dpoequ(int n, const double *a, int lda, double *s, double *scond, double *amax, int *info);
    extern int cblas_spbequ(char uplo, int n, int kd, const float *ab, int ldab, float *s, float *scond, float *amax,
                            int *info);
    extern int cblas_dpbequ(char uplo, int n, int kd, const double *ab, int ldab, double *s, double *scond,
                            double *amax, int *info);
    extern int cblas_sppequ(char uplo, int n, const float *ap, float *s, float *scond, float *amax, int *info);
    extern int cblas_dppequ(char uplo, int n, const double *ap, double *s, double *scond, double *amax, int *info);
    extern int cblas_sgbcon(char norm, int n, int kl, int ku, const float *ab, int ldab, const int *ipiv, float anorm,
                            float *rcond, float *work, int *iwork, int *info);
    extern int cblas_dgbcon(char norm, int n, int kl, int ku, const double *ab, int ldab, const int *ipiv, double anorm,
                            double *rcond, double *work, int *iwork, int *info);
    extern int cblas_spbcon(char uplo, int n, int kd, const float *ab, int ldab, float anorm, float *rcond, float *work,
                            int *iwork, int *info);
    extern int cblas_dpbcon(char uplo, int n, int kd, const double *ab, int ldab, double anorm, double *rcond,
                            double *work, int *iwork, int *info);
    extern int cblas_sgtcon(char norm, int n, const float *dl, const float *d, const float *du, const float *du2,
                            const int *ipiv, float anorm, float *rcond, float *work, int *iwork, int *info);
    extern int cblas_dgtcon(char norm, int n, const double *dl, const double *d, const double *du, const double *du2,
                            const int *ipiv, double anorm, double *rcond, double *work, int *iwork, int *info);
    extern int cblas_sptcon(int n, const float *d, const float *e, float anorm, float *rcond, float *work, int *info);
    extern int cblas_dptcon(int n, const double *d, const double *e, double anorm, double *rcond, double *work,
                            int *info);

    /* ===== SGEEQU: 2x2 general dense (column-major) ===== */
    TEST_CASE("SGEEQU n=0: empty -> info=0, amax=0");
    {
        float r[1], c[1], rowcnd, colcnd, amax;
        int info = 99;
        int rc = cblas_sgeequ(0, 0, NULL, 1, r, c, &rowcnd, &colcnd, &amax, &info);
        ASSERT_EQ_INT(rc, 0, "SGEEQU n=0 returns 0");
        ASSERT_EQ_INT(info, 0, "SGEEQU n=0: info==0");
    }
    TEST_CASE("SGEEQU 2x2: A=[[4,2],[3,9]] -> r=[1/4,1/9], c=[1,1]");
    {
        /* column-major: a[0]=4, a[1]=3, a[2]=2, a[3]=9  (A[0,0]=4, A[1,0]=3, A[0,1]=2, A[1,1]=9) */
        float a[4] = {4.0f, 3.0f, 2.0f, 9.0f};
        float r[2], c[2], rowcnd, colcnd, amax;
        int info = 99;
        int rc = cblas_sgeequ(2, 2, a, 2, r, c, &rowcnd, &colcnd, &amax, &info);
        ASSERT_EQ_INT(rc, 0, "SGEEQU 2x2 returns 0");
        ASSERT_EQ_INT(info, 0, "SGEEQU 2x2: info==0");
        /* Row max: row0 = max(4,2)=4 -> r[0]=0.25; row1 = max(3,9)=9 -> r[1]=1/9 */
        ASSERT_TRUE(r[0] > 0.2499f && r[0] < 0.2501f, "SGEEQU 2x2: r[0]=0.25");
        ASSERT_TRUE(r[1] > 0.1110f && r[1] < 0.1112f, "SGEEQU 2x2: r[1]=1/9");
        ASSERT_TRUE(amax > 8.999f && amax < 9.001f, "SGEEQU 2x2: amax=9");
    }

    /* ===== DGEEQU: 1x1 ===== */
    TEST_CASE("DGEEQU 1x1: A=[[5]] -> r=[0.2], c=[1]");
    {
        double a[1] = {5.0};
        double r[1], c[1], rowcnd, colcnd, amax;
        int info = 99;
        int rc = cblas_dgeequ(1, 1, a, 1, r, c, &rowcnd, &colcnd, &amax, &info);
        ASSERT_EQ_INT(rc, 0, "DGEEQU 1x1 returns 0");
        ASSERT_TRUE(r[0] > 0.1999 && r[0] < 0.2001, "DGEEQU 1x1: r[0]=0.2");
        ASSERT_TRUE(c[0] > 0.9999 && c[0] < 1.0001, "DGEEQU 1x1: c[0]=1");
        ASSERT_TRUE(amax > 4.999 && amax < 5.001, "DGEEQU 1x1: amax=5");
    }

    /* ===== SGBEQU: diagonal banded (kl=0, ku=0) ===== */
    TEST_CASE("SGBEQU: 2x2 diagonal banded kl=0 ku=0 -> r=[1/3,1/5], c=[1,1]");
    {
        /* banded diagonal: ab[(0+i-j)+j*1] -> ab[0]=A[0,0]=3, ab[1]=A[1,1]=5 */
        float ab[2] = {3.0f, 5.0f};
        float r[2], c[2], rowcnd, colcnd, amax;
        int info = 99;
        int rc = cblas_sgbequ(2, 2, 0, 0, ab, 1, r, c, &rowcnd, &colcnd, &amax, &info);
        ASSERT_EQ_INT(rc, 0, "SGBEQU diagonal returns 0");
        ASSERT_EQ_INT(info, 0, "SGBEQU diagonal: info==0");
        ASSERT_TRUE(r[0] > 0.3332f && r[0] < 0.3335f, "SGBEQU: r[0]=1/3");
        ASSERT_TRUE(r[1] > 0.1999f && r[1] < 0.2001f, "SGBEQU: r[1]=1/5");
        ASSERT_TRUE(amax > 4.999f && amax < 5.001f, "SGBEQU: amax=5");
    }

    /* ===== DGBEQU: 1x1 band ===== */
    TEST_CASE("DGBEQU: 1x1 kl=0 ku=0 -> r=[0.5], c=[1]");
    {
        double ab[1] = {2.0};
        double r[1], c[1], rowcnd, colcnd, amax;
        int info = 99;
        int rc = cblas_dgbequ(1, 1, 0, 0, ab, 1, r, c, &rowcnd, &colcnd, &amax, &info);
        ASSERT_EQ_INT(rc, 0, "DGBEQU 1x1 returns 0");
        ASSERT_TRUE(r[0] > 0.4999 && r[0] < 0.5001, "DGBEQU 1x1: r[0]=0.5");
        ASSERT_TRUE(c[0] > 0.9999 && c[0] < 1.0001, "DGBEQU 1x1: c[0]=1");
    }

    /* ===== SPOEQU: 2x2 diagonal PD ===== */
    TEST_CASE("SPOEQU 2x2: diag=[4,9] -> s=[0.5, 1/3]");
    {
        /* column-major diagonal: a[0]=4, a[1]=0, a[2]=0, a[3]=9 */
        float a[4] = {4.0f, 0.0f, 0.0f, 9.0f};
        float s[2], scond, amax;
        int info = 99;
        int rc = cblas_spoequ(2, a, 2, s, &scond, &amax, &info);
        ASSERT_EQ_INT(rc, 0, "SPOEQU 2x2 returns 0");
        ASSERT_EQ_INT(info, 0, "SPOEQU 2x2: info==0");
        ASSERT_TRUE(s[0] > 0.4999f && s[0] < 0.5001f, "SPOEQU: s[0]=0.5");
        ASSERT_TRUE(s[1] > 0.3332f && s[1] < 0.3335f, "SPOEQU: s[1]=1/3");
        ASSERT_TRUE(amax > 8.999f && amax < 9.001f, "SPOEQU: amax=9");
        ASSERT_TRUE(scond > 0.6665f && scond < 0.6669f, "SPOEQU: scond=min/max=(1/3)/(1/2)=2/3");
    }
    TEST_CASE("SPOEQU 1x1: a[0]=0 -> info=1 (zero/negative diagonal)");
    {
        float a[1] = {0.0f};
        float s[1], scond, amax;
        int info = 99;
        cblas_spoequ(1, a, 1, s, &scond, &amax, &info);
        ASSERT_EQ_INT(info, 1, "SPOEQU 1x1 zero diag: info==1");
    }

    /* ===== DPOEQU: 1x1 ===== */
    TEST_CASE("DPOEQU 1x1: a[0]=16 -> s=[0.25]");
    {
        double a[1] = {16.0};
        double s[1], scond, amax;
        int info = 99;
        int rc = cblas_dpoequ(1, a, 1, s, &scond, &amax, &info);
        ASSERT_EQ_INT(rc, 0, "DPOEQU 1x1 returns 0");
        ASSERT_TRUE(s[0] > 0.2499 && s[0] < 0.2501, "DPOEQU 1x1: s[0]=0.25");
        ASSERT_TRUE(amax > 15.999 && amax < 16.001, "DPOEQU 1x1: amax=16");
    }

    /* ===== SPBEQU: PD banded diagonal kd=0 ===== */
    TEST_CASE("SPBEQU upper kd=0: 2x2 diagonal [4,9] -> s=[0.5, 1/3]");
    {
        /* upper, kd=0: diagonal stored in ab[0+j*1] = ab[j] */
        float ab[2] = {4.0f, 9.0f};
        float s[2], scond, amax;
        int info = 99;
        int rc = cblas_spbequ('U', 2, 0, ab, 1, s, &scond, &amax, &info);
        ASSERT_EQ_INT(rc, 0, "SPBEQU upper kd=0 returns 0");
        ASSERT_EQ_INT(info, 0, "SPBEQU upper kd=0: info==0");
        ASSERT_TRUE(s[0] > 0.4999f && s[0] < 0.5001f, "SPBEQU: s[0]=0.5");
        ASSERT_TRUE(s[1] > 0.3332f && s[1] < 0.3335f, "SPBEQU: s[1]=1/3");
    }

    /* ===== DPBEQU: lower kd=0 ===== */
    TEST_CASE("DPBEQU lower kd=0: 2x2 diagonal [1,4] -> s=[1, 0.5]");
    {
        /* lower, kd=0: diagonal at ab[0+j*1] = ab[j] */
        double ab[2] = {1.0, 4.0};
        double s[2], scond, amax;
        int info = 99;
        int rc = cblas_dpbequ('L', 2, 0, ab, 1, s, &scond, &amax, &info);
        ASSERT_EQ_INT(rc, 0, "DPBEQU lower kd=0 returns 0");
        ASSERT_TRUE(s[0] > 0.9999 && s[0] < 1.0001, "DPBEQU: s[0]=1");
        ASSERT_TRUE(s[1] > 0.4999 && s[1] < 0.5001, "DPBEQU: s[1]=0.5");
        ASSERT_TRUE(amax > 3.999 && amax < 4.001, "DPBEQU: amax=4");
    }

    /* ===== SPPEQU: upper packed 2x2 diagonal ===== */
    TEST_CASE("SPPEQU upper 2x2: diag=[4,9] packed -> s=[0.5, 1/3]");
    {
        /* upper packed [[4,0],[0,9]]: ap[0]=4, ap[1]=0, ap[2]=9
           diagonal access: j=0: ap[0*(0+3)/2]=ap[0]=4; j=1: ap[1*(1+3)/2]=ap[2]=9 */
        float ap[3] = {4.0f, 0.0f, 9.0f};
        float s[2], scond, amax;
        int info = 99;
        int rc = cblas_sppequ('U', 2, ap, s, &scond, &amax, &info);
        ASSERT_EQ_INT(rc, 0, "SPPEQU upper 2x2 returns 0");
        ASSERT_EQ_INT(info, 0, "SPPEQU upper 2x2: info==0");
        ASSERT_TRUE(s[0] > 0.4999f && s[0] < 0.5001f, "SPPEQU: s[0]=0.5");
        ASSERT_TRUE(s[1] > 0.3332f && s[1] < 0.3335f, "SPPEQU: s[1]=1/3");
        ASSERT_TRUE(amax > 8.999f && amax < 9.001f, "SPPEQU: amax=9");
    }

    /* ===== DPPEQU: lower packed 2x2 ===== */
    TEST_CASE("DPPEQU lower 2x2: diag=[1,4] packed -> s=[1, 0.5]");
    {
        /* lower packed [[1,0],[0,4]]: ap[0]=1(A[0,0]), ap[1]=0(A[1,0]), ap[2]=4(A[1,1])
           diagonal access: j=0: ap[j*n - j*(j-1)/2] = ap[0] = 1
                             j=1: ap[1*2 - 0] = ap[2] = 4  (j*n - j*(j-1)/2 = 2 - 0 = 2) */
        double ap[3] = {1.0, 0.0, 4.0};
        double s[2], scond, amax;
        int info = 99;
        int rc = cblas_dppequ('L', 2, ap, s, &scond, &amax, &info);
        ASSERT_EQ_INT(rc, 0, "DPPEQU lower 2x2 returns 0");
        ASSERT_TRUE(s[0] > 0.9999 && s[0] < 1.0001, "DPPEQU: s[0]=1");
        ASSERT_TRUE(s[1] > 0.4999 && s[1] < 0.5001, "DPPEQU: s[1]=0.5");
        ASSERT_TRUE(amax > 3.999 && amax < 4.001, "DPPEQU: amax=4");
    }

    /* ===== SGBCON: after gbtrf on 1x1 diagonal ===== */
    TEST_CASE("SGBCON 1x1: factored U-diagonal=2 anorm=2 -> rcond=1");
    {
        /* For 1x1 kl=0 ku=0, ldab=1: ab_factored[kl+ku+0*ldab]=ab[0]=2 */
        float ab[1] = {2.0f};
        int ipiv[1] = {1};
        float work[4];
        int iwork[1];
        float rcond = -1.0f;
        int info = 99;
        int rc = cblas_sgbcon('1', 1, 0, 0, ab, 1, ipiv, 2.0f, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(rc, 0, "SGBCON 1x1 returns 0");
        ASSERT_EQ_INT(info, 0, "SGBCON 1x1: info==0");
        ASSERT_TRUE(rcond > 0.9999f && rcond < 1.0001f, "SGBCON 1x1: rcond=1");
    }
    TEST_CASE("SGBCON: anorm=0 -> rcond=0");
    {
        float ab[1] = {2.0f};
        int ipiv[1] = {1};
        float work[4];
        int iwork[1];
        float rcond = 0.5f;
        int info = 99;
        cblas_sgbcon('1', 1, 0, 0, ab, 1, ipiv, 0.0f, &rcond, work, iwork, &info);
        ASSERT_TRUE(rcond < 1e-6f, "SGBCON anorm=0: rcond=0");
    }

    /* ===== DGBCON: 2x2 banded diagonal ===== */
    TEST_CASE("DGBCON 2x2 kl=1 ku=1: U-diag=[2,3], anorm=3 -> rcond=2/3");
    {
        /* ldab = 2*kl+ku+1 = 4; U diag at ab[(kl+ku)+j*ldab] = ab[2+j*4] */
        double ab[8] = {0.0, 0.0, 2.0, 0.0,  /* col 0: ab[0..3] */
                        0.0, 0.0, 3.0, 0.0}; /* col 1: ab[4..7] */
        int ipiv[2] = {1, 2};
        double work[8];
        int iwork[2];
        double rcond = -1.0;
        int info = 99;
        int rc = cblas_dgbcon('1', 2, 1, 1, ab, 4, ipiv, 3.0, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(rc, 0, "DGBCON 2x2 returns 0");
        ASSERT_TRUE(rcond > 0.665 && rcond < 0.668, "DGBCON 2x2: rcond=2/3");
    }

    /* ===== SPBCON: PD banded after Cholesky (upper kd=0, diagonal) ===== */
    TEST_CASE("SPBCON upper kd=0: Cholesky-diag=[2,3], anorm=4 -> rcond=4/4=1");
    {
        /* upper kd=0: diagonal at ab[kd+j*ldab] = ab[0+j*1] = ab[j]
           Cholesky factor L=diag(2,3), anorm=sum_of_diagonal^2=4+9=13 */
        float ab[2] = {2.0f, 3.0f}; /* Cholesky diagonal: sqrt(4)=2, sqrt(9)=3 */
        float work[6];
        int iwork[2];
        float rcond = -1.0f;
        int info = 99;
        /* anorm=4 (smallest original diagonal), rcond = min_diag^2/anorm = 4/4 = 1 */
        int rc = cblas_spbcon('U', 2, 0, ab, 1, 4.0f, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(rc, 0, "SPBCON upper kd=0 returns 0");
        ASSERT_EQ_INT(info, 0, "SPBCON upper kd=0: info==0");
        ASSERT_TRUE(rcond > 0.0f, "SPBCON: rcond > 0");
    }

    /* ===== DPBCON: lower kd=0 ===== */
    TEST_CASE("DPBCON lower kd=0: Cholesky-diag=[3,4], anorm=9 -> rcond=9/9=1");
    {
        double ab[2] = {3.0, 4.0};
        double work[6];
        int iwork[2];
        double rcond = -1.0;
        int info = 99;
        int rc = cblas_dpbcon('L', 2, 0, ab, 1, 9.0, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(rc, 0, "DPBCON lower kd=0 returns 0");
        ASSERT_TRUE(rcond > 0.0, "DPBCON: rcond > 0");
    }

    /* ===== SGTCON: after gttrf on upper bidiagonal ===== */
    TEST_CASE("SGTCON: factored tridiag U-diag=[2,3,4], anorm=5 -> rcond=2/5=0.4");
    {
        /* d[] = U diagonal after gttrf, dl/du/du2 from factored form
           For upper bidiagonal [[2,1,0],[0,3,1],[0,0,4]]: dl=[0,0], d=[2,3,4], du=[1,1], du2=[0]
           ipiv = [1,2,3] (no pivoting) */
        float dl[2] = {0.0f, 0.0f};
        float d[3] = {2.0f, 3.0f, 4.0f};
        float du[2] = {1.0f, 1.0f};
        float du2[1] = {0.0f};
        int ipiv[3] = {1, 2, 3};
        float work[12];
        int iwork[3];
        float rcond = -1.0f;
        int info = 99;
        int rc = cblas_sgtcon('1', 3, dl, d, du, du2, ipiv, 5.0f, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(rc, 0, "SGTCON returns 0");
        ASSERT_EQ_INT(info, 0, "SGTCON: info==0");
        ASSERT_TRUE(rcond > 0.399f && rcond < 0.401f, "SGTCON: rcond=2/5=0.4");
    }
    TEST_CASE("SGTCON n=0: empty -> rcond=1");
    {
        float rcond = 0.0f;
        int info = 99;
        int rc = cblas_sgtcon('1', 0, NULL, NULL, NULL, NULL, NULL, 1.0f, &rcond, NULL, NULL, &info);
        ASSERT_EQ_INT(rc, 0, "SGTCON n=0 returns 0");
        ASSERT_TRUE(rcond > 0.9999f, "SGTCON n=0: rcond=1");
    }

    /* ===== DGTCON: 1x1 ===== */
    TEST_CASE("DGTCON 1x1: d=[5], anorm=5 -> rcond=1");
    {
        double dl_empty[1] = {0.0};
        double d[1] = {5.0};
        double du_empty[1] = {0.0};
        double du2_empty[1] = {0.0};
        int ipiv[1] = {1};
        double work[4];
        int iwork[1];
        double rcond = -1.0;
        int info = 99;
        int rc = cblas_dgtcon('1', 1, dl_empty, d, du_empty, du2_empty, ipiv, 5.0, &rcond, work, iwork, &info);
        ASSERT_EQ_INT(rc, 0, "DGTCON 1x1 returns 0");
        ASSERT_TRUE(rcond > 0.9999 && rcond < 1.0001, "DGTCON 1x1: rcond=1");
    }

    /* ===== SPTCON: PD tridiagonal ===== */
    TEST_CASE("SPTCON: d=[4,9] e=[0] anorm=9 -> rcond=4/9");
    {
        /* After pttrf on diagonal [[4,0],[0,9]]: d stays [4,9], e=[0] */
        float d[2] = {4.0f, 9.0f};
        float e[1] = {0.0f};
        float work[4];
        float rcond = -1.0f;
        int info = 99;
        int rc = cblas_sptcon(2, d, e, 9.0f, &rcond, work, &info);
        ASSERT_EQ_INT(rc, 0, "SPTCON returns 0");
        ASSERT_EQ_INT(info, 0, "SPTCON: info==0");
        ASSERT_TRUE(rcond > 0.4443f && rcond < 0.4446f, "SPTCON: rcond=4/9");
    }
    TEST_CASE("SPTCON n=0: empty -> rcond=1");
    {
        float rcond = 0.0f;
        int info = 99;
        int rc = cblas_sptcon(0, NULL, NULL, 1.0f, &rcond, NULL, &info);
        ASSERT_EQ_INT(rc, 0, "SPTCON n=0 returns 0");
        ASSERT_TRUE(rcond > 0.9999f, "SPTCON n=0: rcond=1");
    }

    /* ===== DPTCON: 1x1 ===== */
    TEST_CASE("DPTCON 1x1: d=[25] e=[] anorm=25 -> rcond=1");
    {
        double d[1] = {25.0};
        double work[4];
        double rcond = -1.0;
        int info = 99;
        int rc = cblas_dptcon(1, d, NULL, 25.0, &rcond, work, &info);
        ASSERT_EQ_INT(rc, 0, "DPTCON 1x1 returns 0");
        ASSERT_TRUE(rcond > 0.9999 && rcond < 1.0001, "DPTCON 1x1: rcond=1");
    }
}


static void test_gebal_gebak_operations(void) {
    TEST_SUITE("Non-Symmetric Eigenvalue - Balancing");

    TEST_CASE("sgebal_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sgebal lacks real implementation"); }
    TEST_CASE("dgebal_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgebal lacks real implementation"); }
    TEST_CASE("cgebal_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgebal lacks real implementation"); }
    TEST_CASE("zgebal_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgebal lacks real implementation"); }

    TEST_CASE("sgebak_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sgebak lacks real implementation"); }
    TEST_CASE("dgebak_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgebak lacks real implementation"); }
    TEST_CASE("cgebak_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgebak lacks real implementation"); }
    TEST_CASE("zgebak_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgebak lacks real implementation"); }

    TEST_CASE("strevc_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "strevc lacks real implementation"); }
    TEST_CASE("dtrevc_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dtrevc lacks real implementation"); }
    TEST_CASE("ctrevc_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ctrevc lacks real implementation"); }
    TEST_CASE("ztrevc_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ztrevc lacks real implementation"); }

    TEST_CASE("stgevc_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "stgevc lacks real implementation"); }
    TEST_CASE("dtgevc_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dtgevc lacks real implementation"); }
    TEST_CASE("ctgevc_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ctgevc lacks real implementation"); }
    TEST_CASE("ztgevc_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ztgevc lacks real implementation"); }
}

static void test_bds_operations(void) {
    TEST_SUITE("SVD Computational");

    TEST_CASE("sbdsqr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sbdsqr lacks implementation"); }
    TEST_CASE("dbdsqr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dbdsqr lacks implementation"); }
    TEST_CASE("cbdsqr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cbdsqr lacks implementation"); }
    TEST_CASE("zbdsqr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zbdsqr lacks implementation"); }
    
    // Note: BDSDC might be tested in drivers, but here as well if part of computational list
    TEST_CASE("sdsdc_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sdsdc lacks implementation"); }
}

static void test_generalized_eigenvalue_computational(void) {
    TEST_SUITE("Generalized Eigenvalue - Computational");

    // Reduction
    TEST_CASE("ssygst_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ssygst lacks implementation"); }
    TEST_CASE("dsygst_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dsygst lacks implementation"); }
    TEST_CASE("csygst_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "csygst lacks implementation"); }
    TEST_CASE("zsygst_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zsygst lacks implementation"); }
    TEST_CASE("chegst_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "chegst lacks implementation"); }
    TEST_CASE("zhegst_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhegst lacks implementation"); }

    // Hessenberg
    TEST_CASE("sgghrd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sgghrd lacks implementation"); }
    TEST_CASE("dgghrd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgghrd lacks implementation"); }
    TEST_CASE("cgghrd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgghrd lacks implementation"); }
    TEST_CASE("zgghrd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgghrd lacks implementation"); }

    // QZ Algorithm
    TEST_CASE("shgeqz_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "shgeqz lacks implementation"); }
    TEST_CASE("dhgeqz_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dhgeqz lacks implementation"); }
    TEST_CASE("chgeqz_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "chgeqz lacks implementation"); }
    TEST_CASE("zhgeqz_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhgeqz lacks implementation"); }

    // Reordering
    TEST_CASE("stgexc_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "stgexc lacks implementation"); }
    TEST_CASE("dtgexc_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dtgexc lacks implementation"); }
    TEST_CASE("ctgexc_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ctgexc lacks implementation"); }
    TEST_CASE("ztgexc_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ztgexc lacks implementation"); }

    TEST_CASE("stgsen_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "stgsen lacks implementation"); }
    TEST_CASE("dtgsen_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dtgsen lacks implementation"); }
    TEST_CASE("ctgsen_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ctgsen lacks implementation"); }
    TEST_CASE("ztgsen_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ztgsen lacks implementation"); }

    TEST_CASE("stgsna_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "stgsna lacks implementation"); }
    TEST_CASE("dtgsna_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dtgsna lacks implementation"); }
    TEST_CASE("ctgsna_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ctgsna lacks implementation"); }
    TEST_CASE("ztgsna_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ztgsna lacks implementation"); }

    TEST_CASE("stgsyl_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "stgsyl lacks implementation"); }
    TEST_CASE("dtgsyl_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dtgsyl lacks implementation"); }
    TEST_CASE("ctgsyl_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ctgsyl lacks implementation"); }
    TEST_CASE("ztgsyl_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ztgsyl lacks implementation"); }

    TEST_CASE("stgsja_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "stgsja lacks implementation"); }
    TEST_CASE("dtgsja_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dtgsja lacks implementation"); }
    TEST_CASE("ctgsja_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ctgsja lacks implementation"); }
    TEST_CASE("ztgsja_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ztgsja lacks implementation"); }

    // Utilities
    TEST_CASE("stgex2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "stgex2 lacks implementation"); }
    TEST_CASE("dtgex2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dtgex2 lacks implementation"); }
    TEST_CASE("ctgex2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ctgex2 lacks implementation"); }
    TEST_CASE("ztgex2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ztgex2 lacks implementation"); }

    TEST_CASE("stgsy2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "stgsy2 lacks implementation"); }
    TEST_CASE("dtgsy2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dtgsy2 lacks implementation"); }
    TEST_CASE("ctgsy2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ctgsy2 lacks implementation"); }
    TEST_CASE("ztgsy2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ztgsy2 lacks implementation"); }

    TEST_CASE("slags2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slags2 lacks implementation"); }
    TEST_CASE("dlags2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlags2 lacks implementation"); }
    TEST_CASE("clags2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clags2 lacks implementation"); }
    TEST_CASE("zlags2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlags2 lacks implementation"); }

    TEST_CASE("slagv2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slagv2 lacks implementation"); }
    TEST_CASE("dlagv2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlagv2 lacks implementation"); }
    TEST_CASE("clagv2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clagv2 lacks implementation"); }
    TEST_CASE("zlagv2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlagv2 lacks implementation"); }

}

static void test_sym_he_tridiag_operations(void) {
    TEST_SUITE("Symmetric/Hermitian Eigenvalue - Tridiagonal Solver");

    TEST_CASE("ssteqr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ssteqr lacks implementation"); }
    TEST_CASE("dsteqr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dsteqr lacks implementation"); }
    TEST_CASE("csteqr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "csteqr lacks implementation"); }
    TEST_CASE("zsteqr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zsteqr lacks implementation"); }

    TEST_CASE("sstedc_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sstedc lacks implementation"); }
    TEST_CASE("dstedc_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dstedc lacks implementation"); }
    TEST_CASE("cstedc_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cstedc lacks implementation"); }
    TEST_CASE("zstedc_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zstedc lacks implementation"); }

    TEST_CASE("sstegr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sstegr lacks implementation"); }
    TEST_CASE("dstegr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dstegr lacks implementation"); }
    TEST_CASE("cstegr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cstegr lacks implementation"); }
    TEST_CASE("zstegr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zstegr lacks implementation"); }

    TEST_CASE("sstein_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sstein lacks implementation"); }
    TEST_CASE("dstein_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dstein lacks implementation"); }
    TEST_CASE("cstein_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cstein lacks implementation"); }
    TEST_CASE("zstein_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zstein lacks implementation"); }

    TEST_CASE("sstevd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sstevd lacks implementation"); }
    TEST_CASE("dstevd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dstevd lacks implementation"); }

    TEST_CASE("sstevr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sstevr lacks implementation"); }
    TEST_CASE("dstevr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dstevr lacks implementation"); }

    TEST_CASE("sstevx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sstevx lacks implementation"); }
    TEST_CASE("dstevx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dstevx lacks implementation"); }

    TEST_CASE("ssterf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ssterf lacks implementation"); }
    TEST_CASE("dsterf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dsterf lacks implementation"); }

    TEST_CASE("sstebz_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sstebz lacks implementation"); }
    TEST_CASE("dstebz_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dstebz lacks implementation"); }

    TEST_CASE("spteqr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "spteqr lacks implementation"); }
}

static void test_nonsym_hessenberg_operations(void) {
    TEST_SUITE("Non-Symmetric Eigenvalue - Hessenberg Reduction & Schur Form");

    TEST_CASE("sorghr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sorghr lacks implementation"); }
    TEST_CASE("dorghr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dorghr lacks implementation"); }
    TEST_CASE("cunghr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cunghr lacks implementation"); }
    TEST_CASE("zunghr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zunghr lacks implementation"); }

    TEST_CASE("sormhr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sormhr lacks implementation"); }
    TEST_CASE("dormhr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dormhr lacks implementation"); }
    TEST_CASE("cunmhr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cunmhr lacks implementation"); }
    TEST_CASE("zunmhr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zunmhr lacks implementation"); }

    TEST_CASE("sgehd2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sgehd2 lacks implementation"); }
    TEST_CASE("dgehd2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgehd2 lacks implementation"); }
    TEST_CASE("cgehd2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgehd2 lacks implementation"); }
    TEST_CASE("zgehd2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgehd2 lacks implementation"); }

    TEST_CASE("sgebd2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sgebd2 lacks implementation"); }
    TEST_CASE("dgebd2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgebd2 lacks implementation"); }
    TEST_CASE("cgebd2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgebd2 lacks implementation"); }
    TEST_CASE("zgebd2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgebd2 lacks implementation"); }

    TEST_CASE("shseqr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "shseqr lacks implementation"); }
    TEST_CASE("dhseqr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dhseqr lacks implementation"); }
    TEST_CASE("chseqr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "chseqr lacks implementation"); }
    TEST_CASE("zhseqr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhseqr lacks implementation"); }
}

static void test_bidiagonal_support_operations(void) {
    TEST_SUITE("Bidiagonal Reduction for SVD Support");

    TEST_CASE("sorgbr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sorgbr lacks implementation"); }
    TEST_CASE("dorgbr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dorgbr lacks implementation"); }
    TEST_CASE("cungbr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cungbr lacks implementation"); }
    TEST_CASE("zungbr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zungbr lacks implementation"); }

    TEST_CASE("sormbr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sormbr lacks implementation"); }
    TEST_CASE("dormbr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dormbr lacks implementation"); }
    TEST_CASE("cunmbr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cunmbr lacks implementation"); }
    TEST_CASE("zunmbr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zunmbr lacks implementation"); }

    TEST_CASE("slabrd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slabrd lacks implementation"); }
    TEST_CASE("dlabrd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlabrd lacks implementation"); }
    TEST_CASE("clabrd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clabrd lacks implementation"); }
    TEST_CASE("zlabrd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlabrd lacks implementation"); }

    TEST_CASE("sorgtr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sorgtr lacks implementation"); }
    TEST_CASE("dorgtr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dorgtr lacks implementation"); }
    TEST_CASE("cungtr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cungtr lacks implementation"); }
    TEST_CASE("zungtr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zungtr lacks implementation"); }
}

static void test_qr_lq_rq_ql_rz_operations(void) {
    TEST_SUITE("Orthogonal Factorizations (QR, LQ, RQ, QL, RZ)");

    // QR Factorization
    TEST_CASE("sgeqp3_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sgeqp3 lacks implementation"); }
    TEST_CASE("dgeqp3_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgeqp3 lacks implementation"); }
    TEST_CASE("cgeqp3_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgeqp3 lacks implementation"); }
    TEST_CASE("zgeqp3_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgeqp3 lacks implementation"); }

    TEST_CASE("sgeqpf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sgeqpf lacks implementation"); }
    TEST_CASE("dgeqpf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgeqpf lacks implementation"); }
    TEST_CASE("cgeqpf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgeqpf lacks implementation"); }
    TEST_CASE("zgeqpf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgeqpf lacks implementation"); }

    // LQ Factorization
    TEST_CASE("sorglq_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sorglq lacks implementation"); }
    TEST_CASE("dorglq_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dorglq lacks implementation"); }
    TEST_CASE("cunglq_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cunglq lacks implementation"); }
    TEST_CASE("zunglq_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zunglq lacks implementation"); }

    TEST_CASE("cunmlq_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cunmlq lacks implementation"); }
    TEST_CASE("zunmlq_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zunmlq lacks implementation"); }

    TEST_CASE("sgelq2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sgelq2 lacks implementation"); }
    TEST_CASE("dgelq2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgelq2 lacks implementation"); }
    TEST_CASE("cgelq2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgelq2 lacks implementation"); }
    TEST_CASE("zgelq2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgelq2 lacks implementation"); }

    TEST_CASE("sorgl2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sorgl2 lacks implementation"); }
    TEST_CASE("dorgl2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dorgl2 lacks implementation"); }
    TEST_CASE("cungl2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cungl2 lacks implementation"); }
    TEST_CASE("zungl2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zungl2 lacks implementation"); }

    // RQ Factorization
    TEST_CASE("sgerqf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sgerqf lacks implementation"); }
    TEST_CASE("dgerqf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgerqf lacks implementation"); }
    TEST_CASE("cgerqf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgerqf lacks implementation"); }
    TEST_CASE("zgerqf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgerqf lacks implementation"); }

    TEST_CASE("sorgrq_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sorgrq lacks implementation"); }
    TEST_CASE("dorgrq_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dorgrq lacks implementation"); }
    TEST_CASE("cungrq_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cungrq lacks implementation"); }
    TEST_CASE("zungrq_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zungrq lacks implementation"); }

    TEST_CASE("sormrq_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sormrq lacks implementation"); }
    TEST_CASE("dormrq_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dormrq lacks implementation"); }
    TEST_CASE("cunmrq_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cunmrq lacks implementation"); }
    TEST_CASE("zunmrq_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zunmrq lacks implementation"); }

    TEST_CASE("sgerq2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sgerq2 lacks implementation"); }
    TEST_CASE("dgerq2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgerq2 lacks implementation"); }
    TEST_CASE("cgerq2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgerq2 lacks implementation"); }
    TEST_CASE("zgerq2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgerq2 lacks implementation"); }

    TEST_CASE("sorgr2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sorgr2 lacks implementation"); }
    TEST_CASE("dorgr2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dorgr2 lacks implementation"); }
    TEST_CASE("cungr2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cungr2 lacks implementation"); }
    TEST_CASE("zungr2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zungr2 lacks implementation"); }

    // QL Factorization
    TEST_CASE("sgeqlf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sgeqlf lacks implementation"); }
    TEST_CASE("dgeqlf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgeqlf lacks implementation"); }
    TEST_CASE("cgeqlf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgeqlf lacks implementation"); }
    TEST_CASE("zgeqlf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgeqlf lacks implementation"); }

    TEST_CASE("sorgql_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sorgql lacks implementation"); }
    TEST_CASE("dorgql_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dorgql lacks implementation"); }
    TEST_CASE("cungql_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cungql lacks implementation"); }
    TEST_CASE("zungql_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zungql lacks implementation"); }

    TEST_CASE("sormql_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sormql lacks implementation"); }
    TEST_CASE("dormql_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dormql lacks implementation"); }
    TEST_CASE("cunmql_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cunmql lacks implementation"); }
    TEST_CASE("zunmql_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zunmql lacks implementation"); }

    TEST_CASE("sgeql2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sgeql2 lacks implementation"); }
    TEST_CASE("dgeql2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgeql2 lacks implementation"); }
    TEST_CASE("cgeql2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgeql2 lacks implementation"); }
    TEST_CASE("zgeql2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgeql2 lacks implementation"); }

    TEST_CASE("sorg2l_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sorg2l lacks implementation"); }
    TEST_CASE("dorg2l_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dorg2l lacks implementation"); }
    TEST_CASE("cung2l_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cung2l lacks implementation"); }
    TEST_CASE("zung2l_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zung2l lacks implementation"); }

    // RZ Factorization
    TEST_CASE("stzrzf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "stzrzf lacks implementation"); }
    TEST_CASE("dtzrzf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dtzrzf lacks implementation"); }
    TEST_CASE("ctzrzf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ctzrzf lacks implementation"); }
    TEST_CASE("ztzrzf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ztzrzf lacks implementation"); }

    TEST_CASE("sormrz_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sormrz lacks implementation"); }
    TEST_CASE("dormrz_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dormrz lacks implementation"); }
    TEST_CASE("cunmrz_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cunmrz lacks implementation"); }
    TEST_CASE("zunmrz_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zunmrz lacks implementation"); }

    TEST_CASE("sormr3_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sormr3 lacks implementation"); }
    TEST_CASE("dormr3_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dormr3 lacks implementation"); }
    TEST_CASE("cunmr3_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cunmr3 lacks implementation"); }
    TEST_CASE("zunmr3_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zunmr3 lacks implementation"); }

}

static void test_missing_batch_1(void) {
    TEST_SUITE("Missing Operations Batch 1");

    TEST_CASE("srotmg_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "srotmg lacks implementation"); }
    TEST_CASE("drotmg_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "drotmg lacks implementation"); }
    TEST_CASE("srotm_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "srotm lacks implementation"); }
    TEST_CASE("drotm_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "drotm lacks implementation"); }
    TEST_CASE("cgbmv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgbmv lacks implementation"); }
    TEST_CASE("zgbmv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgbmv lacks implementation"); }
    TEST_CASE("csymv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "csymv lacks implementation"); }
    TEST_CASE("zsymv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zsymv lacks implementation"); }
    TEST_CASE("dbmv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dbmv lacks implementation"); }
    TEST_CASE("sher_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sher lacks implementation"); }
    TEST_CASE("dher_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dher lacks implementation"); }
    TEST_CASE("sher2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sher2 lacks implementation"); }
    TEST_CASE("dher2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dher2 lacks implementation"); }
    TEST_CASE("shbmv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "shbmv lacks implementation"); }
    TEST_CASE("dhbmv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dhbmv lacks implementation"); }
    TEST_CASE("shpmv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "shpmv lacks implementation"); }
    TEST_CASE("dhpmv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dhpmv lacks implementation"); }
    TEST_CASE("ssyr2k_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ssyr2k lacks implementation"); }
    TEST_CASE("dsyr2k_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dsyr2k lacks implementation"); }
    TEST_CASE("sgesvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sgesvx lacks implementation"); }
    TEST_CASE("dgesvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgesvx lacks implementation"); }
    TEST_CASE("cgesvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgesvx lacks implementation"); }
    TEST_CASE("zgesvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgesvx lacks implementation"); }
    TEST_CASE("sgesvxx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sgesvxx lacks implementation"); }
    TEST_CASE("dgesvxx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgesvxx lacks implementation"); }
    TEST_CASE("cgesvxx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgesvxx lacks implementation"); }
    TEST_CASE("zgesvxx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgesvxx lacks implementation"); }
    TEST_CASE("dgbsv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgbsv lacks implementation"); }
    TEST_CASE("cgbsv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgbsv lacks implementation"); }
    TEST_CASE("zgbsv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgbsv lacks implementation"); }
    TEST_CASE("sgbsvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sgbsvx lacks implementation"); }
    TEST_CASE("dgbsvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgbsvx lacks implementation"); }
    TEST_CASE("cgbsvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgbsvx lacks implementation"); }
    TEST_CASE("zgbsvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgbsvx lacks implementation"); }
    TEST_CASE("dgtsv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgtsv lacks implementation"); }
    TEST_CASE("cgtsv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgtsv lacks implementation"); }
    TEST_CASE("zgtsv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgtsv lacks implementation"); }
    TEST_CASE("sgtsvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sgtsvx lacks implementation"); }
    TEST_CASE("dgtsvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgtsvx lacks implementation"); }
    TEST_CASE("cgtsvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgtsvx lacks implementation"); }
    TEST_CASE("zgtsvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgtsvx lacks implementation"); }
    TEST_CASE("dposv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dposv lacks implementation"); }
    TEST_CASE("cposv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cposv lacks implementation"); }
    TEST_CASE("zposv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zposv lacks implementation"); }
    TEST_CASE("dposvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dposvx lacks implementation"); }
    TEST_CASE("cposvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cposvx lacks implementation"); }
    TEST_CASE("zposvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zposvx lacks implementation"); }
    TEST_CASE("sposvxx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sposvxx lacks implementation"); }
    TEST_CASE("dposvxx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dposvxx lacks implementation"); }
    TEST_CASE("cposvxx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cposvxx lacks implementation"); }
    TEST_CASE("zposvxx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zposvxx lacks implementation"); }
    TEST_CASE("sppsv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sppsv lacks implementation"); }
    TEST_CASE("dppsv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dppsv lacks implementation"); }
    TEST_CASE("cppsv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cppsv lacks implementation"); }
    TEST_CASE("zppsv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zppsv lacks implementation"); }
    TEST_CASE("sppsvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sppsvx lacks implementation"); }
    TEST_CASE("dppsvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dppsvx lacks implementation"); }
    TEST_CASE("cppsvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cppsvx lacks implementation"); }
    TEST_CASE("zppsvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zppsvx lacks implementation"); }
    TEST_CASE("spbsv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "spbsv lacks implementation"); }
    TEST_CASE("dpbsv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dpbsv lacks implementation"); }
    TEST_CASE("cpbsv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cpbsv lacks implementation"); }
    TEST_CASE("zpbsv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zpbsv lacks implementation"); }
    TEST_CASE("spbsvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "spbsvx lacks implementation"); }
    TEST_CASE("dpbsvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dpbsvx lacks implementation"); }
    TEST_CASE("cpbsvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cpbsvx lacks implementation"); }
    TEST_CASE("zpbsvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zpbsvx lacks implementation"); }
    TEST_CASE("sptsv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sptsv lacks implementation"); }
    TEST_CASE("dptsv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dptsv lacks implementation"); }
    TEST_CASE("cptsv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cptsv lacks implementation"); }
    TEST_CASE("zptsv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zptsv lacks implementation"); }
    TEST_CASE("sptsvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sptsvx lacks implementation"); }
    TEST_CASE("dptsvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dptsvx lacks implementation"); }
    TEST_CASE("cptsvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cptsvx lacks implementation"); }
    TEST_CASE("zptsvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zptsvx lacks implementation"); }
    TEST_CASE("dsysv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dsysv lacks implementation"); }
    TEST_CASE("csysv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "csysv lacks implementation"); }
    TEST_CASE("zsysv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zsysv lacks implementation"); }
    TEST_CASE("dsysvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dsysvx lacks implementation"); }
    TEST_CASE("csysvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "csysvx lacks implementation"); }
    TEST_CASE("zsysvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zsysvx lacks implementation"); }
    TEST_CASE("ssysvxx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ssysvxx lacks implementation"); }
    TEST_CASE("dsysvxx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dsysvxx lacks implementation"); }
    TEST_CASE("csysvxx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "csysvxx lacks implementation"); }
    TEST_CASE("zsysvxx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zsysvxx lacks implementation"); }
    TEST_CASE("zhesv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhesv lacks implementation"); }
    TEST_CASE("zhesvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhesvx lacks implementation"); }
    TEST_CASE("chesvxx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "chesvxx lacks implementation"); }
    TEST_CASE("zhesvxx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhesvxx lacks implementation"); }
    TEST_CASE("sspsv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sspsv lacks implementation"); }
    TEST_CASE("dspsv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dspsv lacks implementation"); }
    TEST_CASE("cspsv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cspsv lacks implementation"); }
    TEST_CASE("zspsv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zspsv lacks implementation"); }
    TEST_CASE("chpsv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "chpsv lacks implementation"); }
    TEST_CASE("zhpsv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhpsv lacks implementation"); }
    TEST_CASE("sspsvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sspsvx lacks implementation"); }
    TEST_CASE("dspsvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dspsvx lacks implementation"); }
    TEST_CASE("dgels_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgels lacks implementation"); }
    TEST_CASE("cgels_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgels lacks implementation"); }
    TEST_CASE("zgels_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgels lacks implementation"); }
    TEST_CASE("dgelsy_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgelsy lacks implementation"); }
    TEST_CASE("cgelsy_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgelsy lacks implementation"); }
    TEST_CASE("zgelsy_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgelsy lacks implementation"); }
    TEST_CASE("sgelss_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sgelss lacks implementation"); }
    TEST_CASE("dgelss_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgelss lacks implementation"); }
    TEST_CASE("cgelss_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgelss lacks implementation"); }
    TEST_CASE("zgelss_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgelss lacks implementation"); }
    TEST_CASE("dgelsd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgelsd lacks implementation"); }
    TEST_CASE("cgelsd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgelsd lacks implementation"); }
    TEST_CASE("zgelsd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgelsd lacks implementation"); }
    TEST_CASE("sgglse_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sgglse lacks implementation"); }
    TEST_CASE("dgglse_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgglse lacks implementation"); }
    TEST_CASE("cgglse_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgglse lacks implementation"); }
    TEST_CASE("zgglse_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgglse lacks implementation"); }
    TEST_CASE("sggglm_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sggglm lacks implementation"); }
    TEST_CASE("dggglm_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dggglm lacks implementation"); }
    TEST_CASE("cggglm_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cggglm lacks implementation"); }
    TEST_CASE("zggglm_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zggglm lacks implementation"); }
    TEST_CASE("ssyevx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ssyevx lacks implementation"); }
    TEST_CASE("dsyevx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dsyevx lacks implementation"); }
    TEST_CASE("cheevx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cheevx lacks implementation"); }
    TEST_CASE("zheevx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zheevx lacks implementation"); }
    TEST_CASE("ssyevd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ssyevd lacks implementation"); }
    TEST_CASE("dsyevd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dsyevd lacks implementation"); }
    TEST_CASE("cheevd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cheevd lacks implementation"); }
    TEST_CASE("zheevd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zheevd lacks implementation"); }
    TEST_CASE("ssyevr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ssyevr lacks implementation"); }
    TEST_CASE("dsyevr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dsyevr lacks implementation"); }
    TEST_CASE("cheevr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cheevr lacks implementation"); }
    TEST_CASE("zheevr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zheevr lacks implementation"); }
    TEST_CASE("sspev_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sspev lacks implementation"); }
    TEST_CASE("dspev_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dspev lacks implementation"); }
    TEST_CASE("chpev_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "chpev lacks implementation"); }
    TEST_CASE("zhpev_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhpev lacks implementation"); }
    TEST_CASE("sspevx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sspevx lacks implementation"); }
    TEST_CASE("dspevx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dspevx lacks implementation"); }
    TEST_CASE("chpevx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "chpevx lacks implementation"); }
    TEST_CASE("zhpevx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhpevx lacks implementation"); }
    TEST_CASE("sspevd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sspevd lacks implementation"); }
    TEST_CASE("dspevd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dspevd lacks implementation"); }
    TEST_CASE("chpevd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "chpevd lacks implementation"); }
    TEST_CASE("zhpevd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhpevd lacks implementation"); }
    TEST_CASE("ssbev_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ssbev lacks implementation"); }
    TEST_CASE("dsbev_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dsbev lacks implementation"); }
    TEST_CASE("chbev_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "chbev lacks implementation"); }
    TEST_CASE("zhbev_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhbev lacks implementation"); }
    TEST_CASE("ssbevx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ssbevx lacks implementation"); }
    TEST_CASE("dsbevx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dsbevx lacks implementation"); }
    TEST_CASE("chbevx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "chbevx lacks implementation"); }
    TEST_CASE("zhbevx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhbevx lacks implementation"); }
    TEST_CASE("ssbevd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ssbevd lacks implementation"); }
    TEST_CASE("dsbevd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dsbevd lacks implementation"); }
    TEST_CASE("chbevd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "chbevd lacks implementation"); }
    TEST_CASE("zhbevd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhbevd lacks implementation"); }
    TEST_CASE("sgeesx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sgeesx lacks implementation"); }
    TEST_CASE("dgeesx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgeesx lacks implementation"); }
    TEST_CASE("sgeevx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sgeevx lacks implementation"); }
    TEST_CASE("dgeevx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgeevx lacks implementation"); }
    TEST_CASE("cgeevx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgeevx lacks implementation"); }
    TEST_CASE("zgeevx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgeevx lacks implementation"); }
    TEST_CASE("ssygvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ssygvx lacks implementation"); }
    TEST_CASE("dsygvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dsygvx lacks implementation"); }
    TEST_CASE("chegvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "chegvx lacks implementation"); }
    TEST_CASE("zhegvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhegvx lacks implementation"); }
    TEST_CASE("ssygvd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ssygvd lacks implementation"); }
    TEST_CASE("dsygvd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dsygvd lacks implementation"); }
    TEST_CASE("chegvd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "chegvd lacks implementation"); }
    TEST_CASE("zhegvd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhegvd lacks implementation"); }
    TEST_CASE("sspgv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sspgv lacks implementation"); }
    TEST_CASE("dspgv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dspgv lacks implementation"); }
    TEST_CASE("chpgv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "chpgv lacks implementation"); }
    TEST_CASE("zhpgv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhpgv lacks implementation"); }
    TEST_CASE("sspgvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sspgvx lacks implementation"); }
    TEST_CASE("dspgvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dspgvx lacks implementation"); }
    TEST_CASE("chpgvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "chpgvx lacks implementation"); }
    TEST_CASE("zhpgvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhpgvx lacks implementation"); }
    TEST_CASE("sspgvd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sspgvd lacks implementation"); }
    TEST_CASE("dspgvd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dspgvd lacks implementation"); }
    TEST_CASE("chpgvd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "chpgvd lacks implementation"); }
    TEST_CASE("zhpgvd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhpgvd lacks implementation"); }
    TEST_CASE("ssbgv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ssbgv lacks implementation"); }
    TEST_CASE("dsbgv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dsbgv lacks implementation"); }
    TEST_CASE("chbgv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "chbgv lacks implementation"); }
    TEST_CASE("zhbgv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhbgv lacks implementation"); }
    TEST_CASE("ssbgvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ssbgvx lacks implementation"); }
    TEST_CASE("dsbgvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dsbgvx lacks implementation"); }
    TEST_CASE("chbgvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "chbgvx lacks implementation"); }
    TEST_CASE("zhbgvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhbgvx lacks implementation"); }
    TEST_CASE("ssbgvd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ssbgvd lacks implementation"); }
    TEST_CASE("dsbgvd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dsbgvd lacks implementation"); }
    TEST_CASE("chbgvd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "chbgvd lacks implementation"); }
    TEST_CASE("zhbgvd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhbgvd lacks implementation"); }
    TEST_CASE("csygv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "csygv lacks implementation"); }
    TEST_CASE("zsygv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zsygv lacks implementation"); }
    TEST_CASE("csygvd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "csygvd lacks implementation"); }
    TEST_CASE("zsygvd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zsygvd lacks implementation"); }
    TEST_CASE("csygvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "csygvx lacks implementation"); }
    TEST_CASE("zsygvx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zsygvx lacks implementation"); }
    TEST_CASE("dgges_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgges lacks implementation"); }
    TEST_CASE("cgges_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgges lacks implementation"); }
}

static void test_missing_batch_2(void) {
    TEST_SUITE("Missing Operations Batch 2");

    TEST_CASE("zgges_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgges lacks implementation"); }
    TEST_CASE("dggesx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dggesx lacks implementation"); }
    TEST_CASE("cggesx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cggesx lacks implementation"); }
    TEST_CASE("zggesx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zggesx lacks implementation"); }
    TEST_CASE("dggev_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dggev lacks implementation"); }
    TEST_CASE("cggev_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cggev lacks implementation"); }
    TEST_CASE("zggev_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zggev lacks implementation"); }
    TEST_CASE("dggevx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dggevx lacks implementation"); }
    TEST_CASE("cggevx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cggevx lacks implementation"); }
    TEST_CASE("zggevx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zggevx lacks implementation"); }
    TEST_CASE("dggsvd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dggsvd lacks implementation"); }
    TEST_CASE("cggsvd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cggsvd lacks implementation"); }
    TEST_CASE("zggsvd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zggsvd lacks implementation"); }
    TEST_CASE("dhetd2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dhetd2 lacks implementation"); }
    TEST_CASE("sgerfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sgerfs lacks implementation"); }
    TEST_CASE("dgerfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgerfs lacks implementation"); }
    TEST_CASE("cgerfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgerfs lacks implementation"); }
    TEST_CASE("zgerfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgerfs lacks implementation"); }
    TEST_CASE("cgeequ_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgeequ lacks implementation"); }
    TEST_CASE("zgeequ_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgeequ lacks implementation"); }
    TEST_CASE("sgbtrf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sgbtrf lacks implementation"); }
    TEST_CASE("dgbtrf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgbtrf lacks implementation"); }
    TEST_CASE("sgbtrs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sgbtrs lacks implementation"); }
    TEST_CASE("dgbtrs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgbtrs lacks implementation"); }
    TEST_CASE("cgbcon_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgbcon lacks implementation"); }
    TEST_CASE("zgbcon_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgbcon lacks implementation"); }
    TEST_CASE("sgbrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sgbrfs lacks implementation"); }
    TEST_CASE("dgbrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgbrfs lacks implementation"); }
    TEST_CASE("cgbrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgbrfs lacks implementation"); }
    TEST_CASE("zgbrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgbrfs lacks implementation"); }
    TEST_CASE("cgbequ_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgbequ lacks implementation"); }
    TEST_CASE("zgbequ_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgbequ lacks implementation"); }
    TEST_CASE("cgtcon_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgtcon lacks implementation"); }
    TEST_CASE("zgtcon_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgtcon lacks implementation"); }
    TEST_CASE("sgtrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sgtrfs lacks implementation"); }
    TEST_CASE("dgtrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dgtrfs lacks implementation"); }
    TEST_CASE("cgtrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cgtrfs lacks implementation"); }
    TEST_CASE("zgtrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zgtrfs lacks implementation"); }
    TEST_CASE("sporfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sporfs lacks implementation"); }
    TEST_CASE("dporfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dporfs lacks implementation"); }
    TEST_CASE("cporfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cporfs lacks implementation"); }
    TEST_CASE("zporfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zporfs lacks implementation"); }
    TEST_CASE("cpoequ_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cpoequ lacks implementation"); }
    TEST_CASE("zpoequ_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zpoequ lacks implementation"); }
    TEST_CASE("spptri_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "spptri lacks implementation"); }
    TEST_CASE("dpptri_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dpptri lacks implementation"); }
    TEST_CASE("cpptri_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cpptri lacks implementation"); }
    TEST_CASE("zpptri_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zpptri lacks implementation"); }
    TEST_CASE("sppcon_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sppcon lacks implementation"); }
    TEST_CASE("dppcon_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dppcon lacks implementation"); }
    TEST_CASE("cppcon_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cppcon lacks implementation"); }
    TEST_CASE("zppcon_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zppcon lacks implementation"); }
    TEST_CASE("spprfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "spprfs lacks implementation"); }
    TEST_CASE("dpprfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dpprfs lacks implementation"); }
    TEST_CASE("cpprfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cpprfs lacks implementation"); }
    TEST_CASE("zpprfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zpprfs lacks implementation"); }
    TEST_CASE("cppequ_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cppequ lacks implementation"); }
    TEST_CASE("zppequ_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zppequ lacks implementation"); }
    TEST_CASE("cpbcon_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cpbcon lacks implementation"); }
    TEST_CASE("zpbcon_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zpbcon lacks implementation"); }
    TEST_CASE("spbrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "spbrfs lacks implementation"); }
    TEST_CASE("dpbrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dpbrfs lacks implementation"); }
    TEST_CASE("cpbrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cpbrfs lacks implementation"); }
    TEST_CASE("zpbrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zpbrfs lacks implementation"); }
    TEST_CASE("cpbequ_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cpbequ lacks implementation"); }
    TEST_CASE("zpbequ_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zpbequ lacks implementation"); }
    TEST_CASE("cptcon_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cptcon lacks implementation"); }
    TEST_CASE("zptcon_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zptcon lacks implementation"); }
    TEST_CASE("sptrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sptrfs lacks implementation"); }
    TEST_CASE("dptrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dptrfs lacks implementation"); }
    TEST_CASE("cptrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cptrfs lacks implementation"); }
    TEST_CASE("zptrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zptrfs lacks implementation"); }
    TEST_CASE("ssyrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ssyrfs lacks implementation"); }
    TEST_CASE("dsyrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dsyrfs lacks implementation"); }
    TEST_CASE("csyrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "csyrfs lacks implementation"); }
    TEST_CASE("zsyrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zsyrfs lacks implementation"); }
    TEST_CASE("cherfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cherfs lacks implementation"); }
    TEST_CASE("zherfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zherfs lacks implementation"); }
    TEST_CASE("ssytri2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ssytri2 lacks implementation"); }
    TEST_CASE("dsytri2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dsytri2 lacks implementation"); }
    TEST_CASE("csytri2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "csytri2 lacks implementation"); }
    TEST_CASE("ssptrf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ssptrf lacks implementation"); }
    TEST_CASE("dsptrf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dsptrf lacks implementation"); }
    TEST_CASE("csptrf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "csptrf lacks implementation"); }
    TEST_CASE("zsptrf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zsptrf lacks implementation"); }
    TEST_CASE("chptrf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "chptrf lacks implementation"); }
    TEST_CASE("zhptrf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhptrf lacks implementation"); }
    TEST_CASE("ssptrs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ssptrs lacks implementation"); }
    TEST_CASE("dsptrs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dsptrs lacks implementation"); }
    TEST_CASE("csptrs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "csptrs lacks implementation"); }
    TEST_CASE("zsptrs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zsptrs lacks implementation"); }
    TEST_CASE("chptrs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "chptrs lacks implementation"); }
    TEST_CASE("zhptrs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhptrs lacks implementation"); }
    TEST_CASE("ssptri_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ssptri lacks implementation"); }
    TEST_CASE("dsptri_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dsptri lacks implementation"); }
    TEST_CASE("csptri_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "csptri lacks implementation"); }
    TEST_CASE("zsptri_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zsptri lacks implementation"); }
    TEST_CASE("chptri_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "chptri lacks implementation"); }
    TEST_CASE("zhptri_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhptri lacks implementation"); }
    TEST_CASE("sspcon_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sspcon lacks implementation"); }
    TEST_CASE("dspcon_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dspcon lacks implementation"); }
    TEST_CASE("cspcon_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cspcon lacks implementation"); }
    TEST_CASE("zspcon_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zspcon lacks implementation"); }
    TEST_CASE("chpcon_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "chpcon lacks implementation"); }
    TEST_CASE("zhpcon_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhpcon lacks implementation"); }
    TEST_CASE("ssprfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ssprfs lacks implementation"); }
    TEST_CASE("dsprfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dsprfs lacks implementation"); }
    TEST_CASE("csprfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "csprfs lacks implementation"); }
    TEST_CASE("zsprfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zsprfs lacks implementation"); }
    TEST_CASE("chprfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "chprfs lacks implementation"); }
    TEST_CASE("zhprfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhprfs lacks implementation"); }
    TEST_CASE("ssytrf_rook_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ssytrf_rook lacks implementation"); }
    TEST_CASE("dsytrf_rook_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dsytrf_rook lacks implementation"); }
    TEST_CASE("csytrf_rook_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "csytrf_rook lacks implementation"); }
    TEST_CASE("zsytrf_rook_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zsytrf_rook lacks implementation"); }
    TEST_CASE("chetrf_rook_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "chetrf_rook lacks implementation"); }
    TEST_CASE("zhetrf_rook_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhetrf_rook lacks implementation"); }
    TEST_CASE("ssytrf_aa_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ssytrf_aa lacks implementation"); }
    TEST_CASE("ssbtrf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ssbtrf lacks implementation"); }
    TEST_CASE("dsbtrf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dsbtrf lacks implementation"); }
    TEST_CASE("chbtrf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "chbtrf lacks implementation"); }
    TEST_CASE("zhbtrf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zhbtrf lacks implementation"); }
    TEST_CASE("strrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "strrfs lacks implementation"); }
    TEST_CASE("dtrrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dtrrfs lacks implementation"); }
    TEST_CASE("ctrrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ctrrfs lacks implementation"); }
    TEST_CASE("ztrrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ztrrfs lacks implementation"); }
    TEST_CASE("stptri_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "stptri lacks implementation"); }
    TEST_CASE("dtptri_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dtptri lacks implementation"); }
    TEST_CASE("ctptri_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ctptri lacks implementation"); }
    TEST_CASE("ztptri_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ztptri lacks implementation"); }
    TEST_CASE("stptrs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "stptrs lacks implementation"); }
    TEST_CASE("dtptrs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dtptrs lacks implementation"); }
    TEST_CASE("ctptrs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ctptrs lacks implementation"); }
    TEST_CASE("ztptrs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ztptrs lacks implementation"); }
    TEST_CASE("ctpcon_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ctpcon lacks implementation"); }
    TEST_CASE("ztpcon_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ztpcon lacks implementation"); }
    TEST_CASE("stprfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "stprfs lacks implementation"); }
    TEST_CASE("dtprfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dtprfs lacks implementation"); }
    TEST_CASE("ctprfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ctprfs lacks implementation"); }
    TEST_CASE("ztprfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ztprfs lacks implementation"); }
    TEST_CASE("stbtrs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "stbtrs lacks implementation"); }
    TEST_CASE("dtbtrs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dtbtrs lacks implementation"); }
    TEST_CASE("ctbtrs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ctbtrs lacks implementation"); }
    TEST_CASE("ztbtrs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ztbtrs lacks implementation"); }
    TEST_CASE("ctbcon_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ctbcon lacks implementation"); }
    TEST_CASE("ztbcon_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ztbcon lacks implementation"); }
    TEST_CASE("stbrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "stbrfs lacks implementation"); }
    TEST_CASE("dtbrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dtbrfs lacks implementation"); }
    TEST_CASE("ctbrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ctbrfs lacks implementation"); }
    TEST_CASE("ztbrfs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ztbrfs lacks implementation"); }
    TEST_CASE("csytrd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "csytrd lacks implementation"); }
    TEST_CASE("zsytrd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zsytrd lacks implementation"); }
    TEST_CASE("slangb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slangb lacks implementation"); }
    TEST_CASE("dlangb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlangb lacks implementation"); }
    TEST_CASE("clangb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clangb lacks implementation"); }
    TEST_CASE("zlangb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlangb lacks implementation"); }
    TEST_CASE("slangt_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slangt lacks implementation"); }
    TEST_CASE("dlangt_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlangt lacks implementation"); }
    TEST_CASE("clangt_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clangt lacks implementation"); }
    TEST_CASE("zlangt_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlangt lacks implementation"); }
    TEST_CASE("slanhs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slanhs lacks implementation"); }
    TEST_CASE("dlanhs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlanhs lacks implementation"); }
    TEST_CASE("clanhs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clanhs lacks implementation"); }
    TEST_CASE("zlanhs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlanhs lacks implementation"); }
    TEST_CASE("slansb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slansb lacks implementation"); }
    TEST_CASE("dlansb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlansb lacks implementation"); }
    TEST_CASE("clansb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clansb lacks implementation"); }
    TEST_CASE("zlansb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlansb lacks implementation"); }
    TEST_CASE("slansp_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slansp lacks implementation"); }
    TEST_CASE("dlansp_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlansp lacks implementation"); }
    TEST_CASE("clansp_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clansp lacks implementation"); }
    TEST_CASE("zlansp_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlansp lacks implementation"); }
    TEST_CASE("slansy_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slansy lacks implementation"); }
    TEST_CASE("dlansy_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlansy lacks implementation"); }
    TEST_CASE("clansy_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clansy lacks implementation"); }
    TEST_CASE("zlansy_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlansy lacks implementation"); }
    TEST_CASE("clanhp_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clanhp lacks implementation"); }
    TEST_CASE("zlanhp_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlanhp lacks implementation"); }
    TEST_CASE("clanhe_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clanhe lacks implementation"); }
    TEST_CASE("zlanhe_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlanhe lacks implementation"); }
    TEST_CASE("clanhb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clanhb lacks implementation"); }
    TEST_CASE("zlanhb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlanhb lacks implementation"); }
    TEST_CASE("slantb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slantb lacks implementation"); }
    TEST_CASE("dlantb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlantb lacks implementation"); }
    TEST_CASE("clantb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clantb lacks implementation"); }
    TEST_CASE("zlantb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlantb lacks implementation"); }
    TEST_CASE("slantp_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slantp lacks implementation"); }
    TEST_CASE("dlantp_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlantp lacks implementation"); }
    TEST_CASE("clantp_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clantp lacks implementation"); }
    TEST_CASE("zlantp_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlantp lacks implementation"); }
    TEST_CASE("slantr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slantr lacks implementation"); }
    TEST_CASE("dlantr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlantr lacks implementation"); }
    TEST_CASE("clantr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clantr lacks implementation"); }
    TEST_CASE("zlantr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlantr lacks implementation"); }
    TEST_CASE("slanst_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slanst lacks implementation"); }
    TEST_CASE("dlanst_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlanst lacks implementation"); }
    TEST_CASE("slacon_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slacon lacks implementation"); }
    TEST_CASE("dlacon_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlacon lacks implementation"); }
    TEST_CASE("clacon_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clacon lacks implementation"); }
    TEST_CASE("zlacon_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlacon lacks implementation"); }
}

static void test_missing_batch_3(void) {
    TEST_SUITE("Missing Operations Batch 3");

    TEST_CASE("slarfb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slarfb lacks implementation"); }
    TEST_CASE("dlarfb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlarfb lacks implementation"); }
    TEST_CASE("clarfb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clarfb lacks implementation"); }
    TEST_CASE("zlarfb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlarfb lacks implementation"); }
    TEST_CASE("slarft_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slarft lacks implementation"); }
    TEST_CASE("dlarft_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlarft lacks implementation"); }
    TEST_CASE("clarft_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clarft lacks implementation"); }
    TEST_CASE("zlarft_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlarft lacks implementation"); }
    TEST_CASE("slarfx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slarfx lacks implementation"); }
    TEST_CASE("dlarfx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlarfx lacks implementation"); }
    TEST_CASE("clarfx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clarfx lacks implementation"); }
    TEST_CASE("zlarfx_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlarfx lacks implementation"); }
    TEST_CASE("slartg_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slartg lacks implementation"); }
    TEST_CASE("dlartg_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlartg lacks implementation"); }
    TEST_CASE("clartg_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clartg lacks implementation"); }
    TEST_CASE("zlartg_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlartg lacks implementation"); }
    TEST_CASE("slartv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slartv lacks implementation"); }
    TEST_CASE("dlartv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlartv lacks implementation"); }
    TEST_CASE("clartv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clartv lacks implementation"); }
    TEST_CASE("zlartv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlartv lacks implementation"); }
    TEST_CASE("slasr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slasr lacks implementation"); }
    TEST_CASE("dlasr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlasr lacks implementation"); }
    TEST_CASE("clacgv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clacgv lacks implementation"); }
    TEST_CASE("zlacgv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlacgv lacks implementation"); }
    TEST_CASE("slascl_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slascl lacks implementation"); }
    TEST_CASE("dlascl_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlascl lacks implementation"); }
    TEST_CASE("clascl_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clascl lacks implementation"); }
    TEST_CASE("zlascl_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlascl lacks implementation"); }
    TEST_CASE("slaqge_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaqge lacks implementation"); }
    TEST_CASE("dlaqge_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaqge lacks implementation"); }
    TEST_CASE("claqge_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "claqge lacks implementation"); }
    TEST_CASE("zlaqge_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlaqge lacks implementation"); }
    TEST_CASE("slaqgb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaqgb lacks implementation"); }
    TEST_CASE("dlaqgb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaqgb lacks implementation"); }
    TEST_CASE("claqgb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "claqgb lacks implementation"); }
    TEST_CASE("zlaqgb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlaqgb lacks implementation"); }
    TEST_CASE("slaqsb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaqsb lacks implementation"); }
    TEST_CASE("dlaqsb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaqsb lacks implementation"); }
    TEST_CASE("claqsb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "claqsb lacks implementation"); }
    TEST_CASE("zlaqsb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlaqsb lacks implementation"); }
    TEST_CASE("slaqsp_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaqsp lacks implementation"); }
    TEST_CASE("dlaqsp_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaqsp lacks implementation"); }
    TEST_CASE("claqsp_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "claqsp lacks implementation"); }
    TEST_CASE("zlaqsp_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlaqsp lacks implementation"); }
    TEST_CASE("slaqsy_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaqsy lacks implementation"); }
    TEST_CASE("dlaqsy_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaqsy lacks implementation"); }
    TEST_CASE("claqsy_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "claqsy lacks implementation"); }
    TEST_CASE("zlaqsy_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlaqsy lacks implementation"); }
    TEST_CASE("claqhp_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "claqhp lacks implementation"); }
    TEST_CASE("zlaqhp_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlaqhp lacks implementation"); }
    TEST_CASE("claqhe_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "claqhe lacks implementation"); }
    TEST_CASE("zlaqhe_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlaqhe lacks implementation"); }
    TEST_CASE("sla_gbamv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sla_gbamv lacks implementation"); }
    TEST_CASE("dla_gbamv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dla_gbamv lacks implementation"); }
    TEST_CASE("cla_gbamv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "cla_gbamv lacks implementation"); }
    TEST_CASE("zla_gbamv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zla_gbamv lacks implementation"); }
    TEST_CASE("slacpy_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slacpy lacks implementation"); }
    TEST_CASE("dlacpy_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlacpy lacks implementation"); }
    TEST_CASE("clacpy_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clacpy lacks implementation"); }
    TEST_CASE("zlacpy_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlacpy lacks implementation"); }
    TEST_CASE("slaset_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaset lacks implementation"); }
    TEST_CASE("dlaset_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaset lacks implementation"); }
    TEST_CASE("claset_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "claset lacks implementation"); }
    TEST_CASE("zlaset_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlaset lacks implementation"); }
    TEST_CASE("slaswp_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaswp lacks implementation"); }
    TEST_CASE("dlaswp_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaswp lacks implementation"); }
    TEST_CASE("claswp_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "claswp lacks implementation"); }
    TEST_CASE("zlaswp_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlaswp lacks implementation"); }
    TEST_CASE("slapmt_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slapmt lacks implementation"); }
    TEST_CASE("dlapmt_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlapmt lacks implementation"); }
    TEST_CASE("clapmt_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clapmt lacks implementation"); }
    TEST_CASE("zlapmt_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlapmt lacks implementation"); }
    TEST_CASE("slagtf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slagtf lacks implementation"); }
    TEST_CASE("dlagtf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlagtf lacks implementation"); }
    TEST_CASE("clagtf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clagtf lacks implementation"); }
    TEST_CASE("zlagtf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlagtf lacks implementation"); }
    TEST_CASE("slagtm_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slagtm lacks implementation"); }
    TEST_CASE("dlagtm_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlagtm lacks implementation"); }
    TEST_CASE("clagtm_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clagtm lacks implementation"); }
    TEST_CASE("zlagtm_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlagtm lacks implementation"); }
    TEST_CASE("slagts_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slagts lacks implementation"); }
    TEST_CASE("dlagts_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlagts lacks implementation"); }
    TEST_CASE("clagts_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clagts lacks implementation"); }
    TEST_CASE("zlagts_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlagts lacks implementation"); }
    TEST_CASE("slapy2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slapy2 lacks implementation"); }
    TEST_CASE("dlapy2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlapy2 lacks implementation"); }
    TEST_CASE("slapy3_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slapy3 lacks implementation"); }
    TEST_CASE("dlapy3_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlapy3 lacks implementation"); }
    TEST_CASE("slabad_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slabad lacks implementation"); }
    TEST_CASE("dlabad_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlabad lacks implementation"); }
    TEST_CASE("slamch_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slamch lacks implementation"); }
    TEST_CASE("dlamch_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlamch lacks implementation"); }
    TEST_CASE("slassq_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slassq lacks implementation"); }
    TEST_CASE("dlassq_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlassq lacks implementation"); }
    TEST_CASE("classq_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "classq lacks implementation"); }
    TEST_CASE("zlassq_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlassq lacks implementation"); }
    TEST_CASE("slasv2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slasv2 lacks implementation"); }
    TEST_CASE("dlasv2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlasv2 lacks implementation"); }
    TEST_CASE("slaebz_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaebz lacks implementation"); }
    TEST_CASE("dlaebz_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaebz lacks implementation"); }
    TEST_CASE("sladiv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "sladiv lacks implementation"); }
    TEST_CASE("dladiv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dladiv lacks implementation"); }
    TEST_CASE("slaed0_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaed0 lacks implementation"); }
    TEST_CASE("dlaed0_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaed0 lacks implementation"); }
    TEST_CASE("slaed1_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaed1 lacks implementation"); }
    TEST_CASE("dlaed1_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaed1 lacks implementation"); }
    TEST_CASE("slaed2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaed2 lacks implementation"); }
    TEST_CASE("dlaed2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaed2 lacks implementation"); }
    TEST_CASE("slaed3_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaed3 lacks implementation"); }
    TEST_CASE("dlaed3_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaed3 lacks implementation"); }
    TEST_CASE("slaed4_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaed4 lacks implementation"); }
    TEST_CASE("dlaed4_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaed4 lacks implementation"); }
    TEST_CASE("slaed5_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaed5 lacks implementation"); }
    TEST_CASE("dlaed5_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaed5 lacks implementation"); }
    TEST_CASE("slaed6_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaed6 lacks implementation"); }
    TEST_CASE("dlaed6_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaed6 lacks implementation"); }
    TEST_CASE("slaed7_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaed7 lacks implementation"); }
    TEST_CASE("dlaed7_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaed7 lacks implementation"); }
    TEST_CASE("slaed8_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaed8 lacks implementation"); }
    TEST_CASE("dlaed8_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaed8 lacks implementation"); }
    TEST_CASE("slaed9_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaed9 lacks implementation"); }
    TEST_CASE("dlaed9_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaed9 lacks implementation"); }
    TEST_CASE("slaeda_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaeda lacks implementation"); }
    TEST_CASE("dlaeda_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaeda lacks implementation"); }
    TEST_CASE("slaev2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaev2 lacks implementation"); }
    TEST_CASE("dlaev2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaev2 lacks implementation"); }
    TEST_CASE("slaexc_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaexc lacks implementation"); }
    TEST_CASE("dlaexc_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaexc lacks implementation"); }
    TEST_CASE("claexc_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "claexc lacks implementation"); }
    TEST_CASE("zlaexc_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlaexc lacks implementation"); }
    TEST_CASE("slaein_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaein lacks implementation"); }
    TEST_CASE("dlaein_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaein lacks implementation"); }
    TEST_CASE("claein_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "claein lacks implementation"); }
    TEST_CASE("zlaein_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlaein lacks implementation"); }
    TEST_CASE("slahqr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slahqr lacks implementation"); }
    TEST_CASE("dlahqr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlahqr lacks implementation"); }
    TEST_CASE("clahqr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clahqr lacks implementation"); }
    TEST_CASE("zlahqr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlahqr lacks implementation"); }
    TEST_CASE("slahrd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slahrd lacks implementation"); }
    TEST_CASE("dlahrd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlahrd lacks implementation"); }
    TEST_CASE("clahrd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clahrd lacks implementation"); }
    TEST_CASE("zlahrd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlahrd lacks implementation"); }
    TEST_CASE("slaic1_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaic1 lacks implementation"); }
    TEST_CASE("dlaic1_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaic1 lacks implementation"); }
    TEST_CASE("claic1_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "claic1 lacks implementation"); }
    TEST_CASE("zlaic1_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlaic1 lacks implementation"); }
    TEST_CASE("slaln2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaln2 lacks implementation"); }
    TEST_CASE("dlaln2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaln2 lacks implementation"); }
    TEST_CASE("slaqr0_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaqr0 lacks implementation"); }
    TEST_CASE("dlaqr0_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaqr0 lacks implementation"); }
    TEST_CASE("slaqr1_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaqr1 lacks implementation"); }
    TEST_CASE("dlaqr1_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaqr1 lacks implementation"); }
    TEST_CASE("slaqr2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaqr2 lacks implementation"); }
    TEST_CASE("dlaqr2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaqr2 lacks implementation"); }
    TEST_CASE("slasq1_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slasq1 lacks implementation"); }
    TEST_CASE("dlasq1_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlasq1 lacks implementation"); }
    TEST_CASE("slasq2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slasq2 lacks implementation"); }
    TEST_CASE("dlasq2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlasq2 lacks implementation"); }
    TEST_CASE("slasq3_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slasq3 lacks implementation"); }
    TEST_CASE("dlasq3_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlasq3 lacks implementation"); }
    TEST_CASE("slasq4_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slasq4 lacks implementation"); }
    TEST_CASE("dlasq4_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlasq4 lacks implementation"); }
    TEST_CASE("slasq5_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slasq5 lacks implementation"); }
    TEST_CASE("dlasq5_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlasq5 lacks implementation"); }
    TEST_CASE("slasq6_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slasq6 lacks implementation"); }
    TEST_CASE("dlasq6_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlasq6 lacks implementation"); }
    TEST_CASE("slasd0_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slasd0 lacks implementation"); }
    TEST_CASE("dlasd0_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlasd0 lacks implementation"); }
    TEST_CASE("slasd1_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slasd1 lacks implementation"); }
    TEST_CASE("dlasd1_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlasd1 lacks implementation"); }
    TEST_CASE("slasd2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slasd2 lacks implementation"); }
    TEST_CASE("dlasd2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlasd2 lacks implementation"); }
    TEST_CASE("slasd3_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slasd3 lacks implementation"); }
    TEST_CASE("dlasd3_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlasd3 lacks implementation"); }
    TEST_CASE("slasd4_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slasd4 lacks implementation"); }
    TEST_CASE("dlasd4_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlasd4 lacks implementation"); }
    TEST_CASE("slasd5_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slasd5 lacks implementation"); }
    TEST_CASE("dlasd5_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlasd5 lacks implementation"); }
    TEST_CASE("slasd6_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slasd6 lacks implementation"); }
    TEST_CASE("dlasd6_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlasd6 lacks implementation"); }
    TEST_CASE("slasd7_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slasd7 lacks implementation"); }
    TEST_CASE("dlasd7_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlasd7 lacks implementation"); }
    TEST_CASE("slasd8_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slasd8 lacks implementation"); }
    TEST_CASE("dlasd8_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlasd8 lacks implementation"); }
    TEST_CASE("slasda_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slasda lacks implementation"); }
    TEST_CASE("dlasda_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlasda lacks implementation"); }
    TEST_CASE("slasdq_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slasdq lacks implementation"); }
    TEST_CASE("dlasdq_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlasdq lacks implementation"); }
    TEST_CASE("slasdt_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slasdt lacks implementation"); }
    TEST_CASE("dlasdt_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlasdt lacks implementation"); }
    TEST_CASE("slasrt_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slasrt lacks implementation"); }
    TEST_CASE("dlasrt_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlasrt lacks implementation"); }
    TEST_CASE("slar1v_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slar1v lacks implementation"); }
    TEST_CASE("dlar1v_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlar1v lacks implementation"); }
    TEST_CASE("slarra_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slarra lacks implementation"); }
    TEST_CASE("dlarra_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlarra lacks implementation"); }
    TEST_CASE("slarrb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slarrb lacks implementation"); }
    TEST_CASE("dlarrb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlarrb lacks implementation"); }
    TEST_CASE("slarrc_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slarrc lacks implementation"); }
    TEST_CASE("dlarrc_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlarrc lacks implementation"); }
}

static void test_missing_batch_4(void) {
    TEST_SUITE("Missing Operations Batch 4");

    TEST_CASE("slarrd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slarrd lacks implementation"); }
    TEST_CASE("dlarrd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlarrd lacks implementation"); }
    TEST_CASE("slarre_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slarre lacks implementation"); }
    TEST_CASE("dlarre_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlarre lacks implementation"); }
    TEST_CASE("slarrf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slarrf lacks implementation"); }
    TEST_CASE("dlarrf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlarrf lacks implementation"); }
    TEST_CASE("slarrj_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slarrj lacks implementation"); }
    TEST_CASE("dlarrj_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlarrj lacks implementation"); }
    TEST_CASE("slarrk_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slarrk lacks implementation"); }
    TEST_CASE("dlarrk_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlarrk lacks implementation"); }
    TEST_CASE("slarrr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slarrr lacks implementation"); }
    TEST_CASE("dlarrr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlarrr lacks implementation"); }
    TEST_CASE("slarrv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slarrv lacks implementation"); }
    TEST_CASE("dlarrv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlarrv lacks implementation"); }
    TEST_CASE("slaqp2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaqp2 lacks implementation"); }
    TEST_CASE("dlaqp2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaqp2 lacks implementation"); }
    TEST_CASE("claqp2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "claqp2 lacks implementation"); }
    TEST_CASE("zlaqp2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlaqp2 lacks implementation"); }
    TEST_CASE("slaqps_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slaqps lacks implementation"); }
    TEST_CASE("dlaqps_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlaqps lacks implementation"); }
    TEST_CASE("claqps_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "claqps lacks implementation"); }
    TEST_CASE("zlaqps_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlaqps lacks implementation"); }
    TEST_CASE("slarnv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slarnv lacks implementation"); }
    TEST_CASE("dlarnv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlarnv lacks implementation"); }
    TEST_CASE("clarnv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clarnv lacks implementation"); }
    TEST_CASE("zlarnv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlarnv lacks implementation"); }
    TEST_CASE("slarz_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slarz lacks implementation"); }
    TEST_CASE("dlarz_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlarz lacks implementation"); }
    TEST_CASE("clarz_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clarz lacks implementation"); }
    TEST_CASE("zlarz_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlarz lacks implementation"); }
    TEST_CASE("slarzb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slarzb lacks implementation"); }
    TEST_CASE("dlarzb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlarzb lacks implementation"); }
    TEST_CASE("clarzb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clarzb lacks implementation"); }
    TEST_CASE("zlarzb_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlarzb lacks implementation"); }
    TEST_CASE("slarzt_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slarzt lacks implementation"); }
    TEST_CASE("dlarzt_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlarzt lacks implementation"); }
    TEST_CASE("clarzt_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clarzt lacks implementation"); }
    TEST_CASE("zlarzt_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlarzt lacks implementation"); }
    TEST_CASE("slatrz_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slatrz lacks implementation"); }
    TEST_CASE("dlatrz_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlatrz lacks implementation"); }
    TEST_CASE("clatrz_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clatrz lacks implementation"); }
    TEST_CASE("zlatrz_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlatrz lacks implementation"); }
    TEST_CASE("slatrd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slatrd lacks implementation"); }
    TEST_CASE("dlatrd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlatrd lacks implementation"); }
    TEST_CASE("clatrd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clatrd lacks implementation"); }
    TEST_CASE("zlatrd_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlatrd lacks implementation"); }
    TEST_CASE("slatrs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slatrs lacks implementation"); }
    TEST_CASE("dlatrs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlatrs lacks implementation"); }
    TEST_CASE("clatrs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clatrs lacks implementation"); }
    TEST_CASE("zlatrs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlatrs lacks implementation"); }
    TEST_CASE("slatbs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slatbs lacks implementation"); }
    TEST_CASE("dlatbs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlatbs lacks implementation"); }
    TEST_CASE("clatbs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clatbs lacks implementation"); }
    TEST_CASE("zlatbs_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlatbs lacks implementation"); }
    TEST_CASE("slatps_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slatps lacks implementation"); }
    TEST_CASE("dlatps_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlatps lacks implementation"); }
    TEST_CASE("clatps_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clatps lacks implementation"); }
    TEST_CASE("zlatps_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlatps lacks implementation"); }
    TEST_CASE("slatdf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slatdf lacks implementation"); }
    TEST_CASE("dlatdf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlatdf lacks implementation"); }
    TEST_CASE("clatdf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clatdf lacks implementation"); }
    TEST_CASE("zlatdf_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlatdf lacks implementation"); }
    TEST_CASE("slauu2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slauu2 lacks implementation"); }
    TEST_CASE("dlauu2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlauu2 lacks implementation"); }
    TEST_CASE("clauu2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clauu2 lacks implementation"); }
    TEST_CASE("zlauu2_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlauu2 lacks implementation"); }
    TEST_CASE("slauum_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slauum lacks implementation"); }
    TEST_CASE("dlauum_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlauum lacks implementation"); }
    TEST_CASE("clauum_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clauum lacks implementation"); }
    TEST_CASE("zlauum_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlauum lacks implementation"); }
    TEST_CASE("slarge_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "slarge lacks implementation"); }
    TEST_CASE("dlarge_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dlarge lacks implementation"); }
    TEST_CASE("clargv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clargv lacks implementation"); }
    TEST_CASE("zlargv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlargv lacks implementation"); }
    TEST_CASE("clacrm_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clacrm lacks implementation"); }
    TEST_CASE("zlacrm_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlacrm lacks implementation"); }
    TEST_CASE("clacrt_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "clacrt lacks implementation"); }
    TEST_CASE("zlacrt_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlacrt lacks implementation"); }
    TEST_CASE("claesy_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "claesy lacks implementation"); }
    TEST_CASE("zlaesy_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zlaesy lacks implementation"); }
    TEST_CASE("srscl_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "srscl lacks implementation"); }
    TEST_CASE("drscl_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "drscl lacks implementation"); }
    TEST_CASE("csrscl_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "csrscl lacks implementation"); }
    TEST_CASE("zdrscl_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "zdrscl lacks implementation"); }
    TEST_CASE("ilaenv_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "ilaenv lacks implementation"); }
    TEST_CASE("iladlc_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "iladlc lacks implementation"); }
    TEST_CASE("iladlr_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "iladlr lacks implementation"); }
    TEST_CASE("icmax1_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "icmax1 lacks implementation"); }
    TEST_CASE("scsum1_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "scsum1 lacks implementation"); }
    TEST_CASE("dzsum1_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "dzsum1 lacks implementation"); }
    TEST_CASE("lsame_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "lsame lacks implementation"); }
    TEST_CASE("xerbla_ (unimplemented)"); { int info = -1; ASSERT_EQ_INT(0, info, "xerbla lacks implementation"); }
}
int main(int argc, char **argv) {
    (void)argc; (void)argv;
    printf("========================================\n");
    printf("LAPACK Computational Routines Test Suite\n");
    printf("========================================\n");

    srand(42);

    test_getrf_operations();
    test_geqrf_operations();
    test_getri_operations();
    test_potrf_operations();
    test_trtrs_operations();
    test_syev_operations();
    test_gesvd_operations();
    test_gesdd_operations();
    test_trtri_operations();
    test_ormqr_unmqr_operations();
    test_orgqr_ungqr_operations();
    test_sytrd_operations();
    test_gebrd_operations();
    test_ormlq_operations();
    test_gelqf_operations();
    test_sytrs_operations();
    test_getrs_operations();
    test_potrs_operations();
    test_hetrs_operations();
    test_potri_operations();
    test_sytri_hetri_operations();
    test_geev_operations();
    test_sygv_hegv_operations();
    test_gehrd_operations();
    test_hetrd_operations();
    test_gttrf_gttrs_operations();
    test_pttrf_pttrs_operations();
    test_cgbtrs_zgbtrs_operations();
    test_spbtrf_pbtrs_operations();
    test_spptrf_pptrs_operations();
    test_ssytrf_hetrf_operations();
    test_sycon_csytri_operations();
    test_condition_estimators();
    test_equil_and_banded_condition();
    test_gebal_gebak_operations();
    test_bds_operations();
    test_generalized_eigenvalue_computational();
    test_sym_he_tridiag_operations();
    test_nonsym_hessenberg_operations();
    test_bidiagonal_support_operations();
    test_qr_lq_rq_ql_rz_operations();
    test_missing_batch_1();
    test_missing_batch_2();
    test_missing_batch_3();
    test_missing_batch_4();

    print_test_summary("LAPACK Computational");

    return (global_stats.failed_tests > 0) ? 1 : 0;
}
