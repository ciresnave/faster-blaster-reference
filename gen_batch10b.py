#!/usr/bin/env python3
"""Batch 10b: Sym/Herm solve/factor + complex-sym variants (24 functions)"""
import os
BASE = os.path.dirname(os.path.abspath(__file__))
SRC  = os.path.join(BASE, "src", "scalapack", "scalapack_reference.c")
HDR  = os.path.join(BASE, "include", "scalapack_reference.h")

EXTERNS = r"""
/* Sym/Herm solve/factor + complex-sym variants (Batch 10b) */
extern void ssysv_(const char *uplo, int *n, int *nrhs,
                   float *a, int *lda, int *ipiv, float *b, int *ldb,
                   float *work, int *lwork, int *info);
extern void dsysv_(const char *uplo, int *n, int *nrhs,
                   double *a, int *lda, int *ipiv, double *b, int *ldb,
                   double *work, int *lwork, int *info);
extern void chesv_(const char *uplo, int *n, int *nrhs,
                   float _Complex *a, int *lda, int *ipiv, float _Complex *b, int *ldb,
                   float _Complex *work, int *lwork, int *info);
extern void zhesv_(const char *uplo, int *n, int *nrhs,
                   double _Complex *a, int *lda, int *ipiv, double _Complex *b, int *ldb,
                   double _Complex *work, int *lwork, int *info);
extern void csysv_(const char *uplo, int *n, int *nrhs,
                   float _Complex *a, int *lda, int *ipiv, float _Complex *b, int *ldb,
                   float _Complex *work, int *lwork, int *info);
extern void zsysv_(const char *uplo, int *n, int *nrhs,
                   double _Complex *a, int *lda, int *ipiv, double _Complex *b, int *ldb,
                   double _Complex *work, int *lwork, int *info);
extern void ssytrf_(const char *uplo, int *n, float *a, int *lda,
                    int *ipiv, float *work, int *lwork, int *info);
extern void dsytrf_(const char *uplo, int *n, double *a, int *lda,
                    int *ipiv, double *work, int *lwork, int *info);
extern void chetrf_(const char *uplo, int *n, float _Complex *a, int *lda,
                    int *ipiv, float _Complex *work, int *lwork, int *info);
extern void zhetrf_(const char *uplo, int *n, double _Complex *a, int *lda,
                    int *ipiv, double _Complex *work, int *lwork, int *info);
extern void csytrf_(const char *uplo, int *n, float _Complex *a, int *lda,
                    int *ipiv, float _Complex *work, int *lwork, int *info);
extern void zsytrf_(const char *uplo, int *n, double _Complex *a, int *lda,
                    int *ipiv, double _Complex *work, int *lwork, int *info);
extern void ssytrs_(const char *uplo, int *n, int *nrhs,
                    const float *a, int *lda, const int *ipiv, float *b, int *ldb, int *info);
extern void dsytrs_(const char *uplo, int *n, int *nrhs,
                    const double *a, int *lda, const int *ipiv, double *b, int *ldb, int *info);
extern void chetrs_(const char *uplo, int *n, int *nrhs,
                    const float _Complex *a, int *lda, const int *ipiv,
                    float _Complex *b, int *ldb, int *info);
extern void zhetrs_(const char *uplo, int *n, int *nrhs,
                    const double _Complex *a, int *lda, const int *ipiv,
                    double _Complex *b, int *ldb, int *info);
extern void csytrs_(const char *uplo, int *n, int *nrhs,
                    const float _Complex *a, int *lda, const int *ipiv,
                    float _Complex *b, int *ldb, int *info);
extern void zsytrs_(const char *uplo, int *n, int *nrhs,
                    const double _Complex *a, int *lda, const int *ipiv,
                    double _Complex *b, int *ldb, int *info);
extern void chetrd_(const char *uplo, int *n, float _Complex *a, int *lda,
                    float *d, float *e, float _Complex *tau,
                    float _Complex *work, int *lwork, int *info);
extern void zhetrd_(const char *uplo, int *n, double _Complex *a, int *lda,
                    double *d, double *e, double _Complex *tau,
                    double _Complex *work, int *lwork, int *info);
"""

IMPLS = r"""
/* ========================================================================
 * Batch 10b: Sym/Herm solve/factor + complex-sym variants
 * ======================================================================== */

/* pssysv — symmetric indefinite linear system solve */
void pssysv_(const char *uplo, int *n, int *nrhs,
             float *a, int *ia, int *ja, int *desca,
             int *ipiv, float *b, int *ib, int *jb, int *descb,
             float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    ssysv_(uplo, n, nrhs, a, &lda, ipiv, b, &ldb, work, lwork, info);
}
void pssysv(const char *uplo, int *n, int *nrhs,
            float *a, int *ia, int *ja, int *desca,
            int *ipiv, float *b, int *ib, int *jb, int *descb,
            float *work, int *lwork, int *info) {
    pssysv_(uplo, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, work, lwork, info);
}

void pdsysv_(const char *uplo, int *n, int *nrhs,
             double *a, int *ia, int *ja, int *desca,
             int *ipiv, double *b, int *ib, int *jb, int *descb,
             double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    dsysv_(uplo, n, nrhs, a, &lda, ipiv, b, &ldb, work, lwork, info);
}
void pdsysv(const char *uplo, int *n, int *nrhs,
            double *a, int *ia, int *ja, int *desca,
            int *ipiv, double *b, int *ib, int *jb, int *descb,
            double *work, int *lwork, int *info) {
    pdsysv_(uplo, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, work, lwork, info);
}

void pchesv_(const char *uplo, int *n, int *nrhs,
             float _Complex *a, int *ia, int *ja, int *desca,
             int *ipiv, float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    chesv_(uplo, n, nrhs, a, &lda, ipiv, b, &ldb, work, lwork, info);
}
void pchesv(const char *uplo, int *n, int *nrhs,
            float _Complex *a, int *ia, int *ja, int *desca,
            int *ipiv, float _Complex *b, int *ib, int *jb, int *descb,
            float _Complex *work, int *lwork, int *info) {
    pchesv_(uplo, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, work, lwork, info);
}

void pzhesv_(const char *uplo, int *n, int *nrhs,
             double _Complex *a, int *ia, int *ja, int *desca,
             int *ipiv, double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    zhesv_(uplo, n, nrhs, a, &lda, ipiv, b, &ldb, work, lwork, info);
}
void pzhesv(const char *uplo, int *n, int *nrhs,
            double _Complex *a, int *ia, int *ja, int *desca,
            int *ipiv, double _Complex *b, int *ib, int *jb, int *descb,
            double _Complex *work, int *lwork, int *info) {
    pzhesv_(uplo, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, work, lwork, info);
}

/* pcsysv / pzsysv — complex symmetric (not Hermitian) solve */
void pcsysv_(const char *uplo, int *n, int *nrhs,
             float _Complex *a, int *ia, int *ja, int *desca,
             int *ipiv, float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    csysv_(uplo, n, nrhs, a, &lda, ipiv, b, &ldb, work, lwork, info);
}
void pcsysv(const char *uplo, int *n, int *nrhs,
            float _Complex *a, int *ia, int *ja, int *desca,
            int *ipiv, float _Complex *b, int *ib, int *jb, int *descb,
            float _Complex *work, int *lwork, int *info) {
    pcsysv_(uplo, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, work, lwork, info);
}

void pzsysv_(const char *uplo, int *n, int *nrhs,
             double _Complex *a, int *ia, int *ja, int *desca,
             int *ipiv, double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    zsysv_(uplo, n, nrhs, a, &lda, ipiv, b, &ldb, work, lwork, info);
}
void pzsysv(const char *uplo, int *n, int *nrhs,
            double _Complex *a, int *ia, int *ja, int *desca,
            int *ipiv, double _Complex *b, int *ib, int *jb, int *descb,
            double _Complex *work, int *lwork, int *info) {
    pzsysv_(uplo, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, work, lwork, info);
}

/* pssytrf — symmetric indefinite factorization */
void pssytrf_(const char *uplo, int *n,
              float *a, int *ia, int *ja, int *desca,
              int *ipiv, float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    ssytrf_(uplo, n, a, &lda, ipiv, work, lwork, info);
}
void pssytrf(const char *uplo, int *n,
             float *a, int *ia, int *ja, int *desca,
             int *ipiv, float *work, int *lwork, int *info) {
    pssytrf_(uplo, n, a, ia, ja, desca, ipiv, work, lwork, info);
}

void pdsytrf_(const char *uplo, int *n,
              double *a, int *ia, int *ja, int *desca,
              int *ipiv, double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    dsytrf_(uplo, n, a, &lda, ipiv, work, lwork, info);
}
void pdsytrf(const char *uplo, int *n,
             double *a, int *ia, int *ja, int *desca,
             int *ipiv, double *work, int *lwork, int *info) {
    pdsytrf_(uplo, n, a, ia, ja, desca, ipiv, work, lwork, info);
}

void pchetrf_(const char *uplo, int *n,
              float _Complex *a, int *ia, int *ja, int *desca,
              int *ipiv, float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    chetrf_(uplo, n, a, &lda, ipiv, work, lwork, info);
}
void pchetrf(const char *uplo, int *n,
             float _Complex *a, int *ia, int *ja, int *desca,
             int *ipiv, float _Complex *work, int *lwork, int *info) {
    pchetrf_(uplo, n, a, ia, ja, desca, ipiv, work, lwork, info);
}

void pzhetrf_(const char *uplo, int *n,
              double _Complex *a, int *ia, int *ja, int *desca,
              int *ipiv, double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    zhetrf_(uplo, n, a, &lda, ipiv, work, lwork, info);
}
void pzhetrf(const char *uplo, int *n,
             double _Complex *a, int *ia, int *ja, int *desca,
             int *ipiv, double _Complex *work, int *lwork, int *info) {
    pzhetrf_(uplo, n, a, ia, ja, desca, ipiv, work, lwork, info);
}

/* pcsytrf / pzsytrf — complex symmetric (not Hermitian) factorization */
void pcsytrf_(const char *uplo, int *n,
              float _Complex *a, int *ia, int *ja, int *desca,
              int *ipiv, float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    csytrf_(uplo, n, a, &lda, ipiv, work, lwork, info);
}
void pcsytrf(const char *uplo, int *n,
             float _Complex *a, int *ia, int *ja, int *desca,
             int *ipiv, float _Complex *work, int *lwork, int *info) {
    pcsytrf_(uplo, n, a, ia, ja, desca, ipiv, work, lwork, info);
}

void pzsytrf_(const char *uplo, int *n,
              double _Complex *a, int *ia, int *ja, int *desca,
              int *ipiv, double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    zsytrf_(uplo, n, a, &lda, ipiv, work, lwork, info);
}
void pzsytrf(const char *uplo, int *n,
             double _Complex *a, int *ia, int *ja, int *desca,
             int *ipiv, double _Complex *work, int *lwork, int *info) {
    pzsytrf_(uplo, n, a, ia, ja, desca, ipiv, work, lwork, info);
}

/* pssytrs — symmetric indefinite triangular solve */
void pssytrs_(const char *uplo, int *n, int *nrhs,
              float *a, int *ia, int *ja, int *desca,
              int *ipiv, float *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    ssytrs_(uplo, n, nrhs, a, &lda, ipiv, b, &ldb, info);
}
void pssytrs(const char *uplo, int *n, int *nrhs,
             float *a, int *ia, int *ja, int *desca,
             int *ipiv, float *b, int *ib, int *jb, int *descb, int *info) {
    pssytrs_(uplo, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info);
}

void pdsytrs_(const char *uplo, int *n, int *nrhs,
              double *a, int *ia, int *ja, int *desca,
              int *ipiv, double *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    dsytrs_(uplo, n, nrhs, a, &lda, ipiv, b, &ldb, info);
}
void pdsytrs(const char *uplo, int *n, int *nrhs,
             double *a, int *ia, int *ja, int *desca,
             int *ipiv, double *b, int *ib, int *jb, int *descb, int *info) {
    pdsytrs_(uplo, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info);
}

void pchetrs_(const char *uplo, int *n, int *nrhs,
              float _Complex *a, int *ia, int *ja, int *desca,
              int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    chetrs_(uplo, n, nrhs, a, &lda, ipiv, b, &ldb, info);
}
void pchetrs(const char *uplo, int *n, int *nrhs,
             float _Complex *a, int *ia, int *ja, int *desca,
             int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pchetrs_(uplo, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info);
}

void pzhetrs_(const char *uplo, int *n, int *nrhs,
              double _Complex *a, int *ia, int *ja, int *desca,
              int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    zhetrs_(uplo, n, nrhs, a, &lda, ipiv, b, &ldb, info);
}
void pzhetrs(const char *uplo, int *n, int *nrhs,
             double _Complex *a, int *ia, int *ja, int *desca,
             int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pzhetrs_(uplo, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info);
}

/* pcsytrs / pzsytrs — complex symmetric (not Hermitian) triangular solve */
void pcsytrs_(const char *uplo, int *n, int *nrhs,
              float _Complex *a, int *ia, int *ja, int *desca,
              int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    csytrs_(uplo, n, nrhs, a, &lda, ipiv, b, &ldb, info);
}
void pcsytrs(const char *uplo, int *n, int *nrhs,
             float _Complex *a, int *ia, int *ja, int *desca,
             int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pcsytrs_(uplo, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info);
}

void pzsytrs_(const char *uplo, int *n, int *nrhs,
              double _Complex *a, int *ia, int *ja, int *desca,
              int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    zsytrs_(uplo, n, nrhs, a, &lda, ipiv, b, &ldb, info);
}
void pzsytrs(const char *uplo, int *n, int *nrhs,
             double _Complex *a, int *ia, int *ja, int *desca,
             int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pzsytrs_(uplo, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info);
}

/* pcsytrd / pzsytrd — complex symmetric tridiagonalization (delegate to hetrd) */
void pcsytrd_(const char *uplo, int *n,
              float _Complex *a, int *ia, int *ja, int *desca,
              float *d, float *e, float _Complex *tau,
              float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    chetrd_(uplo, n, a, &lda, d, e, tau, work, lwork, info);
}
void pcsytrd(const char *uplo, int *n,
             float _Complex *a, int *ia, int *ja, int *desca,
             float *d, float *e, float _Complex *tau,
             float _Complex *work, int *lwork, int *info) {
    pcsytrd_(uplo, n, a, ia, ja, desca, d, e, tau, work, lwork, info);
}

void pzsytrd_(const char *uplo, int *n,
              double _Complex *a, int *ia, int *ja, int *desca,
              double *d, double *e, double _Complex *tau,
              double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    zhetrd_(uplo, n, a, &lda, d, e, tau, work, lwork, info);
}
void pzsytrd(const char *uplo, int *n,
             double _Complex *a, int *ia, int *ja, int *desca,
             double *d, double *e, double _Complex *tau,
             double _Complex *work, int *lwork, int *info) {
    pzsytrd_(uplo, n, a, ia, ja, desca, d, e, tau, work, lwork, info);
}

/* pcsygst / pzsygst — complex symmetric reduce to standard (delegate to hegst) */
void pcsygst_(int *itype, const char *uplo, int *n,
              float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *b, int *ib, int *jb, int *descb,
              float *scale, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)scale;
    int lda = *n; int ldb = *n;
    chegst_(itype, uplo, n, a, &lda, b, &ldb, info);
}
void pcsygst(int *itype, const char *uplo, int *n,
             float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb,
             float *scale, int *info) {
    pcsygst_(itype, uplo, n, a, ia, ja, desca, b, ib, jb, descb, scale, info);
}

void pzsygst_(int *itype, const char *uplo, int *n,
              double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *b, int *ib, int *jb, int *descb,
              double *scale, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)scale;
    int lda = *n; int ldb = *n;
    zhegst_(itype, uplo, n, a, &lda, b, &ldb, info);
}
void pzsygst(int *itype, const char *uplo, int *n,
             double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb,
             double *scale, int *info) {
    pzsygst_(itype, uplo, n, a, ia, ja, desca, b, ib, jb, descb, scale, info);
}

/* pcsygv / pzsygv — complex symmetric generalized eigenvalue (delegate to hegv) */
void pcsygv_(int *itype, const char *jobz, const char *uplo, int *n,
             float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb,
             float *w, float _Complex *work, int *lwork, float *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    chegv_(itype, jobz, uplo, n, a, &lda, b, &ldb, w, work, lwork, rwork, info);
}
void pcsygv(int *itype, const char *jobz, const char *uplo, int *n,
            float _Complex *a, int *ia, int *ja, int *desca,
            float _Complex *b, int *ib, int *jb, int *descb,
            float *w, float _Complex *work, int *lwork, float *rwork, int *info) {
    pcsygv_(itype, jobz, uplo, n, a, ia, ja, desca, b, ib, jb, descb, w, work, lwork, rwork, info);
}

void pzsygv_(int *itype, const char *jobz, const char *uplo, int *n,
             double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb,
             double *w, double _Complex *work, int *lwork, double *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    zhegv_(itype, jobz, uplo, n, a, &lda, b, &ldb, w, work, lwork, rwork, info);
}
void pzsygv(int *itype, const char *jobz, const char *uplo, int *n,
            double _Complex *a, int *ia, int *ja, int *desca,
            double _Complex *b, int *ib, int *jb, int *descb,
            double *w, double _Complex *work, int *lwork, double *rwork, int *info) {
    pzsygv_(itype, jobz, uplo, n, a, ia, ja, desca, b, ib, jb, descb, w, work, lwork, rwork, info);
}
"""

HDR_DECLS = r"""
/* Batch 10b: Sym/Herm solve/factor + complex-sym variants */
void pssysv_(const char *uplo, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, int *ipiv, float *b, int *ib, int *jb, int *descb, float *work, int *lwork, int *info);
void pssysv(const char *uplo, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, int *ipiv, float *b, int *ib, int *jb, int *descb, float *work, int *lwork, int *info);
void pdsysv_(const char *uplo, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, int *ipiv, double *b, int *ib, int *jb, int *descb, double *work, int *lwork, int *info);
void pdsysv(const char *uplo, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, int *ipiv, double *b, int *ib, int *jb, int *descb, double *work, int *lwork, int *info);
void pchesv_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *work, int *lwork, int *info);
void pchesv(const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *work, int *lwork, int *info);
void pzhesv_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *work, int *lwork, int *info);
void pzhesv(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *work, int *lwork, int *info);
void pcsysv_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *work, int *lwork, int *info);
void pcsysv(const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *work, int *lwork, int *info);
void pzsysv_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *work, int *lwork, int *info);
void pzsysv(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *work, int *lwork, int *info);
void pssytrf_(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, int *ipiv, float *work, int *lwork, int *info);
void pssytrf(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, int *ipiv, float *work, int *lwork, int *info);
void pdsytrf_(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, int *ipiv, double *work, int *lwork, int *info);
void pdsytrf(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, int *ipiv, double *work, int *lwork, int *info);
void pchetrf_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *work, int *lwork, int *info);
void pchetrf(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *work, int *lwork, int *info);
void pzhetrf_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *work, int *lwork, int *info);
void pzhetrf(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *work, int *lwork, int *info);
void pcsytrf_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *work, int *lwork, int *info);
void pcsytrf(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *work, int *lwork, int *info);
void pzsytrf_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *work, int *lwork, int *info);
void pzsytrf(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *work, int *lwork, int *info);
void pssytrs_(const char *uplo, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, int *ipiv, float *b, int *ib, int *jb, int *descb, int *info);
void pssytrs(const char *uplo, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, int *ipiv, float *b, int *ib, int *jb, int *descb, int *info);
void pdsytrs_(const char *uplo, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, int *ipiv, double *b, int *ib, int *jb, int *descb, int *info);
void pdsytrs(const char *uplo, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, int *ipiv, double *b, int *ib, int *jb, int *descb, int *info);
void pchetrs_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info);
void pchetrs(const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info);
void pzhetrs_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info);
void pzhetrs(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info);
void pcsytrs_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info);
void pcsytrs(const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info);
void pzsytrs_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info);
void pzsytrs(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info);
void pcsytrd_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *d, float *e, float _Complex *tau, float _Complex *work, int *lwork, int *info);
void pcsytrd(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *d, float *e, float _Complex *tau, float _Complex *work, int *lwork, int *info);
void pzsytrd_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *d, double *e, double _Complex *tau, double _Complex *work, int *lwork, int *info);
void pzsytrd(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *d, double *e, double _Complex *tau, double _Complex *work, int *lwork, int *info);
void pcsygst_(int *itype, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *scale, int *info);
void pcsygst(int *itype, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *scale, int *info);
void pzsygst_(int *itype, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *scale, int *info);
void pzsygst(int *itype, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *scale, int *info);
void pcsygv_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *w, float _Complex *work, int *lwork, float *rwork, int *info);
void pcsygv(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *w, float _Complex *work, int *lwork, float *rwork, int *info);
void pzsygv_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *w, double _Complex *work, int *lwork, double *rwork, int *info);
void pzsygv(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *w, double _Complex *work, int *lwork, double *rwork, int *info);
"""

with open(SRC, "r", encoding="utf-8") as f:
    src_text = f.read()
MARKER = "\n/* GE driver routines (Batch 8) */"
assert MARKER in src_text
src_text = src_text.replace(MARKER, EXTERNS + MARKER, 1)
with open(SRC, "w", encoding="utf-8") as f:
    f.write(src_text)
print("[SRC] Externs inserted")

with open(SRC, "a", encoding="utf-8") as f:
    f.write(IMPLS)
print("[SRC] Implementations appended")

with open(HDR, "r", encoding="utf-8") as f:
    hdr_text = f.read()
ENDIF = "#endif /* SCALAPACK_REFERENCE_H */"
assert ENDIF in hdr_text
hdr_text = hdr_text.replace(ENDIF, HDR_DECLS + "\n" + ENDIF, 1)
with open(HDR, "w", encoding="utf-8") as f:
    f.write(hdr_text)
print("[HDR] Declarations inserted. Done.")
