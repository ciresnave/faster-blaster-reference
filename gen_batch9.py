#!/usr/bin/env python3
"""Generate Batch 9: Band, OrmQr/UnmQr, Triangular routines (32 functions)"""

import os

BASE = os.path.dirname(os.path.abspath(__file__))
SRC  = os.path.join(BASE, "src", "scalapack", "scalapack_reference.c")
HDR  = os.path.join(BASE, "include", "scalapack_reference.h")

EXTERNS = r"""
/* Band, OrmQr/UnmQr, Triangular routines (Batch 9) */
extern void sgbsv_(int *n, int *kl, int *ku, int *nrhs,
                   float *ab, int *ldab, int *ipiv, float *b, int *ldb, int *info);
extern void dgbsv_(int *n, int *kl, int *ku, int *nrhs,
                   double *ab, int *ldab, int *ipiv, double *b, int *ldb, int *info);
extern void cgbsv_(int *n, int *kl, int *ku, int *nrhs,
                   float _Complex *ab, int *ldab, int *ipiv, float _Complex *b, int *ldb, int *info);
extern void zgbsv_(int *n, int *kl, int *ku, int *nrhs,
                   double _Complex *ab, int *ldab, int *ipiv, double _Complex *b, int *ldb, int *info);
extern void sgbtrf_(int *m, int *n, int *kl, int *ku,
                    float *ab, int *ldab, int *ipiv, int *info);
extern void dgbtrf_(int *m, int *n, int *kl, int *ku,
                    double *ab, int *ldab, int *ipiv, int *info);
extern void cgbtrf_(int *m, int *n, int *kl, int *ku,
                    float _Complex *ab, int *ldab, int *ipiv, int *info);
extern void zgbtrf_(int *m, int *n, int *kl, int *ku,
                    double _Complex *ab, int *ldab, int *ipiv, int *info);
extern void sgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs,
                    const float *ab, int *ldab, const int *ipiv,
                    float *b, int *ldb, int *info);
extern void dgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs,
                    const double *ab, int *ldab, const int *ipiv,
                    double *b, int *ldb, int *info);
extern void cgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs,
                    const float _Complex *ab, int *ldab, const int *ipiv,
                    float _Complex *b, int *ldb, int *info);
extern void zgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs,
                    const double _Complex *ab, int *ldab, const int *ipiv,
                    double _Complex *b, int *ldb, int *info);
extern void sormqr_(const char *side, const char *trans, int *m, int *n, int *k,
                    const float *a, int *lda, const float *tau,
                    float *c, int *ldc, float *work, int *lwork, int *info);
extern void dormqr_(const char *side, const char *trans, int *m, int *n, int *k,
                    const double *a, int *lda, const double *tau,
                    double *c, int *ldc, double *work, int *lwork, int *info);
extern void cunmqr_(const char *side, const char *trans, int *m, int *n, int *k,
                    const float _Complex *a, int *lda, const float _Complex *tau,
                    float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);
extern void zunmqr_(const char *side, const char *trans, int *m, int *n, int *k,
                    const double _Complex *a, int *lda, const double _Complex *tau,
                    double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info);
extern void strcon_(const char *norm, const char *uplo, const char *diag,
                    int *n, const float *a, int *lda,
                    float *rcond, float *work, int *iwork, int *info);
extern void dtrcon_(const char *norm, const char *uplo, const char *diag,
                    int *n, const double *a, int *lda,
                    double *rcond, double *work, int *iwork, int *info);
extern void ctrcon_(const char *norm, const char *uplo, const char *diag,
                    int *n, const float _Complex *a, int *lda,
                    float *rcond, float _Complex *work, float *rwork, int *info);
extern void ztrcon_(const char *norm, const char *uplo, const char *diag,
                    int *n, const double _Complex *a, int *lda,
                    double *rcond, double _Complex *work, double *rwork, int *info);
extern void strrfs_(const char *uplo, const char *trans, const char *diag,
                    int *n, int *nrhs,
                    const float *a, int *lda, const float *b, int *ldb,
                    const float *x, int *ldx, float *ferr, float *berr,
                    float *work, int *iwork, int *info);
extern void dtrrfs_(const char *uplo, const char *trans, const char *diag,
                    int *n, int *nrhs,
                    const double *a, int *lda, const double *b, int *ldb,
                    const double *x, int *ldx, double *ferr, double *berr,
                    double *work, int *iwork, int *info);
extern void ctrrfs_(const char *uplo, const char *trans, const char *diag,
                    int *n, int *nrhs,
                    const float _Complex *a, int *lda, const float _Complex *b, int *ldb,
                    const float _Complex *x, int *ldx, float *ferr, float *berr,
                    float _Complex *work, float *rwork, int *info);
extern void ztrrfs_(const char *uplo, const char *trans, const char *diag,
                    int *n, int *nrhs,
                    const double _Complex *a, int *lda, const double _Complex *b, int *ldb,
                    const double _Complex *x, int *ldx, double *ferr, double *berr,
                    double _Complex *work, double *rwork, int *info);
extern void strtri_(const char *uplo, const char *diag, int *n,
                    float *a, int *lda, int *info);
extern void dtrtri_(const char *uplo, const char *diag, int *n,
                    double *a, int *lda, int *info);
extern void ctrtri_(const char *uplo, const char *diag, int *n,
                    float _Complex *a, int *lda, int *info);
extern void ztrtri_(const char *uplo, const char *diag, int *n,
                    double _Complex *a, int *lda, int *info);
extern void stzrzf_(int *m, int *n, float *a, int *lda,
                    float *tau, float *work, int *lwork, int *info);
extern void dtzrzf_(int *m, int *n, double *a, int *lda,
                    double *tau, double *work, int *lwork, int *info);
extern void ctzrzf_(int *m, int *n, float _Complex *a, int *lda,
                    float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void ztzrzf_(int *m, int *n, double _Complex *a, int *lda,
                    double _Complex *tau, double _Complex *work, int *lwork, int *info);
"""

IMPLS = r"""
/* ========================================================================
 * Batch 9: Band, OrmQr/UnmQr, Triangular routines
 *   (psgbsv, psgbtrf, psgbtrs, psormqr/pdormqr/pcunmqr/pzunmqr,
 *    pstrcon, pstrrfs, pstrtri, pstzrzf + D/C/Z variants)
 * ======================================================================== */

/* psgbsv — band system solve (simple driver) */
void psgbsv_(int *n, int *kl, int *ku, int *nrhs,
             float *ab, int *iab, int *jab, int *descab,
             int *ipiv, float *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = 2 * (*kl) + (*ku) + 1;
    int ldb  = *n;
    sgbsv_(n, kl, ku, nrhs, ab, &ldab, ipiv, b, &ldb, info);
}
void psgbsv(int *n, int *kl, int *ku, int *nrhs,
            float *ab, int *iab, int *jab, int *descab,
            int *ipiv, float *b, int *ib, int *jb, int *descb, int *info) {
    psgbsv_(n, kl, ku, nrhs, ab, iab, jab, descab, ipiv, b, ib, jb, descb, info);
}

void pdgbsv_(int *n, int *kl, int *ku, int *nrhs,
             double *ab, int *iab, int *jab, int *descab,
             int *ipiv, double *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = 2 * (*kl) + (*ku) + 1;
    int ldb  = *n;
    dgbsv_(n, kl, ku, nrhs, ab, &ldab, ipiv, b, &ldb, info);
}
void pdgbsv(int *n, int *kl, int *ku, int *nrhs,
            double *ab, int *iab, int *jab, int *descab,
            int *ipiv, double *b, int *ib, int *jb, int *descb, int *info) {
    pdgbsv_(n, kl, ku, nrhs, ab, iab, jab, descab, ipiv, b, ib, jb, descb, info);
}

void pcgbsv_(int *n, int *kl, int *ku, int *nrhs,
             float _Complex *ab, int *iab, int *jab, int *descab,
             int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = 2 * (*kl) + (*ku) + 1;
    int ldb  = *n;
    cgbsv_(n, kl, ku, nrhs, ab, &ldab, ipiv, b, &ldb, info);
}
void pcgbsv(int *n, int *kl, int *ku, int *nrhs,
            float _Complex *ab, int *iab, int *jab, int *descab,
            int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pcgbsv_(n, kl, ku, nrhs, ab, iab, jab, descab, ipiv, b, ib, jb, descb, info);
}

void pzgbsv_(int *n, int *kl, int *ku, int *nrhs,
             double _Complex *ab, int *iab, int *jab, int *descab,
             int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = 2 * (*kl) + (*ku) + 1;
    int ldb  = *n;
    zgbsv_(n, kl, ku, nrhs, ab, &ldab, ipiv, b, &ldb, info);
}
void pzgbsv(int *n, int *kl, int *ku, int *nrhs,
            double _Complex *ab, int *iab, int *jab, int *descab,
            int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pzgbsv_(n, kl, ku, nrhs, ab, iab, jab, descab, ipiv, b, ib, jb, descb, info);
}

/* psgbtrf — band LU factorization */
void psgbtrf_(int *n, int *kl, int *ku,
              float *ab, int *iab, int *jab, int *descab,
              int *ipiv, int *info) {
    (void)iab; (void)jab; (void)descab;
    int m = *n;
    int ldab = 2 * (*kl) + (*ku) + 1;
    sgbtrf_(&m, n, kl, ku, ab, &ldab, ipiv, info);
}
void psgbtrf(int *n, int *kl, int *ku,
             float *ab, int *iab, int *jab, int *descab,
             int *ipiv, int *info) {
    psgbtrf_(n, kl, ku, ab, iab, jab, descab, ipiv, info);
}

void pdgbtrf_(int *n, int *kl, int *ku,
              double *ab, int *iab, int *jab, int *descab,
              int *ipiv, int *info) {
    (void)iab; (void)jab; (void)descab;
    int m = *n;
    int ldab = 2 * (*kl) + (*ku) + 1;
    dgbtrf_(&m, n, kl, ku, ab, &ldab, ipiv, info);
}
void pdgbtrf(int *n, int *kl, int *ku,
             double *ab, int *iab, int *jab, int *descab,
             int *ipiv, int *info) {
    pdgbtrf_(n, kl, ku, ab, iab, jab, descab, ipiv, info);
}

void pcgbtrf_(int *n, int *kl, int *ku,
              float _Complex *ab, int *iab, int *jab, int *descab,
              int *ipiv, int *info) {
    (void)iab; (void)jab; (void)descab;
    int m = *n;
    int ldab = 2 * (*kl) + (*ku) + 1;
    cgbtrf_(&m, n, kl, ku, ab, &ldab, ipiv, info);
}
void pcgbtrf(int *n, int *kl, int *ku,
             float _Complex *ab, int *iab, int *jab, int *descab,
             int *ipiv, int *info) {
    pcgbtrf_(n, kl, ku, ab, iab, jab, descab, ipiv, info);
}

void pzgbtrf_(int *n, int *kl, int *ku,
              double _Complex *ab, int *iab, int *jab, int *descab,
              int *ipiv, int *info) {
    (void)iab; (void)jab; (void)descab;
    int m = *n;
    int ldab = 2 * (*kl) + (*ku) + 1;
    zgbtrf_(&m, n, kl, ku, ab, &ldab, ipiv, info);
}
void pzgbtrf(int *n, int *kl, int *ku,
             double _Complex *ab, int *iab, int *jab, int *descab,
             int *ipiv, int *info) {
    pzgbtrf_(n, kl, ku, ab, iab, jab, descab, ipiv, info);
}

/* psgbtrs — band LU solve */
void psgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs,
              float *ab, int *iab, int *jab, int *descab,
              int *ipiv, float *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = 2 * (*kl) + (*ku) + 1;
    int ldb  = *n;
    sgbtrs_(trans, n, kl, ku, nrhs, ab, &ldab, ipiv, b, &ldb, info);
}
void psgbtrs(const char *trans, int *n, int *kl, int *ku, int *nrhs,
             float *ab, int *iab, int *jab, int *descab,
             int *ipiv, float *b, int *ib, int *jb, int *descb, int *info) {
    psgbtrs_(trans, n, kl, ku, nrhs, ab, iab, jab, descab, ipiv, b, ib, jb, descb, info);
}

void pdgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs,
              double *ab, int *iab, int *jab, int *descab,
              int *ipiv, double *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = 2 * (*kl) + (*ku) + 1;
    int ldb  = *n;
    dgbtrs_(trans, n, kl, ku, nrhs, ab, &ldab, ipiv, b, &ldb, info);
}
void pdgbtrs(const char *trans, int *n, int *kl, int *ku, int *nrhs,
             double *ab, int *iab, int *jab, int *descab,
             int *ipiv, double *b, int *ib, int *jb, int *descb, int *info) {
    pdgbtrs_(trans, n, kl, ku, nrhs, ab, iab, jab, descab, ipiv, b, ib, jb, descb, info);
}

void pcgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs,
              float _Complex *ab, int *iab, int *jab, int *descab,
              int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = 2 * (*kl) + (*ku) + 1;
    int ldb  = *n;
    cgbtrs_(trans, n, kl, ku, nrhs, ab, &ldab, ipiv, b, &ldb, info);
}
void pcgbtrs(const char *trans, int *n, int *kl, int *ku, int *nrhs,
             float _Complex *ab, int *iab, int *jab, int *descab,
             int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pcgbtrs_(trans, n, kl, ku, nrhs, ab, iab, jab, descab, ipiv, b, ib, jb, descb, info);
}

void pzgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs,
              double _Complex *ab, int *iab, int *jab, int *descab,
              int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = 2 * (*kl) + (*ku) + 1;
    int ldb  = *n;
    zgbtrs_(trans, n, kl, ku, nrhs, ab, &ldab, ipiv, b, &ldb, info);
}
void pzgbtrs(const char *trans, int *n, int *kl, int *ku, int *nrhs,
             double _Complex *ab, int *iab, int *jab, int *descab,
             int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pzgbtrs_(trans, n, kl, ku, nrhs, ab, iab, jab, descab, ipiv, b, ib, jb, descb, info);
}

/* psormqr / pdormqr — apply orthogonal Q from QR (real) */
void psormqr_(const char *side, const char *trans, int *m, int *n, int *k,
              const float *a, int *ia, int *ja, int *desca, const float *tau,
              float *c, int *ic, int *jc, int *descc,
              float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ic; (void)jc; (void)descc;
    int lda = (*side == 'L' || *side == 'l') ? *m : *n;
    int ldc = *m;
    sormqr_(side, trans, m, n, k, a, &lda, tau, c, &ldc, work, lwork, info);
}
void psormqr(const char *side, const char *trans, int *m, int *n, int *k,
             const float *a, int *ia, int *ja, int *desca, const float *tau,
             float *c, int *ic, int *jc, int *descc,
             float *work, int *lwork, int *info) {
    psormqr_(side, trans, m, n, k, a, ia, ja, desca, tau, c, ic, jc, descc, work, lwork, info);
}

void pdormqr_(const char *side, const char *trans, int *m, int *n, int *k,
              const double *a, int *ia, int *ja, int *desca, const double *tau,
              double *c, int *ic, int *jc, int *descc,
              double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ic; (void)jc; (void)descc;
    int lda = (*side == 'L' || *side == 'l') ? *m : *n;
    int ldc = *m;
    dormqr_(side, trans, m, n, k, a, &lda, tau, c, &ldc, work, lwork, info);
}
void pdormqr(const char *side, const char *trans, int *m, int *n, int *k,
             const double *a, int *ia, int *ja, int *desca, const double *tau,
             double *c, int *ic, int *jc, int *descc,
             double *work, int *lwork, int *info) {
    pdormqr_(side, trans, m, n, k, a, ia, ja, desca, tau, c, ic, jc, descc, work, lwork, info);
}

/* pcunmqr / pzunmqr — apply unitary Q from QR (complex) */
void pcunmqr_(const char *side, const char *trans, int *m, int *n, int *k,
              const float _Complex *a, int *ia, int *ja, int *desca, const float _Complex *tau,
              float _Complex *c, int *ic, int *jc, int *descc,
              float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ic; (void)jc; (void)descc;
    int lda = (*side == 'L' || *side == 'l') ? *m : *n;
    int ldc = *m;
    cunmqr_(side, trans, m, n, k, a, &lda, tau, c, &ldc, work, lwork, info);
}
void pcunmqr(const char *side, const char *trans, int *m, int *n, int *k,
             const float _Complex *a, int *ia, int *ja, int *desca, const float _Complex *tau,
             float _Complex *c, int *ic, int *jc, int *descc,
             float _Complex *work, int *lwork, int *info) {
    pcunmqr_(side, trans, m, n, k, a, ia, ja, desca, tau, c, ic, jc, descc, work, lwork, info);
}

void pzunmqr_(const char *side, const char *trans, int *m, int *n, int *k,
              const double _Complex *a, int *ia, int *ja, int *desca, const double _Complex *tau,
              double _Complex *c, int *ic, int *jc, int *descc,
              double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ic; (void)jc; (void)descc;
    int lda = (*side == 'L' || *side == 'l') ? *m : *n;
    int ldc = *m;
    zunmqr_(side, trans, m, n, k, a, &lda, tau, c, &ldc, work, lwork, info);
}
void pzunmqr(const char *side, const char *trans, int *m, int *n, int *k,
             const double _Complex *a, int *ia, int *ja, int *desca, const double _Complex *tau,
             double _Complex *c, int *ic, int *jc, int *descc,
             double _Complex *work, int *lwork, int *info) {
    pzunmqr_(side, trans, m, n, k, a, ia, ja, desca, tau, c, ic, jc, descc, work, lwork, info);
}

/* pstrcon — triangular condition number */
void pstrcon_(const char *norm, const char *uplo, const char *diag,
              int *n, const float *a, int *ia, int *ja, int *desca,
              float *rcond, float *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)lwork; (void)liwork;
    int lda = *n;
    strcon_(norm, uplo, diag, n, a, &lda, rcond, work, iwork, info);
}
void pstrcon(const char *norm, const char *uplo, const char *diag,
             int *n, const float *a, int *ia, int *ja, int *desca,
             float *rcond, float *work, int *lwork, int *iwork, int *liwork, int *info) {
    pstrcon_(norm, uplo, diag, n, a, ia, ja, desca, rcond, work, lwork, iwork, liwork, info);
}

void pdtrcon_(const char *norm, const char *uplo, const char *diag,
              int *n, const double *a, int *ia, int *ja, int *desca,
              double *rcond, double *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)lwork; (void)liwork;
    int lda = *n;
    dtrcon_(norm, uplo, diag, n, a, &lda, rcond, work, iwork, info);
}
void pdtrcon(const char *norm, const char *uplo, const char *diag,
             int *n, const double *a, int *ia, int *ja, int *desca,
             double *rcond, double *work, int *lwork, int *iwork, int *liwork, int *info) {
    pdtrcon_(norm, uplo, diag, n, a, ia, ja, desca, rcond, work, lwork, iwork, liwork, info);
}

void pctrcon_(const char *norm, const char *uplo, const char *diag,
              int *n, const float _Complex *a, int *ia, int *ja, int *desca,
              float *rcond, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)lwork; (void)lrwork;
    int lda = *n;
    ctrcon_(norm, uplo, diag, n, a, &lda, rcond, work, rwork, info);
}
void pctrcon(const char *norm, const char *uplo, const char *diag,
             int *n, const float _Complex *a, int *ia, int *ja, int *desca,
             float *rcond, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info) {
    pctrcon_(norm, uplo, diag, n, a, ia, ja, desca, rcond, work, lwork, rwork, lrwork, info);
}

void pztrcon_(const char *norm, const char *uplo, const char *diag,
              int *n, const double _Complex *a, int *ia, int *ja, int *desca,
              double *rcond, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)lwork; (void)lrwork;
    int lda = *n;
    ztrcon_(norm, uplo, diag, n, a, &lda, rcond, work, rwork, info);
}
void pztrcon(const char *norm, const char *uplo, const char *diag,
             int *n, const double _Complex *a, int *ia, int *ja, int *desca,
             double *rcond, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info) {
    pztrcon_(norm, uplo, diag, n, a, ia, ja, desca, rcond, work, lwork, rwork, lrwork, info);
}

/* pstrrfs — triangular refinement / error bounds */
void pstrrfs_(const char *uplo, const char *trans, const char *diag,
              int *n, int *nrhs,
              const float *a, int *ia, int *ja, int *desca,
              const float *b, int *ib, int *jb, int *descb,
              const float *x, int *ix, int *jx, int *descx,
              float *ferr, float *berr,
              float *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)liwork;
    int lda = *n; int ldb = *n; int ldx = *n;
    strrfs_(uplo, trans, diag, n, nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, iwork, info);
}
void pstrrfs(const char *uplo, const char *trans, const char *diag,
             int *n, int *nrhs,
             const float *a, int *ia, int *ja, int *desca,
             const float *b, int *ib, int *jb, int *descb,
             const float *x, int *ix, int *jx, int *descx,
             float *ferr, float *berr,
             float *work, int *lwork, int *iwork, int *liwork, int *info) {
    pstrrfs_(uplo, trans, diag, n, nrhs, a, ia, ja, desca, b, ib, jb, descb,
             x, ix, jx, descx, ferr, berr, work, lwork, iwork, liwork, info);
}

void pdtrrfs_(const char *uplo, const char *trans, const char *diag,
              int *n, int *nrhs,
              const double *a, int *ia, int *ja, int *desca,
              const double *b, int *ib, int *jb, int *descb,
              const double *x, int *ix, int *jx, int *descx,
              double *ferr, double *berr,
              double *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)liwork;
    int lda = *n; int ldb = *n; int ldx = *n;
    dtrrfs_(uplo, trans, diag, n, nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, iwork, info);
}
void pdtrrfs(const char *uplo, const char *trans, const char *diag,
             int *n, int *nrhs,
             const double *a, int *ia, int *ja, int *desca,
             const double *b, int *ib, int *jb, int *descb,
             const double *x, int *ix, int *jx, int *descx,
             double *ferr, double *berr,
             double *work, int *lwork, int *iwork, int *liwork, int *info) {
    pdtrrfs_(uplo, trans, diag, n, nrhs, a, ia, ja, desca, b, ib, jb, descb,
             x, ix, jx, descx, ferr, berr, work, lwork, iwork, liwork, info);
}

void pctrrfs_(const char *uplo, const char *trans, const char *diag,
              int *n, int *nrhs,
              const float _Complex *a, int *ia, int *ja, int *desca,
              const float _Complex *b, int *ib, int *jb, int *descb,
              const float _Complex *x, int *ix, int *jx, int *descx,
              float *ferr, float *berr,
              float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)lrwork;
    int lda = *n; int ldb = *n; int ldx = *n;
    ctrrfs_(uplo, trans, diag, n, nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, info);
}
void pctrrfs(const char *uplo, const char *trans, const char *diag,
             int *n, int *nrhs,
             const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *b, int *ib, int *jb, int *descb,
             const float _Complex *x, int *ix, int *jx, int *descx,
             float *ferr, float *berr,
             float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info) {
    pctrrfs_(uplo, trans, diag, n, nrhs, a, ia, ja, desca, b, ib, jb, descb,
             x, ix, jx, descx, ferr, berr, work, lwork, rwork, lrwork, info);
}

void pztrrfs_(const char *uplo, const char *trans, const char *diag,
              int *n, int *nrhs,
              const double _Complex *a, int *ia, int *ja, int *desca,
              const double _Complex *b, int *ib, int *jb, int *descb,
              const double _Complex *x, int *ix, int *jx, int *descx,
              double *ferr, double *berr,
              double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)lrwork;
    int lda = *n; int ldb = *n; int ldx = *n;
    ztrrfs_(uplo, trans, diag, n, nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, info);
}
void pztrrfs(const char *uplo, const char *trans, const char *diag,
             int *n, int *nrhs,
             const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *b, int *ib, int *jb, int *descb,
             const double _Complex *x, int *ix, int *jx, int *descx,
             double *ferr, double *berr,
             double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info) {
    pztrrfs_(uplo, trans, diag, n, nrhs, a, ia, ja, desca, b, ib, jb, descb,
             x, ix, jx, descx, ferr, berr, work, lwork, rwork, lrwork, info);
}

/* pstrtri — triangular matrix inverse */
void pstrtri_(const char *uplo, const char *diag,
              int *n, float *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    strtri_(uplo, diag, n, a, &lda, info);
}
void pstrtri(const char *uplo, const char *diag,
             int *n, float *a, int *ia, int *ja, int *desca, int *info) {
    pstrtri_(uplo, diag, n, a, ia, ja, desca, info);
}

void pdtrtri_(const char *uplo, const char *diag,
              int *n, double *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    dtrtri_(uplo, diag, n, a, &lda, info);
}
void pdtrtri(const char *uplo, const char *diag,
             int *n, double *a, int *ia, int *ja, int *desca, int *info) {
    pdtrtri_(uplo, diag, n, a, ia, ja, desca, info);
}

void pctrtri_(const char *uplo, const char *diag,
              int *n, float _Complex *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    ctrtri_(uplo, diag, n, a, &lda, info);
}
void pctrtri(const char *uplo, const char *diag,
             int *n, float _Complex *a, int *ia, int *ja, int *desca, int *info) {
    pctrtri_(uplo, diag, n, a, ia, ja, desca, info);
}

void pztrtri_(const char *uplo, const char *diag,
              int *n, double _Complex *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    ztrtri_(uplo, diag, n, a, &lda, info);
}
void pztrtri(const char *uplo, const char *diag,
             int *n, double _Complex *a, int *ia, int *ja, int *desca, int *info) {
    pztrtri_(uplo, diag, n, a, ia, ja, desca, info);
}

/* pstzrzf — complete orthogonal factorization */
void pstzrzf_(int *m, int *n,
              float *a, int *ia, int *ja, int *desca,
              float *tau, float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    stzrzf_(m, n, a, &lda, tau, work, lwork, info);
}
void pstzrzf(int *m, int *n,
             float *a, int *ia, int *ja, int *desca,
             float *tau, float *work, int *lwork, int *info) {
    pstzrzf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

void pdtzrzf_(int *m, int *n,
              double *a, int *ia, int *ja, int *desca,
              double *tau, double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    dtzrzf_(m, n, a, &lda, tau, work, lwork, info);
}
void pdtzrzf(int *m, int *n,
             double *a, int *ia, int *ja, int *desca,
             double *tau, double *work, int *lwork, int *info) {
    pdtzrzf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

void pctzrzf_(int *m, int *n,
              float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    ctzrzf_(m, n, a, &lda, tau, work, lwork, info);
}
void pctzrzf(int *m, int *n,
             float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    pctzrzf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

void pztzrzf_(int *m, int *n,
              double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    ztzrzf_(m, n, a, &lda, tau, work, lwork, info);
}
void pztzrzf(int *m, int *n,
             double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    pztzrzf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}
"""

HDR_DECLS = r"""
/* Batch 9: Band, OrmQr/UnmQr, Triangular routines */
void psgbsv_(int *n, int *kl, int *ku, int *nrhs, float *ab, int *iab, int *jab, int *descab, int *ipiv, float *b, int *ib, int *jb, int *descb, int *info);
void psgbsv(int *n, int *kl, int *ku, int *nrhs, float *ab, int *iab, int *jab, int *descab, int *ipiv, float *b, int *ib, int *jb, int *descb, int *info);
void pdgbsv_(int *n, int *kl, int *ku, int *nrhs, double *ab, int *iab, int *jab, int *descab, int *ipiv, double *b, int *ib, int *jb, int *descb, int *info);
void pdgbsv(int *n, int *kl, int *ku, int *nrhs, double *ab, int *iab, int *jab, int *descab, int *ipiv, double *b, int *ib, int *jb, int *descb, int *info);
void pcgbsv_(int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *iab, int *jab, int *descab, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info);
void pcgbsv(int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *iab, int *jab, int *descab, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info);
void pzgbsv_(int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *iab, int *jab, int *descab, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info);
void pzgbsv(int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *iab, int *jab, int *descab, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info);
void psgbtrf_(int *n, int *kl, int *ku, float *ab, int *iab, int *jab, int *descab, int *ipiv, int *info);
void psgbtrf(int *n, int *kl, int *ku, float *ab, int *iab, int *jab, int *descab, int *ipiv, int *info);
void pdgbtrf_(int *n, int *kl, int *ku, double *ab, int *iab, int *jab, int *descab, int *ipiv, int *info);
void pdgbtrf(int *n, int *kl, int *ku, double *ab, int *iab, int *jab, int *descab, int *ipiv, int *info);
void pcgbtrf_(int *n, int *kl, int *ku, float _Complex *ab, int *iab, int *jab, int *descab, int *ipiv, int *info);
void pcgbtrf(int *n, int *kl, int *ku, float _Complex *ab, int *iab, int *jab, int *descab, int *ipiv, int *info);
void pzgbtrf_(int *n, int *kl, int *ku, double _Complex *ab, int *iab, int *jab, int *descab, int *ipiv, int *info);
void pzgbtrf(int *n, int *kl, int *ku, double _Complex *ab, int *iab, int *jab, int *descab, int *ipiv, int *info);
void psgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs, float *ab, int *iab, int *jab, int *descab, int *ipiv, float *b, int *ib, int *jb, int *descb, int *info);
void psgbtrs(const char *trans, int *n, int *kl, int *ku, int *nrhs, float *ab, int *iab, int *jab, int *descab, int *ipiv, float *b, int *ib, int *jb, int *descb, int *info);
void pdgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs, double *ab, int *iab, int *jab, int *descab, int *ipiv, double *b, int *ib, int *jb, int *descb, int *info);
void pdgbtrs(const char *trans, int *n, int *kl, int *ku, int *nrhs, double *ab, int *iab, int *jab, int *descab, int *ipiv, double *b, int *ib, int *jb, int *descb, int *info);
void pcgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *iab, int *jab, int *descab, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info);
void pcgbtrs(const char *trans, int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *iab, int *jab, int *descab, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info);
void pzgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *iab, int *jab, int *descab, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info);
void pzgbtrs(const char *trans, int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *iab, int *jab, int *descab, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info);
void psormqr_(const char *side, const char *trans, int *m, int *n, int *k, const float *a, int *ia, int *ja, int *desca, const float *tau, float *c, int *ic, int *jc, int *descc, float *work, int *lwork, int *info);
void psormqr(const char *side, const char *trans, int *m, int *n, int *k, const float *a, int *ia, int *ja, int *desca, const float *tau, float *c, int *ic, int *jc, int *descc, float *work, int *lwork, int *info);
void pdormqr_(const char *side, const char *trans, int *m, int *n, int *k, const double *a, int *ia, int *ja, int *desca, const double *tau, double *c, int *ic, int *jc, int *descc, double *work, int *lwork, int *info);
void pdormqr(const char *side, const char *trans, int *m, int *n, int *k, const double *a, int *ia, int *ja, int *desca, const double *tau, double *c, int *ic, int *jc, int *descc, double *work, int *lwork, int *info);
void pcunmqr_(const char *side, const char *trans, int *m, int *n, int *k, const float _Complex *a, int *ia, int *ja, int *desca, const float _Complex *tau, float _Complex *c, int *ic, int *jc, int *descc, float _Complex *work, int *lwork, int *info);
void pcunmqr(const char *side, const char *trans, int *m, int *n, int *k, const float _Complex *a, int *ia, int *ja, int *desca, const float _Complex *tau, float _Complex *c, int *ic, int *jc, int *descc, float _Complex *work, int *lwork, int *info);
void pzunmqr_(const char *side, const char *trans, int *m, int *n, int *k, const double _Complex *a, int *ia, int *ja, int *desca, const double _Complex *tau, double _Complex *c, int *ic, int *jc, int *descc, double _Complex *work, int *lwork, int *info);
void pzunmqr(const char *side, const char *trans, int *m, int *n, int *k, const double _Complex *a, int *ia, int *ja, int *desca, const double _Complex *tau, double _Complex *c, int *ic, int *jc, int *descc, double _Complex *work, int *lwork, int *info);
void pstrcon_(const char *norm, const char *uplo, const char *diag, int *n, const float *a, int *ia, int *ja, int *desca, float *rcond, float *work, int *lwork, int *iwork, int *liwork, int *info);
void pstrcon(const char *norm, const char *uplo, const char *diag, int *n, const float *a, int *ia, int *ja, int *desca, float *rcond, float *work, int *lwork, int *iwork, int *liwork, int *info);
void pdtrcon_(const char *norm, const char *uplo, const char *diag, int *n, const double *a, int *ia, int *ja, int *desca, double *rcond, double *work, int *lwork, int *iwork, int *liwork, int *info);
void pdtrcon(const char *norm, const char *uplo, const char *diag, int *n, const double *a, int *ia, int *ja, int *desca, double *rcond, double *work, int *lwork, int *iwork, int *liwork, int *info);
void pctrcon_(const char *norm, const char *uplo, const char *diag, int *n, const float _Complex *a, int *ia, int *ja, int *desca, float *rcond, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);
void pctrcon(const char *norm, const char *uplo, const char *diag, int *n, const float _Complex *a, int *ia, int *ja, int *desca, float *rcond, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);
void pztrcon_(const char *norm, const char *uplo, const char *diag, int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *rcond, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);
void pztrcon(const char *norm, const char *uplo, const char *diag, int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *rcond, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);
void pstrrfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const float *a, int *ia, int *ja, int *desca, const float *b, int *ib, int *jb, int *descb, const float *x, int *ix, int *jx, int *descx, float *ferr, float *berr, float *work, int *lwork, int *iwork, int *liwork, int *info);
void pstrrfs(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const float *a, int *ia, int *ja, int *desca, const float *b, int *ib, int *jb, int *descb, const float *x, int *ix, int *jx, int *descx, float *ferr, float *berr, float *work, int *lwork, int *iwork, int *liwork, int *info);
void pdtrrfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const double *a, int *ia, int *ja, int *desca, const double *b, int *ib, int *jb, int *descb, const double *x, int *ix, int *jx, int *descx, double *ferr, double *berr, double *work, int *lwork, int *iwork, int *liwork, int *info);
void pdtrrfs(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const double *a, int *ia, int *ja, int *desca, const double *b, int *ib, int *jb, int *descb, const double *x, int *ix, int *jx, int *descx, double *ferr, double *berr, double *work, int *lwork, int *iwork, int *liwork, int *info);
void pctrrfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const float _Complex *a, int *ia, int *ja, int *desca, const float _Complex *b, int *ib, int *jb, int *descb, const float _Complex *x, int *ix, int *jx, int *descx, float *ferr, float *berr, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);
void pctrrfs(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const float _Complex *a, int *ia, int *ja, int *desca, const float _Complex *b, int *ib, int *jb, int *descb, const float _Complex *x, int *ix, int *jx, int *descx, float *ferr, float *berr, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);
void pztrrfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const double _Complex *a, int *ia, int *ja, int *desca, const double _Complex *b, int *ib, int *jb, int *descb, const double _Complex *x, int *ix, int *jx, int *descx, double *ferr, double *berr, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);
void pztrrfs(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const double _Complex *a, int *ia, int *ja, int *desca, const double _Complex *b, int *ib, int *jb, int *descb, const double _Complex *x, int *ix, int *jx, int *descx, double *ferr, double *berr, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);
void pstrtri_(const char *uplo, const char *diag, int *n, float *a, int *ia, int *ja, int *desca, int *info);
void pstrtri(const char *uplo, const char *diag, int *n, float *a, int *ia, int *ja, int *desca, int *info);
void pdtrtri_(const char *uplo, const char *diag, int *n, double *a, int *ia, int *ja, int *desca, int *info);
void pdtrtri(const char *uplo, const char *diag, int *n, double *a, int *ia, int *ja, int *desca, int *info);
void pctrtri_(const char *uplo, const char *diag, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *info);
void pctrtri(const char *uplo, const char *diag, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *info);
void pztrtri_(const char *uplo, const char *diag, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *info);
void pztrtri(const char *uplo, const char *diag, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *info);
void pstzrzf_(int *m, int *n, float *a, int *ia, int *ja, int *desca, float *tau, float *work, int *lwork, int *info);
void pstzrzf(int *m, int *n, float *a, int *ia, int *ja, int *desca, float *tau, float *work, int *lwork, int *info);
void pdtzrzf_(int *m, int *n, double *a, int *ia, int *ja, int *desca, double *tau, double *work, int *lwork, int *info);
void pdtzrzf(int *m, int *n, double *a, int *ia, int *ja, int *desca, double *tau, double *work, int *lwork, int *info);
void pctzrzf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *tau, float _Complex *work, int *lwork, int *info);
void pctzrzf(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *tau, float _Complex *work, int *lwork, int *info);
void pztzrzf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *tau, double _Complex *work, int *lwork, int *info);
void pztzrzf(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *tau, double _Complex *work, int *lwork, int *info);
"""

# Patch scalapack_reference.c
with open(SRC, "r", encoding="utf-8") as f:
    src_text = f.read()

# Insert externs before the Batch 8 GE driver comment
MARKER = "\n/* GE driver routines (Batch 8) */"
assert MARKER in src_text, "Batch 8 externs marker not found"
src_text = src_text.replace(MARKER, EXTERNS + MARKER, 1)

with open(SRC, "w", encoding="utf-8") as f:
    f.write(src_text)
print(f"[SRC] Externs inserted")

with open(SRC, "a", encoding="utf-8") as f:
    f.write(IMPLS)
print(f"[SRC] Implementations appended. Lines now: {src_text.count(chr(10))}")

# Patch header
with open(HDR, "r", encoding="utf-8") as f:
    hdr_text = f.read()

ENDIF_MARKER = "#endif /* SCALAPACK_REFERENCE_H */"
assert ENDIF_MARKER in hdr_text
hdr_text = hdr_text.replace(ENDIF_MARKER, HDR_DECLS + "\n" + ENDIF_MARKER, 1)
with open(HDR, "w", encoding="utf-8") as f:
    f.write(hdr_text)
print(f"[HDR] Declarations inserted. Lines: {hdr_text.count(chr(10))}")
print("Done.")
