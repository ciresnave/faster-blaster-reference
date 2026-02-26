#!/usr/bin/env python3
"""Generate Batch 8: GE driver routines (44 functions, psgefoo/pdgefoo/pcgefoo/pzgefoo)"""

import os

BASE = os.path.dirname(os.path.abspath(__file__))
SRC  = os.path.join(BASE, "src", "scalapack", "scalapack_reference.c")
HDR  = os.path.join(BASE, "include", "scalapack_reference.h")

# ---------------------------------------------------------------------------
# Extern declarations to insert after Batch-7 externs (before BLACS section)
# ---------------------------------------------------------------------------
EXTERNS = r"""
/* GE driver routines (Batch 8) */
extern void sgebrd_(int *m, int *n, float *a, int *lda, float *d, float *e,
                    float *tauq, float *taup, float *work, int *lwork, int *info);
extern void dgebrd_(int *m, int *n, double *a, int *lda, double *d, double *e,
                    double *tauq, double *taup, double *work, int *lwork, int *info);
extern void cgebrd_(int *m, int *n, float _Complex *a, int *lda, float *d, float *e,
                    float _Complex *tauq, float _Complex *taup,
                    float _Complex *work, int *lwork, int *info);
extern void zgebrd_(int *m, int *n, double _Complex *a, int *lda, double *d, double *e,
                    double _Complex *tauq, double _Complex *taup,
                    double _Complex *work, int *lwork, int *info);
extern void sgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense,
                    int *n, float *a, int *lda, float *wr, float *wi,
                    float *vl, int *ldvl, float *vr, int *ldvr,
                    int *ilo, int *ihi, float *scale, float *abnrm,
                    float *rconde, float *rcondv, float *work, int *lwork, int *iwork, int *info);
extern void dgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense,
                    int *n, double *a, int *lda, double *wr, double *wi,
                    double *vl, int *ldvl, double *vr, int *ldvr,
                    int *ilo, int *ihi, double *scale, double *abnrm,
                    double *rconde, double *rcondv, double *work, int *lwork, int *iwork, int *info);
extern void cgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense,
                    int *n, float _Complex *a, int *lda, float _Complex *w,
                    float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr,
                    int *ilo, int *ihi, float *scale, float *abnrm,
                    float *rconde, float *rcondv, float _Complex *work, int *lwork, float *rwork, int *info);
extern void zgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense,
                    int *n, double _Complex *a, int *lda, double _Complex *w,
                    double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr,
                    int *ilo, int *ihi, double *scale, double *abnrm,
                    double *rconde, double *rcondv, double _Complex *work, int *lwork, double *rwork, int *info);
extern void sgehrd_(int *n, int *ilo, int *ihi, float *a, int *lda,
                    float *tau, float *work, int *lwork, int *info);
extern void dgehrd_(int *n, int *ilo, int *ihi, double *a, int *lda,
                    double *tau, double *work, int *lwork, int *info);
extern void cgehrd_(int *n, int *ilo, int *ihi, float _Complex *a, int *lda,
                    float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void zgehrd_(int *n, int *ilo, int *ihi, double _Complex *a, int *lda,
                    double _Complex *tau, double _Complex *work, int *lwork, int *info);
extern void sgelqf_(int *m, int *n, float *a, int *lda,
                    float *tau, float *work, int *lwork, int *info);
extern void dgelqf_(int *m, int *n, double *a, int *lda,
                    double *tau, double *work, int *lwork, int *info);
extern void cgelqf_(int *m, int *n, float _Complex *a, int *lda,
                    float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void zgelqf_(int *m, int *n, double _Complex *a, int *lda,
                    double _Complex *tau, double _Complex *work, int *lwork, int *info);
extern void sgelss_(int *m, int *n, int *nrhs, float *a, int *lda,
                    float *b, int *ldb, float *s, float *rcond, int *rank,
                    float *work, int *lwork, int *info);
extern void dgelss_(int *m, int *n, int *nrhs, double *a, int *lda,
                    double *b, int *ldb, double *s, double *rcond, int *rank,
                    double *work, int *lwork, int *info);
extern void cgelss_(int *m, int *n, int *nrhs, float _Complex *a, int *lda,
                    float _Complex *b, int *ldb, float *s, float *rcond, int *rank,
                    float _Complex *work, int *lwork, float *rwork, int *info);
extern void zgelss_(int *m, int *n, int *nrhs, double _Complex *a, int *lda,
                    double _Complex *b, int *ldb, double *s, double *rcond, int *rank,
                    double _Complex *work, int *lwork, double *rwork, int *info);
extern void sgelsy_(int *m, int *n, int *nrhs, float *a, int *lda,
                    float *b, int *ldb, int *jpvt, float *rcond, int *rank,
                    float *work, int *lwork, int *info);
extern void dgelsy_(int *m, int *n, int *nrhs, double *a, int *lda,
                    double *b, int *ldb, int *jpvt, double *rcond, int *rank,
                    double *work, int *lwork, int *info);
extern void cgelsy_(int *m, int *n, int *nrhs, float _Complex *a, int *lda,
                    float _Complex *b, int *ldb, int *jpvt, float *rcond, int *rank,
                    float _Complex *work, int *lwork, float *rwork, int *info);
extern void zgelsy_(int *m, int *n, int *nrhs, double _Complex *a, int *lda,
                    double _Complex *b, int *ldb, int *jpvt, double *rcond, int *rank,
                    double _Complex *work, int *lwork, double *rwork, int *info);
extern void sgeqlf_(int *m, int *n, float *a, int *lda,
                    float *tau, float *work, int *lwork, int *info);
extern void dgeqlf_(int *m, int *n, double *a, int *lda,
                    double *tau, double *work, int *lwork, int *info);
extern void cgeqlf_(int *m, int *n, float _Complex *a, int *lda,
                    float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void zgeqlf_(int *m, int *n, double _Complex *a, int *lda,
                    double _Complex *tau, double _Complex *work, int *lwork, int *info);
extern void sgerqf_(int *m, int *n, float *a, int *lda,
                    float *tau, float *work, int *lwork, int *info);
extern void dgerqf_(int *m, int *n, double *a, int *lda,
                    double *tau, double *work, int *lwork, int *info);
extern void cgerqf_(int *m, int *n, float _Complex *a, int *lda,
                    float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void zgerqf_(int *m, int *n, double _Complex *a, int *lda,
                    double _Complex *tau, double _Complex *work, int *lwork, int *info);
extern void sgesdd_(const char *jobz, int *m, int *n, float *a, int *lda,
                    float *s, float *u, int *ldu, float *vt, int *ldvt,
                    float *work, int *lwork, int *iwork, int *info);
extern void dgesdd_(const char *jobz, int *m, int *n, double *a, int *lda,
                    double *s, double *u, int *ldu, double *vt, int *ldvt,
                    double *work, int *lwork, int *iwork, int *info);
extern void cgesdd_(const char *jobz, int *m, int *n, float _Complex *a, int *lda,
                    float *s, float _Complex *u, int *ldu, float _Complex *vt, int *ldvt,
                    float _Complex *work, int *lwork, float *rwork, int *iwork, int *info);
extern void zgesdd_(const char *jobz, int *m, int *n, double _Complex *a, int *lda,
                    double *s, double _Complex *u, int *ldu, double _Complex *vt, int *ldvt,
                    double _Complex *work, int *lwork, double *rwork, int *iwork, int *info);
extern void sgesvx_(const char *fact, const char *trans, int *n, int *nrhs,
                    float *a, int *lda, float *af, int *ldaf, int *ipiv,
                    char *equed, float *r, float *c, float *b, int *ldb,
                    float *x, int *ldx, float *rcond, float *ferr, float *berr,
                    float *work, int *iwork, int *info);
extern void dgesvx_(const char *fact, const char *trans, int *n, int *nrhs,
                    double *a, int *lda, double *af, int *ldaf, int *ipiv,
                    char *equed, double *r, double *c, double *b, int *ldb,
                    double *x, int *ldx, double *rcond, double *ferr, double *berr,
                    double *work, int *iwork, int *info);
extern void cgesvx_(const char *fact, const char *trans, int *n, int *nrhs,
                    float _Complex *a, int *lda, float _Complex *af, int *ldaf, int *ipiv,
                    char *equed, float *r, float *c, float _Complex *b, int *ldb,
                    float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr,
                    float _Complex *work, float *rwork, int *info);
extern void zgesvx_(const char *fact, const char *trans, int *n, int *nrhs,
                    double _Complex *a, int *lda, double _Complex *af, int *ldaf, int *ipiv,
                    char *equed, double *r, double *c, double _Complex *b, int *ldb,
                    double _Complex *x, int *ldx, double *rcond, double *ferr, double *berr,
                    double _Complex *work, double *rwork, int *info);
extern void sgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi,
                    float *a, int *lda, float *b, int *ldb,
                    float *q, int *ldq, float *z, int *ldz, int *info);
extern void dgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi,
                    double *a, int *lda, double *b, int *ldb,
                    double *q, int *ldq, double *z, int *ldz, int *info);
extern void cgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi,
                    float _Complex *a, int *lda, float _Complex *b, int *ldb,
                    float _Complex *q, int *ldq, float _Complex *z, int *ldz, int *info);
extern void zgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi,
                    double _Complex *a, int *lda, double _Complex *b, int *ldb,
                    double _Complex *q, int *ldq, double _Complex *z, int *ldz, int *info);
"""

# ---------------------------------------------------------------------------
# Implementations to append to scalapack_reference.c
# ---------------------------------------------------------------------------
IMPLS = r"""
/* ========================================================================
 * Batch 8: GE driver routines (psgebrd, psgeevx, psgehrd, psgelqf, psgelss,
 *          psgelsy, psgeqlf, psgerqf, psgesdd, psgesvx, psgghrd + D/C/Z)
 * ======================================================================== */

/* psgebrd — bidiagonal reduction */
void psgebrd_(int *m, int *n, float *a, int *ia, int *ja, int *desca,
              float *d, float *e, float *tauq, float *taup,
              float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    sgebrd_(m, n, a, &lda, d, e, tauq, taup, work, lwork, info);
}
void psgebrd(int *m, int *n, float *a, int *ia, int *ja, int *desca,
             float *d, float *e, float *tauq, float *taup,
             float *work, int *lwork, int *info) {
    psgebrd_(m, n, a, ia, ja, desca, d, e, tauq, taup, work, lwork, info);
}

void pdgebrd_(int *m, int *n, double *a, int *ia, int *ja, int *desca,
              double *d, double *e, double *tauq, double *taup,
              double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    dgebrd_(m, n, a, &lda, d, e, tauq, taup, work, lwork, info);
}
void pdgebrd(int *m, int *n, double *a, int *ia, int *ja, int *desca,
             double *d, double *e, double *tauq, double *taup,
             double *work, int *lwork, int *info) {
    pdgebrd_(m, n, a, ia, ja, desca, d, e, tauq, taup, work, lwork, info);
}

void pcgebrd_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca,
              float *d, float *e, float _Complex *tauq, float _Complex *taup,
              float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    cgebrd_(m, n, a, &lda, d, e, tauq, taup, work, lwork, info);
}
void pcgebrd(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca,
             float *d, float *e, float _Complex *tauq, float _Complex *taup,
             float _Complex *work, int *lwork, int *info) {
    pcgebrd_(m, n, a, ia, ja, desca, d, e, tauq, taup, work, lwork, info);
}

void pzgebrd_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca,
              double *d, double *e, double _Complex *tauq, double _Complex *taup,
              double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    zgebrd_(m, n, a, &lda, d, e, tauq, taup, work, lwork, info);
}
void pzgebrd(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca,
             double *d, double *e, double _Complex *tauq, double _Complex *taup,
             double _Complex *work, int *lwork, int *info) {
    pzgebrd_(m, n, a, ia, ja, desca, d, e, tauq, taup, work, lwork, info);
}

/* psgeevx — eigenvalue decomposition with balancing */
void psgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense,
              int *n, float *a, int *ia, int *ja, int *desca,
              float *wr, float *wi, float *vl, int *ldvl, float *vr, int *ldvr,
              int *ilo, int *ihi, float *scale, float *abnrm,
              float *rconde, float *rcondv, float *work, int *lwork, int *iwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    sgeevx_(balanc, jobvl, jobvr, sense, n, a, &lda, wr, wi,
            vl, ldvl, vr, ldvr, ilo, ihi, scale, abnrm, rconde, rcondv,
            work, lwork, iwork, info);
}
void psgeevx(const char *balanc, const char *jobvl, const char *jobvr, const char *sense,
             int *n, float *a, int *ia, int *ja, int *desca,
             float *wr, float *wi, float *vl, int *ldvl, float *vr, int *ldvr,
             int *ilo, int *ihi, float *scale, float *abnrm,
             float *rconde, float *rcondv, float *work, int *lwork, int *iwork, int *info) {
    psgeevx_(balanc, jobvl, jobvr, sense, n, a, ia, ja, desca,
             wr, wi, vl, ldvl, vr, ldvr, ilo, ihi, scale, abnrm,
             rconde, rcondv, work, lwork, iwork, info);
}

void pdgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense,
              int *n, double *a, int *ia, int *ja, int *desca,
              double *wr, double *wi, double *vl, int *ldvl, double *vr, int *ldvr,
              int *ilo, int *ihi, double *scale, double *abnrm,
              double *rconde, double *rcondv, double *work, int *lwork, int *iwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    dgeevx_(balanc, jobvl, jobvr, sense, n, a, &lda, wr, wi,
            vl, ldvl, vr, ldvr, ilo, ihi, scale, abnrm, rconde, rcondv,
            work, lwork, iwork, info);
}
void pdgeevx(const char *balanc, const char *jobvl, const char *jobvr, const char *sense,
             int *n, double *a, int *ia, int *ja, int *desca,
             double *wr, double *wi, double *vl, int *ldvl, double *vr, int *ldvr,
             int *ilo, int *ihi, double *scale, double *abnrm,
             double *rconde, double *rcondv, double *work, int *lwork, int *iwork, int *info) {
    pdgeevx_(balanc, jobvl, jobvr, sense, n, a, ia, ja, desca,
             wr, wi, vl, ldvl, vr, ldvr, ilo, ihi, scale, abnrm,
             rconde, rcondv, work, lwork, iwork, info);
}

void pcgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense,
              int *n, float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *w, float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr,
              int *ilo, int *ihi, float *scale, float *abnrm,
              float *rconde, float *rcondv, float _Complex *work, int *lwork, float *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    cgeevx_(balanc, jobvl, jobvr, sense, n, a, &lda, w,
            vl, ldvl, vr, ldvr, ilo, ihi, scale, abnrm, rconde, rcondv,
            work, lwork, rwork, info);
}
void pcgeevx(const char *balanc, const char *jobvl, const char *jobvr, const char *sense,
             int *n, float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *w, float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr,
             int *ilo, int *ihi, float *scale, float *abnrm,
             float *rconde, float *rcondv, float _Complex *work, int *lwork, float *rwork, int *info) {
    pcgeevx_(balanc, jobvl, jobvr, sense, n, a, ia, ja, desca,
             w, vl, ldvl, vr, ldvr, ilo, ihi, scale, abnrm,
             rconde, rcondv, work, lwork, rwork, info);
}

void pzgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense,
              int *n, double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *w, double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr,
              int *ilo, int *ihi, double *scale, double *abnrm,
              double *rconde, double *rcondv, double _Complex *work, int *lwork, double *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    zgeevx_(balanc, jobvl, jobvr, sense, n, a, &lda, w,
            vl, ldvl, vr, ldvr, ilo, ihi, scale, abnrm, rconde, rcondv,
            work, lwork, rwork, info);
}
void pzgeevx(const char *balanc, const char *jobvl, const char *jobvr, const char *sense,
             int *n, double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *w, double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr,
             int *ilo, int *ihi, double *scale, double *abnrm,
             double *rconde, double *rcondv, double _Complex *work, int *lwork, double *rwork, int *info) {
    pzgeevx_(balanc, jobvl, jobvr, sense, n, a, ia, ja, desca,
             w, vl, ldvl, vr, ldvr, ilo, ihi, scale, abnrm,
             rconde, rcondv, work, lwork, rwork, info);
}

/* psgehrd — upper Hessenberg reduction */
void psgehrd_(int *n, int *ilo, int *ihi,
              float *a, int *ia, int *ja, int *desca,
              float *tau, float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    sgehrd_(n, ilo, ihi, a, &lda, tau, work, lwork, info);
}
void psgehrd(int *n, int *ilo, int *ihi,
             float *a, int *ia, int *ja, int *desca,
             float *tau, float *work, int *lwork, int *info) {
    psgehrd_(n, ilo, ihi, a, ia, ja, desca, tau, work, lwork, info);
}

void pdgehrd_(int *n, int *ilo, int *ihi,
              double *a, int *ia, int *ja, int *desca,
              double *tau, double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    dgehrd_(n, ilo, ihi, a, &lda, tau, work, lwork, info);
}
void pdgehrd(int *n, int *ilo, int *ihi,
             double *a, int *ia, int *ja, int *desca,
             double *tau, double *work, int *lwork, int *info) {
    pdgehrd_(n, ilo, ihi, a, ia, ja, desca, tau, work, lwork, info);
}

void pcgehrd_(int *n, int *ilo, int *ihi,
              float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    cgehrd_(n, ilo, ihi, a, &lda, tau, work, lwork, info);
}
void pcgehrd(int *n, int *ilo, int *ihi,
             float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    pcgehrd_(n, ilo, ihi, a, ia, ja, desca, tau, work, lwork, info);
}

void pzgehrd_(int *n, int *ilo, int *ihi,
              double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    zgehrd_(n, ilo, ihi, a, &lda, tau, work, lwork, info);
}
void pzgehrd(int *n, int *ilo, int *ihi,
             double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    pzgehrd_(n, ilo, ihi, a, ia, ja, desca, tau, work, lwork, info);
}

/* psgelqf — LQ factorization */
void psgelqf_(int *m, int *n, float *a, int *ia, int *ja, int *desca,
              float *tau, float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    sgelqf_(m, n, a, &lda, tau, work, lwork, info);
}
void psgelqf(int *m, int *n, float *a, int *ia, int *ja, int *desca,
             float *tau, float *work, int *lwork, int *info) {
    psgelqf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

void pdgelqf_(int *m, int *n, double *a, int *ia, int *ja, int *desca,
              double *tau, double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    dgelqf_(m, n, a, &lda, tau, work, lwork, info);
}
void pdgelqf(int *m, int *n, double *a, int *ia, int *ja, int *desca,
             double *tau, double *work, int *lwork, int *info) {
    pdgelqf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

void pcgelqf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    cgelqf_(m, n, a, &lda, tau, work, lwork, info);
}
void pcgelqf(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    pcgelqf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

void pzgelqf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    zgelqf_(m, n, a, &lda, tau, work, lwork, info);
}
void pzgelqf(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    pzgelqf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

/* psgelss — minimum-norm LS solution via SVD */
void psgelss_(int *m, int *n, int *nrhs,
              float *a, int *ia, int *ja, int *desca,
              float *b, int *ib, int *jb, int *descb,
              float *s, float *rcond, int *rank,
              float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *m;
    int ldb = (*m > *n) ? *m : *n;
    sgelss_(m, n, nrhs, a, &lda, b, &ldb, s, rcond, rank, work, lwork, info);
}
void psgelss(int *m, int *n, int *nrhs,
             float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb,
             float *s, float *rcond, int *rank,
             float *work, int *lwork, int *info) {
    psgelss_(m, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, s, rcond, rank, work, lwork, info);
}

void pdgelss_(int *m, int *n, int *nrhs,
              double *a, int *ia, int *ja, int *desca,
              double *b, int *ib, int *jb, int *descb,
              double *s, double *rcond, int *rank,
              double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *m;
    int ldb = (*m > *n) ? *m : *n;
    dgelss_(m, n, nrhs, a, &lda, b, &ldb, s, rcond, rank, work, lwork, info);
}
void pdgelss(int *m, int *n, int *nrhs,
             double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb,
             double *s, double *rcond, int *rank,
             double *work, int *lwork, int *info) {
    pdgelss_(m, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, s, rcond, rank, work, lwork, info);
}

void pcgelss_(int *m, int *n, int *nrhs,
              float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *b, int *ib, int *jb, int *descb,
              float *s, float *rcond, int *rank,
              float _Complex *work, int *lwork, float *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *m;
    int ldb = (*m > *n) ? *m : *n;
    cgelss_(m, n, nrhs, a, &lda, b, &ldb, s, rcond, rank, work, lwork, rwork, info);
}
void pcgelss(int *m, int *n, int *nrhs,
             float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb,
             float *s, float *rcond, int *rank,
             float _Complex *work, int *lwork, float *rwork, int *info) {
    pcgelss_(m, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, s, rcond, rank, work, lwork, rwork, info);
}

void pzgelss_(int *m, int *n, int *nrhs,
              double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *b, int *ib, int *jb, int *descb,
              double *s, double *rcond, int *rank,
              double _Complex *work, int *lwork, double *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *m;
    int ldb = (*m > *n) ? *m : *n;
    zgelss_(m, n, nrhs, a, &lda, b, &ldb, s, rcond, rank, work, lwork, rwork, info);
}
void pzgelss(int *m, int *n, int *nrhs,
             double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb,
             double *s, double *rcond, int *rank,
             double _Complex *work, int *lwork, double *rwork, int *info) {
    pzgelss_(m, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, s, rcond, rank, work, lwork, rwork, info);
}

/* psgelsy — rank-revealing QR LS solution */
void psgelsy_(int *m, int *n, int *nrhs,
              float *a, int *ia, int *ja, int *desca,
              float *b, int *ib, int *jb, int *descb,
              int *jpvt, float *rcond, int *rank,
              float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *m;
    int ldb = (*m > *n) ? *m : *n;
    sgelsy_(m, n, nrhs, a, &lda, b, &ldb, jpvt, rcond, rank, work, lwork, info);
}
void psgelsy(int *m, int *n, int *nrhs,
             float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb,
             int *jpvt, float *rcond, int *rank,
             float *work, int *lwork, int *info) {
    psgelsy_(m, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, jpvt, rcond, rank, work, lwork, info);
}

void pdgelsy_(int *m, int *n, int *nrhs,
              double *a, int *ia, int *ja, int *desca,
              double *b, int *ib, int *jb, int *descb,
              int *jpvt, double *rcond, int *rank,
              double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *m;
    int ldb = (*m > *n) ? *m : *n;
    dgelsy_(m, n, nrhs, a, &lda, b, &ldb, jpvt, rcond, rank, work, lwork, info);
}
void pdgelsy(int *m, int *n, int *nrhs,
             double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb,
             int *jpvt, double *rcond, int *rank,
             double *work, int *lwork, int *info) {
    pdgelsy_(m, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, jpvt, rcond, rank, work, lwork, info);
}

void pcgelsy_(int *m, int *n, int *nrhs,
              float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *b, int *ib, int *jb, int *descb,
              int *jpvt, float *rcond, int *rank,
              float _Complex *work, int *lwork, float *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *m;
    int ldb = (*m > *n) ? *m : *n;
    cgelsy_(m, n, nrhs, a, &lda, b, &ldb, jpvt, rcond, rank, work, lwork, rwork, info);
}
void pcgelsy(int *m, int *n, int *nrhs,
             float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb,
             int *jpvt, float *rcond, int *rank,
             float _Complex *work, int *lwork, float *rwork, int *info) {
    pcgelsy_(m, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, jpvt, rcond, rank, work, lwork, rwork, info);
}

void pzgelsy_(int *m, int *n, int *nrhs,
              double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *b, int *ib, int *jb, int *descb,
              int *jpvt, double *rcond, int *rank,
              double _Complex *work, int *lwork, double *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *m;
    int ldb = (*m > *n) ? *m : *n;
    zgelsy_(m, n, nrhs, a, &lda, b, &ldb, jpvt, rcond, rank, work, lwork, rwork, info);
}
void pzgelsy(int *m, int *n, int *nrhs,
             double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb,
             int *jpvt, double *rcond, int *rank,
             double _Complex *work, int *lwork, double *rwork, int *info) {
    pzgelsy_(m, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, jpvt, rcond, rank, work, lwork, rwork, info);
}

/* psgeqlf — QL factorization */
void psgeqlf_(int *m, int *n, float *a, int *ia, int *ja, int *desca,
              float *tau, float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    sgeqlf_(m, n, a, &lda, tau, work, lwork, info);
}
void psgeqlf(int *m, int *n, float *a, int *ia, int *ja, int *desca,
             float *tau, float *work, int *lwork, int *info) {
    psgeqlf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

void pdgeqlf_(int *m, int *n, double *a, int *ia, int *ja, int *desca,
              double *tau, double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    dgeqlf_(m, n, a, &lda, tau, work, lwork, info);
}
void pdgeqlf(int *m, int *n, double *a, int *ia, int *ja, int *desca,
             double *tau, double *work, int *lwork, int *info) {
    pdgeqlf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

void pcgeqlf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    cgeqlf_(m, n, a, &lda, tau, work, lwork, info);
}
void pcgeqlf(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    pcgeqlf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

void pzgeqlf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    zgeqlf_(m, n, a, &lda, tau, work, lwork, info);
}
void pzgeqlf(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    pzgeqlf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

/* psgerqf — RQ factorization */
void psgerqf_(int *m, int *n, float *a, int *ia, int *ja, int *desca,
              float *tau, float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    sgerqf_(m, n, a, &lda, tau, work, lwork, info);
}
void psgerqf(int *m, int *n, float *a, int *ia, int *ja, int *desca,
             float *tau, float *work, int *lwork, int *info) {
    psgerqf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

void pdgerqf_(int *m, int *n, double *a, int *ia, int *ja, int *desca,
              double *tau, double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    dgerqf_(m, n, a, &lda, tau, work, lwork, info);
}
void pdgerqf(int *m, int *n, double *a, int *ia, int *ja, int *desca,
             double *tau, double *work, int *lwork, int *info) {
    pdgerqf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

void pcgerqf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    cgerqf_(m, n, a, &lda, tau, work, lwork, info);
}
void pcgerqf(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    pcgerqf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

void pzgerqf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    zgerqf_(m, n, a, &lda, tau, work, lwork, info);
}
void pzgerqf(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    pzgerqf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

/* psgesdd — SVD (divide and conquer) */
void psgesdd_(const char *jobz, int *m, int *n,
              float *a, int *ia, int *ja, int *desca,
              float *s, float *u, int *iu, int *ju, int *descu,
              float *vt, int *ivt, int *jvt, int *descvt,
              float *work, int *lwork, int *iwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iu; (void)ju; (void)descu;
    (void)ivt; (void)jvt; (void)descvt;
    int lda = *m;
    int ldu = *m;
    int mn = (*m < *n) ? *m : *n;
    int ldvt = mn;
    sgesdd_(jobz, m, n, a, &lda, s, u, &ldu, vt, &ldvt, work, lwork, iwork, info);
}
void psgesdd(const char *jobz, int *m, int *n,
             float *a, int *ia, int *ja, int *desca,
             float *s, float *u, int *iu, int *ju, int *descu,
             float *vt, int *ivt, int *jvt, int *descvt,
             float *work, int *lwork, int *iwork, int *info) {
    psgesdd_(jobz, m, n, a, ia, ja, desca, s, u, iu, ju, descu,
             vt, ivt, jvt, descvt, work, lwork, iwork, info);
}

void pdgesdd_(const char *jobz, int *m, int *n,
              double *a, int *ia, int *ja, int *desca,
              double *s, double *u, int *iu, int *ju, int *descu,
              double *vt, int *ivt, int *jvt, int *descvt,
              double *work, int *lwork, int *iwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iu; (void)ju; (void)descu;
    (void)ivt; (void)jvt; (void)descvt;
    int lda = *m;
    int ldu = *m;
    int mn = (*m < *n) ? *m : *n;
    int ldvt = mn;
    dgesdd_(jobz, m, n, a, &lda, s, u, &ldu, vt, &ldvt, work, lwork, iwork, info);
}
void pdgesdd(const char *jobz, int *m, int *n,
             double *a, int *ia, int *ja, int *desca,
             double *s, double *u, int *iu, int *ju, int *descu,
             double *vt, int *ivt, int *jvt, int *descvt,
             double *work, int *lwork, int *iwork, int *info) {
    pdgesdd_(jobz, m, n, a, ia, ja, desca, s, u, iu, ju, descu,
             vt, ivt, jvt, descvt, work, lwork, iwork, info);
}

void pcgesdd_(const char *jobz, int *m, int *n,
              float _Complex *a, int *ia, int *ja, int *desca,
              float *s, float _Complex *u, int *iu, int *ju, int *descu,
              float _Complex *vt, int *ivt, int *jvt, int *descvt,
              float _Complex *work, int *lwork, float *rwork, int *iwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iu; (void)ju; (void)descu;
    (void)ivt; (void)jvt; (void)descvt;
    int lda = *m;
    int ldu = *m;
    int mn = (*m < *n) ? *m : *n;
    int ldvt = mn;
    cgesdd_(jobz, m, n, a, &lda, s, u, &ldu, vt, &ldvt, work, lwork, rwork, iwork, info);
}
void pcgesdd(const char *jobz, int *m, int *n,
             float _Complex *a, int *ia, int *ja, int *desca,
             float *s, float _Complex *u, int *iu, int *ju, int *descu,
             float _Complex *vt, int *ivt, int *jvt, int *descvt,
             float _Complex *work, int *lwork, float *rwork, int *iwork, int *info) {
    pcgesdd_(jobz, m, n, a, ia, ja, desca, s, u, iu, ju, descu,
             vt, ivt, jvt, descvt, work, lwork, rwork, iwork, info);
}

void pzgesdd_(const char *jobz, int *m, int *n,
              double _Complex *a, int *ia, int *ja, int *desca,
              double *s, double _Complex *u, int *iu, int *ju, int *descu,
              double _Complex *vt, int *ivt, int *jvt, int *descvt,
              double _Complex *work, int *lwork, double *rwork, int *iwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iu; (void)ju; (void)descu;
    (void)ivt; (void)jvt; (void)descvt;
    int lda = *m;
    int ldu = *m;
    int mn = (*m < *n) ? *m : *n;
    int ldvt = mn;
    zgesdd_(jobz, m, n, a, &lda, s, u, &ldu, vt, &ldvt, work, lwork, rwork, iwork, info);
}
void pzgesdd(const char *jobz, int *m, int *n,
             double _Complex *a, int *ia, int *ja, int *desca,
             double *s, double _Complex *u, int *iu, int *ju, int *descu,
             double _Complex *vt, int *ivt, int *jvt, int *descvt,
             double _Complex *work, int *lwork, double *rwork, int *iwork, int *info) {
    pzgesdd_(jobz, m, n, a, ia, ja, desca, s, u, iu, ju, descu,
             vt, ivt, jvt, descvt, work, lwork, rwork, iwork, info);
}

/* psgesvx — expert LU solve with equilibration */
void psgesvx_(const char *fact, const char *trans, int *n, int *nrhs,
              float *a, int *ia, int *ja, int *desca,
              float *af, int *iaf, int *jaf, int *descaf,
              int *ipiv, char *equed, float *r, float *c,
              float *b, int *ib, int *jb, int *descb,
              float *x, int *ix, int *jx, int *descx,
              float *rcond, float *ferr, float *berr,
              float *work, int *iwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iaf; (void)jaf; (void)descaf;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    int lda = *n; int ldaf = *n; int ldb = *n; int ldx = *n;
    sgesvx_(fact, trans, n, nrhs, a, &lda, af, &ldaf, ipiv,
            equed, r, c, b, &ldb, x, &ldx, rcond, ferr, berr, work, iwork, info);
}
void psgesvx(const char *fact, const char *trans, int *n, int *nrhs,
             float *a, int *ia, int *ja, int *desca,
             float *af, int *iaf, int *jaf, int *descaf,
             int *ipiv, char *equed, float *r, float *c,
             float *b, int *ib, int *jb, int *descb,
             float *x, int *ix, int *jx, int *descx,
             float *rcond, float *ferr, float *berr,
             float *work, int *iwork, int *info) {
    psgesvx_(fact, trans, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf,
             ipiv, equed, r, c, b, ib, jb, descb, x, ix, jx, descx,
             rcond, ferr, berr, work, iwork, info);
}

void pdgesvx_(const char *fact, const char *trans, int *n, int *nrhs,
              double *a, int *ia, int *ja, int *desca,
              double *af, int *iaf, int *jaf, int *descaf,
              int *ipiv, char *equed, double *r, double *c,
              double *b, int *ib, int *jb, int *descb,
              double *x, int *ix, int *jx, int *descx,
              double *rcond, double *ferr, double *berr,
              double *work, int *iwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iaf; (void)jaf; (void)descaf;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    int lda = *n; int ldaf = *n; int ldb = *n; int ldx = *n;
    dgesvx_(fact, trans, n, nrhs, a, &lda, af, &ldaf, ipiv,
            equed, r, c, b, &ldb, x, &ldx, rcond, ferr, berr, work, iwork, info);
}
void pdgesvx(const char *fact, const char *trans, int *n, int *nrhs,
             double *a, int *ia, int *ja, int *desca,
             double *af, int *iaf, int *jaf, int *descaf,
             int *ipiv, char *equed, double *r, double *c,
             double *b, int *ib, int *jb, int *descb,
             double *x, int *ix, int *jx, int *descx,
             double *rcond, double *ferr, double *berr,
             double *work, int *iwork, int *info) {
    pdgesvx_(fact, trans, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf,
             ipiv, equed, r, c, b, ib, jb, descb, x, ix, jx, descx,
             rcond, ferr, berr, work, iwork, info);
}

void pcgesvx_(const char *fact, const char *trans, int *n, int *nrhs,
              float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *af, int *iaf, int *jaf, int *descaf,
              int *ipiv, char *equed, float *r, float *c,
              float _Complex *b, int *ib, int *jb, int *descb,
              float _Complex *x, int *ix, int *jx, int *descx,
              float *rcond, float *ferr, float *berr,
              float _Complex *work, float *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iaf; (void)jaf; (void)descaf;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    int lda = *n; int ldaf = *n; int ldb = *n; int ldx = *n;
    cgesvx_(fact, trans, n, nrhs, a, &lda, af, &ldaf, ipiv,
            equed, r, c, b, &ldb, x, &ldx, rcond, ferr, berr, work, rwork, info);
}
void pcgesvx(const char *fact, const char *trans, int *n, int *nrhs,
             float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *af, int *iaf, int *jaf, int *descaf,
             int *ipiv, char *equed, float *r, float *c,
             float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *x, int *ix, int *jx, int *descx,
             float *rcond, float *ferr, float *berr,
             float _Complex *work, float *rwork, int *info) {
    pcgesvx_(fact, trans, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf,
             ipiv, equed, r, c, b, ib, jb, descb, x, ix, jx, descx,
             rcond, ferr, berr, work, rwork, info);
}

void pzgesvx_(const char *fact, const char *trans, int *n, int *nrhs,
              double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *af, int *iaf, int *jaf, int *descaf,
              int *ipiv, char *equed, double *r, double *c,
              double _Complex *b, int *ib, int *jb, int *descb,
              double _Complex *x, int *ix, int *jx, int *descx,
              double *rcond, double *ferr, double *berr,
              double _Complex *work, double *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iaf; (void)jaf; (void)descaf;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    int lda = *n; int ldaf = *n; int ldb = *n; int ldx = *n;
    zgesvx_(fact, trans, n, nrhs, a, &lda, af, &ldaf, ipiv,
            equed, r, c, b, &ldb, x, &ldx, rcond, ferr, berr, work, rwork, info);
}
void pzgesvx(const char *fact, const char *trans, int *n, int *nrhs,
             double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *af, int *iaf, int *jaf, int *descaf,
             int *ipiv, char *equed, double *r, double *c,
             double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *x, int *ix, int *jx, int *descx,
             double *rcond, double *ferr, double *berr,
             double _Complex *work, double *rwork, int *info) {
    pzgesvx_(fact, trans, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf,
             ipiv, equed, r, c, b, ib, jb, descb, x, ix, jx, descx,
             rcond, ferr, berr, work, rwork, info);
}

/* psgghrd — generalized Hessenberg reduction */
void psgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi,
              float *a, int *ia, int *ja, int *desca,
              float *b, int *ib, int *jb, int *descb,
              float *q, int *iq, int *jq, int *descq,
              float *z, int *iz, int *jz, int *descz, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)iq; (void)jq; (void)descq;
    (void)iz; (void)jz; (void)descz;
    int lda = *n; int ldb = *n; int ldq = *n; int ldz = *n;
    sgghrd_(compq, compz, n, ilo, ihi, a, &lda, b, &ldb, q, &ldq, z, &ldz, info);
}
void psgghrd(const char *compq, const char *compz, int *n, int *ilo, int *ihi,
             float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb,
             float *q, int *iq, int *jq, int *descq,
             float *z, int *iz, int *jz, int *descz, int *info) {
    psgghrd_(compq, compz, n, ilo, ihi, a, ia, ja, desca, b, ib, jb, descb,
             q, iq, jq, descq, z, iz, jz, descz, info);
}

void pdgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi,
              double *a, int *ia, int *ja, int *desca,
              double *b, int *ib, int *jb, int *descb,
              double *q, int *iq, int *jq, int *descq,
              double *z, int *iz, int *jz, int *descz, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)iq; (void)jq; (void)descq;
    (void)iz; (void)jz; (void)descz;
    int lda = *n; int ldb = *n; int ldq = *n; int ldz = *n;
    dgghrd_(compq, compz, n, ilo, ihi, a, &lda, b, &ldb, q, &ldq, z, &ldz, info);
}
void pdgghrd(const char *compq, const char *compz, int *n, int *ilo, int *ihi,
             double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb,
             double *q, int *iq, int *jq, int *descq,
             double *z, int *iz, int *jz, int *descz, int *info) {
    pdgghrd_(compq, compz, n, ilo, ihi, a, ia, ja, desca, b, ib, jb, descb,
             q, iq, jq, descq, z, iz, jz, descz, info);
}

void pcgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi,
              float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *b, int *ib, int *jb, int *descb,
              float _Complex *q, int *iq, int *jq, int *descq,
              float _Complex *z, int *iz, int *jz, int *descz, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)iq; (void)jq; (void)descq;
    (void)iz; (void)jz; (void)descz;
    int lda = *n; int ldb = *n; int ldq = *n; int ldz = *n;
    cgghrd_(compq, compz, n, ilo, ihi, a, &lda, b, &ldb, q, &ldq, z, &ldz, info);
}
void pcgghrd(const char *compq, const char *compz, int *n, int *ilo, int *ihi,
             float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *q, int *iq, int *jq, int *descq,
             float _Complex *z, int *iz, int *jz, int *descz, int *info) {
    pcgghrd_(compq, compz, n, ilo, ihi, a, ia, ja, desca, b, ib, jb, descb,
             q, iq, jq, descq, z, iz, jz, descz, info);
}

void pzgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi,
              double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *b, int *ib, int *jb, int *descb,
              double _Complex *q, int *iq, int *jq, int *descq,
              double _Complex *z, int *iz, int *jz, int *descz, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)iq; (void)jq; (void)descq;
    (void)iz; (void)jz; (void)descz;
    int lda = *n; int ldb = *n; int ldq = *n; int ldz = *n;
    zgghrd_(compq, compz, n, ilo, ihi, a, &lda, b, &ldb, q, &ldq, z, &ldz, info);
}
void pzgghrd(const char *compq, const char *compz, int *n, int *ilo, int *ihi,
             double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *q, int *iq, int *jq, int *descq,
             double _Complex *z, int *iz, int *jz, int *descz, int *info) {
    pzgghrd_(compq, compz, n, ilo, ihi, a, ia, ja, desca, b, ib, jb, descb,
             q, iq, jq, descq, z, iz, jz, descz, info);
}
"""

# ---------------------------------------------------------------------------
# Header declarations to insert before #endif /* SCALAPACK_REFERENCE_H */
# ---------------------------------------------------------------------------
HDR_DECLS = r"""
/* Batch 8: GE driver routines */
void psgebrd_(int *m, int *n, float *a, int *ia, int *ja, int *desca, float *d, float *e, float *tauq, float *taup, float *work, int *lwork, int *info);
void psgebrd(int *m, int *n, float *a, int *ia, int *ja, int *desca, float *d, float *e, float *tauq, float *taup, float *work, int *lwork, int *info);
void pdgebrd_(int *m, int *n, double *a, int *ia, int *ja, int *desca, double *d, double *e, double *tauq, double *taup, double *work, int *lwork, int *info);
void pdgebrd(int *m, int *n, double *a, int *ia, int *ja, int *desca, double *d, double *e, double *tauq, double *taup, double *work, int *lwork, int *info);
void pcgebrd_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *d, float *e, float _Complex *tauq, float _Complex *taup, float _Complex *work, int *lwork, int *info);
void pcgebrd(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *d, float *e, float _Complex *tauq, float _Complex *taup, float _Complex *work, int *lwork, int *info);
void pzgebrd_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *d, double *e, double _Complex *tauq, double _Complex *taup, double _Complex *work, int *lwork, int *info);
void pzgebrd(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *d, double *e, double _Complex *tauq, double _Complex *taup, double _Complex *work, int *lwork, int *info);
void psgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, float *a, int *ia, int *ja, int *desca, float *wr, float *wi, float *vl, int *ldvl, float *vr, int *ldvr, int *ilo, int *ihi, float *scale, float *abnrm, float *rconde, float *rcondv, float *work, int *lwork, int *iwork, int *info);
void psgeevx(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, float *a, int *ia, int *ja, int *desca, float *wr, float *wi, float *vl, int *ldvl, float *vr, int *ldvr, int *ilo, int *ihi, float *scale, float *abnrm, float *rconde, float *rcondv, float *work, int *lwork, int *iwork, int *info);
void pdgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, double *a, int *ia, int *ja, int *desca, double *wr, double *wi, double *vl, int *ldvl, double *vr, int *ldvr, int *ilo, int *ihi, double *scale, double *abnrm, double *rconde, double *rcondv, double *work, int *lwork, int *iwork, int *info);
void pdgeevx(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, double *a, int *ia, int *ja, int *desca, double *wr, double *wi, double *vl, int *ldvl, double *vr, int *ldvr, int *ilo, int *ihi, double *scale, double *abnrm, double *rconde, double *rcondv, double *work, int *lwork, int *iwork, int *info);
void pcgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *w, float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr, int *ilo, int *ihi, float *scale, float *abnrm, float *rconde, float *rcondv, float _Complex *work, int *lwork, float *rwork, int *info);
void pcgeevx(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *w, float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr, int *ilo, int *ihi, float *scale, float *abnrm, float *rconde, float *rcondv, float _Complex *work, int *lwork, float *rwork, int *info);
void pzgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *w, double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr, int *ilo, int *ihi, double *scale, double *abnrm, double *rconde, double *rcondv, double _Complex *work, int *lwork, double *rwork, int *info);
void pzgeevx(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *w, double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr, int *ilo, int *ihi, double *scale, double *abnrm, double *rconde, double *rcondv, double _Complex *work, int *lwork, double *rwork, int *info);
void psgehrd_(int *n, int *ilo, int *ihi, float *a, int *ia, int *ja, int *desca, float *tau, float *work, int *lwork, int *info);
void psgehrd(int *n, int *ilo, int *ihi, float *a, int *ia, int *ja, int *desca, float *tau, float *work, int *lwork, int *info);
void pdgehrd_(int *n, int *ilo, int *ihi, double *a, int *ia, int *ja, int *desca, double *tau, double *work, int *lwork, int *info);
void pdgehrd(int *n, int *ilo, int *ihi, double *a, int *ia, int *ja, int *desca, double *tau, double *work, int *lwork, int *info);
void pcgehrd_(int *n, int *ilo, int *ihi, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *tau, float _Complex *work, int *lwork, int *info);
void pcgehrd(int *n, int *ilo, int *ihi, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *tau, float _Complex *work, int *lwork, int *info);
void pzgehrd_(int *n, int *ilo, int *ihi, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *tau, double _Complex *work, int *lwork, int *info);
void pzgehrd(int *n, int *ilo, int *ihi, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *tau, double _Complex *work, int *lwork, int *info);
void psgelqf_(int *m, int *n, float *a, int *ia, int *ja, int *desca, float *tau, float *work, int *lwork, int *info);
void psgelqf(int *m, int *n, float *a, int *ia, int *ja, int *desca, float *tau, float *work, int *lwork, int *info);
void pdgelqf_(int *m, int *n, double *a, int *ia, int *ja, int *desca, double *tau, double *work, int *lwork, int *info);
void pdgelqf(int *m, int *n, double *a, int *ia, int *ja, int *desca, double *tau, double *work, int *lwork, int *info);
void pcgelqf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *tau, float _Complex *work, int *lwork, int *info);
void pcgelqf(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *tau, float _Complex *work, int *lwork, int *info);
void pzgelqf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *tau, double _Complex *work, int *lwork, int *info);
void pzgelqf(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *tau, double _Complex *work, int *lwork, int *info);
void psgelss_(int *m, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb, float *s, float *rcond, int *rank, float *work, int *lwork, int *info);
void psgelss(int *m, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb, float *s, float *rcond, int *rank, float *work, int *lwork, int *info);
void pdgelss_(int *m, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb, int *descb, double *s, double *rcond, int *rank, double *work, int *lwork, int *info);
void pdgelss(int *m, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb, int *descb, double *s, double *rcond, int *rank, double *work, int *lwork, int *info);
void pcgelss_(int *m, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *s, float *rcond, int *rank, float _Complex *work, int *lwork, float *rwork, int *info);
void pcgelss(int *m, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *s, float *rcond, int *rank, float _Complex *work, int *lwork, float *rwork, int *info);
void pzgelss_(int *m, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *s, double *rcond, int *rank, double _Complex *work, int *lwork, double *rwork, int *info);
void pzgelss(int *m, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *s, double *rcond, int *rank, double _Complex *work, int *lwork, double *rwork, int *info);
void psgelsy_(int *m, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb, int *jpvt, float *rcond, int *rank, float *work, int *lwork, int *info);
void psgelsy(int *m, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb, int *jpvt, float *rcond, int *rank, float *work, int *lwork, int *info);
void pdgelsy_(int *m, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb, int *descb, int *jpvt, double *rcond, int *rank, double *work, int *lwork, int *info);
void pdgelsy(int *m, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb, int *descb, int *jpvt, double *rcond, int *rank, double *work, int *lwork, int *info);
void pcgelsy_(int *m, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, int *jpvt, float *rcond, int *rank, float _Complex *work, int *lwork, float *rwork, int *info);
void pcgelsy(int *m, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, int *jpvt, float *rcond, int *rank, float _Complex *work, int *lwork, float *rwork, int *info);
void pzgelsy_(int *m, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, int *jpvt, double *rcond, int *rank, double _Complex *work, int *lwork, double *rwork, int *info);
void pzgelsy(int *m, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, int *jpvt, double *rcond, int *rank, double _Complex *work, int *lwork, double *rwork, int *info);
void psgeqlf_(int *m, int *n, float *a, int *ia, int *ja, int *desca, float *tau, float *work, int *lwork, int *info);
void psgeqlf(int *m, int *n, float *a, int *ia, int *ja, int *desca, float *tau, float *work, int *lwork, int *info);
void pdgeqlf_(int *m, int *n, double *a, int *ia, int *ja, int *desca, double *tau, double *work, int *lwork, int *info);
void pdgeqlf(int *m, int *n, double *a, int *ia, int *ja, int *desca, double *tau, double *work, int *lwork, int *info);
void pcgeqlf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *tau, float _Complex *work, int *lwork, int *info);
void pcgeqlf(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *tau, float _Complex *work, int *lwork, int *info);
void pzgeqlf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *tau, double _Complex *work, int *lwork, int *info);
void pzgeqlf(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *tau, double _Complex *work, int *lwork, int *info);
void psgerqf_(int *m, int *n, float *a, int *ia, int *ja, int *desca, float *tau, float *work, int *lwork, int *info);
void psgerqf(int *m, int *n, float *a, int *ia, int *ja, int *desca, float *tau, float *work, int *lwork, int *info);
void pdgerqf_(int *m, int *n, double *a, int *ia, int *ja, int *desca, double *tau, double *work, int *lwork, int *info);
void pdgerqf(int *m, int *n, double *a, int *ia, int *ja, int *desca, double *tau, double *work, int *lwork, int *info);
void pcgerqf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *tau, float _Complex *work, int *lwork, int *info);
void pcgerqf(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *tau, float _Complex *work, int *lwork, int *info);
void pzgerqf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *tau, double _Complex *work, int *lwork, int *info);
void pzgerqf(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *tau, double _Complex *work, int *lwork, int *info);
void psgesdd_(const char *jobz, int *m, int *n, float *a, int *ia, int *ja, int *desca, float *s, float *u, int *iu, int *ju, int *descu, float *vt, int *ivt, int *jvt, int *descvt, float *work, int *lwork, int *iwork, int *info);
void psgesdd(const char *jobz, int *m, int *n, float *a, int *ia, int *ja, int *desca, float *s, float *u, int *iu, int *ju, int *descu, float *vt, int *ivt, int *jvt, int *descvt, float *work, int *lwork, int *iwork, int *info);
void pdgesdd_(const char *jobz, int *m, int *n, double *a, int *ia, int *ja, int *desca, double *s, double *u, int *iu, int *ju, int *descu, double *vt, int *ivt, int *jvt, int *descvt, double *work, int *lwork, int *iwork, int *info);
void pdgesdd(const char *jobz, int *m, int *n, double *a, int *ia, int *ja, int *desca, double *s, double *u, int *iu, int *ju, int *descu, double *vt, int *ivt, int *jvt, int *descvt, double *work, int *lwork, int *iwork, int *info);
void pcgesdd_(const char *jobz, int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *s, float _Complex *u, int *iu, int *ju, int *descu, float _Complex *vt, int *ivt, int *jvt, int *descvt, float _Complex *work, int *lwork, float *rwork, int *iwork, int *info);
void pcgesdd(const char *jobz, int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *s, float _Complex *u, int *iu, int *ju, int *descu, float _Complex *vt, int *ivt, int *jvt, int *descvt, float _Complex *work, int *lwork, float *rwork, int *iwork, int *info);
void pzgesdd_(const char *jobz, int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *s, double _Complex *u, int *iu, int *ju, int *descu, double _Complex *vt, int *ivt, int *jvt, int *descvt, double _Complex *work, int *lwork, double *rwork, int *iwork, int *info);
void pzgesdd(const char *jobz, int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *s, double _Complex *u, int *iu, int *ju, int *descu, double _Complex *vt, int *ivt, int *jvt, int *descvt, double _Complex *work, int *lwork, double *rwork, int *iwork, int *info);
void psgesvx_(const char *fact, const char *trans, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, float *af, int *iaf, int *jaf, int *descaf, int *ipiv, char *equed, float *r, float *c, float *b, int *ib, int *jb, int *descb, float *x, int *ix, int *jx, int *descx, float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info);
void psgesvx(const char *fact, const char *trans, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, float *af, int *iaf, int *jaf, int *descaf, int *ipiv, char *equed, float *r, float *c, float *b, int *ib, int *jb, int *descb, float *x, int *ix, int *jx, int *descx, float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info);
void pdgesvx_(const char *fact, const char *trans, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, double *af, int *iaf, int *jaf, int *descaf, int *ipiv, char *equed, double *r, double *c, double *b, int *ib, int *jb, int *descb, double *x, int *ix, int *jx, int *descx, double *rcond, double *ferr, double *berr, double *work, int *iwork, int *info);
void pdgesvx(const char *fact, const char *trans, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, double *af, int *iaf, int *jaf, int *descaf, int *ipiv, char *equed, double *r, double *c, double *b, int *ib, int *jb, int *descb, double *x, int *ix, int *jx, int *descx, double *rcond, double *ferr, double *berr, double *work, int *iwork, int *info);
void pcgesvx_(const char *fact, const char *trans, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *af, int *iaf, int *jaf, int *descaf, int *ipiv, char *equed, float *r, float *c, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *x, int *ix, int *jx, int *descx, float *rcond, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void pcgesvx(const char *fact, const char *trans, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *af, int *iaf, int *jaf, int *descaf, int *ipiv, char *equed, float *r, float *c, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *x, int *ix, int *jx, int *descx, float *rcond, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void pzgesvx_(const char *fact, const char *trans, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *af, int *iaf, int *jaf, int *descaf, int *ipiv, char *equed, double *r, double *c, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *x, int *ix, int *jx, int *descx, double *rcond, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void pzgesvx(const char *fact, const char *trans, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *af, int *iaf, int *jaf, int *descaf, int *ipiv, char *equed, double *r, double *c, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *x, int *ix, int *jx, int *descx, double *rcond, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void psgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb, float *q, int *iq, int *jq, int *descq, float *z, int *iz, int *jz, int *descz, int *info);
void psgghrd(const char *compq, const char *compz, int *n, int *ilo, int *ihi, float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb, float *q, int *iq, int *jq, int *descq, float *z, int *iz, int *jz, int *descz, int *info);
void pdgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb, int *descb, double *q, int *iq, int *jq, int *descq, double *z, int *iz, int *jz, int *descz, int *info);
void pdgghrd(const char *compq, const char *compz, int *n, int *ilo, int *ihi, double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb, int *descb, double *q, int *iq, int *jq, int *descq, double *z, int *iz, int *jz, int *descz, int *info);
void pcgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *q, int *iq, int *jq, int *descq, float _Complex *z, int *iz, int *jz, int *descz, int *info);
void pcgghrd(const char *compq, const char *compz, int *n, int *ilo, int *ihi, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *q, int *iq, int *jq, int *descq, float _Complex *z, int *iz, int *jz, int *descz, int *info);
void pzgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *q, int *iq, int *jq, int *descq, double _Complex *z, int *iz, int *jz, int *descz, int *info);
void pzgghrd(const char *compq, const char *compz, int *n, int *ilo, int *ihi, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *q, int *iq, int *jq, int *descq, double _Complex *z, int *iz, int *jz, int *descz, int *info);
"""

# ---------------------------------------------------------------------------
# Patch scalapack_reference.c: insert externs before BLACS section
# ---------------------------------------------------------------------------
with open(SRC, "r", encoding="utf-8") as f:
    src_text = f.read()

BLACS_MARKER = "/* =========================================================================\n * BLACS Context Management"
assert BLACS_MARKER in src_text, "BLACS marker not found — adjust BLACS_MARKER string"
src_text = src_text.replace(BLACS_MARKER, EXTERNS + "\n" + BLACS_MARKER, 1)
with open(SRC, "w", encoding="utf-8") as f:
    f.write(src_text)
print(f"[SRC] Externs inserted. Lines now: {src_text.count(chr(10))}")

# Append implementations
with open(SRC, "a", encoding="utf-8") as f:
    f.write(IMPLS)
print(f"[SRC] Implementations appended.")

# ---------------------------------------------------------------------------
# Patch scalapack_reference.h: insert declarations before final #endif
# ---------------------------------------------------------------------------
with open(HDR, "r", encoding="utf-8") as f:
    hdr_text = f.read()

ENDIF_MARKER = "#endif /* SCALAPACK_REFERENCE_H */"
assert ENDIF_MARKER in hdr_text, "Header end marker not found"
hdr_text = hdr_text.replace(ENDIF_MARKER, HDR_DECLS + "\n" + ENDIF_MARKER, 1)
with open(HDR, "w", encoding="utf-8") as f:
    f.write(hdr_text)
print(f"[HDR] Declarations inserted. Lines now: {hdr_text.count(chr(10))}")

print("Done. Now rebuild to verify.")
