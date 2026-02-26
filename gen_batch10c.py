#!/usr/bin/env python3
"""Batch 10c: Positive-definite band/dense routines (32 functions)"""
import os
BASE = os.path.dirname(os.path.abspath(__file__))
SRC  = os.path.join(BASE, "src", "scalapack", "scalapack_reference.c")
HDR  = os.path.join(BASE, "include", "scalapack_reference.h")

EXTERNS = r"""
/* Positive-definite band/dense routines (Batch 10c) */
extern void spbsv_(const char *uplo, int *n, int *kd, int *nrhs,
                   float *ab, int *ldab, float *b, int *ldb, int *info);
extern void dpbsv_(const char *uplo, int *n, int *kd, int *nrhs,
                   double *ab, int *ldab, double *b, int *ldb, int *info);
extern void cpbsv_(const char *uplo, int *n, int *kd, int *nrhs,
                   float _Complex *ab, int *ldab, float _Complex *b, int *ldb, int *info);
extern void zpbsv_(const char *uplo, int *n, int *kd, int *nrhs,
                   double _Complex *ab, int *ldab, double _Complex *b, int *ldb, int *info);
extern void spbtrf_(const char *uplo, int *n, int *kd, float *ab, int *ldab, int *info);
extern void dpbtrf_(const char *uplo, int *n, int *kd, double *ab, int *ldab, int *info);
extern void cpbtrf_(const char *uplo, int *n, int *kd, float _Complex *ab, int *ldab, int *info);
extern void zpbtrf_(const char *uplo, int *n, int *kd, double _Complex *ab, int *ldab, int *info);
extern void spbtrs_(const char *uplo, int *n, int *kd, int *nrhs,
                    const float *ab, int *ldab, float *b, int *ldb, int *info);
extern void dpbtrs_(const char *uplo, int *n, int *kd, int *nrhs,
                    const double *ab, int *ldab, double *b, int *ldb, int *info);
extern void cpbtrs_(const char *uplo, int *n, int *kd, int *nrhs,
                    const float _Complex *ab, int *ldab, float _Complex *b, int *ldb, int *info);
extern void zpbtrs_(const char *uplo, int *n, int *kd, int *nrhs,
                    const double _Complex *ab, int *ldab, double _Complex *b, int *ldb, int *info);
extern void spocon_(const char *uplo, int *n, const float *a, int *lda,
                    float *anorm, float *rcond, float *work, int *iwork, int *info);
extern void dpocon_(const char *uplo, int *n, const double *a, int *lda,
                    double *anorm, double *rcond, double *work, int *iwork, int *info);
extern void cpocon_(const char *uplo, int *n, const float _Complex *a, int *lda,
                    float *anorm, float *rcond, float _Complex *work, float *rwork, int *info);
extern void zpocon_(const char *uplo, int *n, const double _Complex *a, int *lda,
                    double *anorm, double *rcond, double _Complex *work, double *rwork, int *info);
extern void spoequ_(int *n, const float *a, int *lda,
                    float *s, float *scond, float *amax, int *info);
extern void dpoequ_(int *n, const double *a, int *lda,
                    double *s, double *scond, double *amax, int *info);
extern void cpoequ_(int *n, const float _Complex *a, int *lda,
                    float *s, float *scond, float *amax, int *info);
extern void zpoequ_(int *n, const double _Complex *a, int *lda,
                    double *s, double *scond, double *amax, int *info);
extern void sporfs_(const char *uplo, int *n, int *nrhs,
                    const float *a, int *lda, const float *af, int *ldaf,
                    const float *b, int *ldb, float *x, int *ldx,
                    float *ferr, float *berr, float *work, int *iwork, int *info);
extern void dporfs_(const char *uplo, int *n, int *nrhs,
                    const double *a, int *lda, const double *af, int *ldaf,
                    const double *b, int *ldb, double *x, int *ldx,
                    double *ferr, double *berr, double *work, int *iwork, int *info);
extern void cporfs_(const char *uplo, int *n, int *nrhs,
                    const float _Complex *a, int *lda, const float _Complex *af, int *ldaf,
                    const float _Complex *b, int *ldb, float _Complex *x, int *ldx,
                    float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
extern void zporfs_(const char *uplo, int *n, int *nrhs,
                    const double _Complex *a, int *lda, const double _Complex *af, int *ldaf,
                    const double _Complex *b, int *ldb, double _Complex *x, int *ldx,
                    double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
extern void sposvx_(const char *fact, const char *uplo, int *n, int *nrhs,
                    float *a, int *lda, float *af, int *ldaf, char *equed,
                    float *s, float *b, int *ldb, float *x, int *ldx,
                    float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info);
extern void dposvx_(const char *fact, const char *uplo, int *n, int *nrhs,
                    double *a, int *lda, double *af, int *ldaf, char *equed,
                    double *s, double *b, int *ldb, double *x, int *ldx,
                    double *rcond, double *ferr, double *berr, double *work, int *iwork, int *info);
extern void cposvx_(const char *fact, const char *uplo, int *n, int *nrhs,
                    float _Complex *a, int *lda, float _Complex *af, int *ldaf, char *equed,
                    float *s, float _Complex *b, int *ldb, float _Complex *x, int *ldx,
                    float *rcond, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
extern void zposvx_(const char *fact, const char *uplo, int *n, int *nrhs,
                    double _Complex *a, int *lda, double _Complex *af, int *ldaf, char *equed,
                    double *s, double _Complex *b, int *ldb, double _Complex *x, int *ldx,
                    double *rcond, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
extern void spotri_(const char *uplo, int *n, float *a, int *lda, int *info);
extern void dpotri_(const char *uplo, int *n, double *a, int *lda, int *info);
extern void cpotri_(const char *uplo, int *n, float _Complex *a, int *lda, int *info);
extern void zpotri_(const char *uplo, int *n, double _Complex *a, int *lda, int *info);
"""

IMPLS = r"""
/* ========================================================================
 * Batch 10c: Positive-definite band/dense routines
 * ======================================================================== */

/* pspbsv — band Cholesky driver */
void pspbsv_(const char *uplo, int *n, int *kd, int *nrhs,
             float *ab, int *iab, int *jab, int *descab,
             float *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = *kd + 1; int ldb = *n;
    spbsv_(uplo, n, kd, nrhs, ab, &ldab, b, &ldb, info);
}
void pspbsv(const char *uplo, int *n, int *kd, int *nrhs,
            float *ab, int *iab, int *jab, int *descab,
            float *b, int *ib, int *jb, int *descb, int *info) {
    pspbsv_(uplo, n, kd, nrhs, ab, iab, jab, descab, b, ib, jb, descb, info);
}

void pdpbsv_(const char *uplo, int *n, int *kd, int *nrhs,
             double *ab, int *iab, int *jab, int *descab,
             double *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = *kd + 1; int ldb = *n;
    dpbsv_(uplo, n, kd, nrhs, ab, &ldab, b, &ldb, info);
}
void pdpbsv(const char *uplo, int *n, int *kd, int *nrhs,
            double *ab, int *iab, int *jab, int *descab,
            double *b, int *ib, int *jb, int *descb, int *info) {
    pdpbsv_(uplo, n, kd, nrhs, ab, iab, jab, descab, b, ib, jb, descb, info);
}

void pcpbsv_(const char *uplo, int *n, int *kd, int *nrhs,
             float _Complex *ab, int *iab, int *jab, int *descab,
             float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = *kd + 1; int ldb = *n;
    cpbsv_(uplo, n, kd, nrhs, ab, &ldab, b, &ldb, info);
}
void pcpbsv(const char *uplo, int *n, int *kd, int *nrhs,
            float _Complex *ab, int *iab, int *jab, int *descab,
            float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pcpbsv_(uplo, n, kd, nrhs, ab, iab, jab, descab, b, ib, jb, descb, info);
}

void pzpbsv_(const char *uplo, int *n, int *kd, int *nrhs,
             double _Complex *ab, int *iab, int *jab, int *descab,
             double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = *kd + 1; int ldb = *n;
    zpbsv_(uplo, n, kd, nrhs, ab, &ldab, b, &ldb, info);
}
void pzpbsv(const char *uplo, int *n, int *kd, int *nrhs,
            double _Complex *ab, int *iab, int *jab, int *descab,
            double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pzpbsv_(uplo, n, kd, nrhs, ab, iab, jab, descab, b, ib, jb, descb, info);
}

/* pspbtrf — band Cholesky factorization */
void pspbtrf_(const char *uplo, int *n, int *kd,
              float *ab, int *iab, int *jab, int *descab, int *info) {
    (void)iab; (void)jab; (void)descab;
    int ldab = *kd + 1;
    spbtrf_(uplo, n, kd, ab, &ldab, info);
}
void pspbtrf(const char *uplo, int *n, int *kd,
             float *ab, int *iab, int *jab, int *descab, int *info) {
    pspbtrf_(uplo, n, kd, ab, iab, jab, descab, info);
}

void pdpbtrf_(const char *uplo, int *n, int *kd,
              double *ab, int *iab, int *jab, int *descab, int *info) {
    (void)iab; (void)jab; (void)descab;
    int ldab = *kd + 1;
    dpbtrf_(uplo, n, kd, ab, &ldab, info);
}
void pdpbtrf(const char *uplo, int *n, int *kd,
             double *ab, int *iab, int *jab, int *descab, int *info) {
    pdpbtrf_(uplo, n, kd, ab, iab, jab, descab, info);
}

void pcpbtrf_(const char *uplo, int *n, int *kd,
              float _Complex *ab, int *iab, int *jab, int *descab, int *info) {
    (void)iab; (void)jab; (void)descab;
    int ldab = *kd + 1;
    cpbtrf_(uplo, n, kd, ab, &ldab, info);
}
void pcpbtrf(const char *uplo, int *n, int *kd,
             float _Complex *ab, int *iab, int *jab, int *descab, int *info) {
    pcpbtrf_(uplo, n, kd, ab, iab, jab, descab, info);
}

void pzpbtrf_(const char *uplo, int *n, int *kd,
              double _Complex *ab, int *iab, int *jab, int *descab, int *info) {
    (void)iab; (void)jab; (void)descab;
    int ldab = *kd + 1;
    zpbtrf_(uplo, n, kd, ab, &ldab, info);
}
void pzpbtrf(const char *uplo, int *n, int *kd,
             double _Complex *ab, int *iab, int *jab, int *descab, int *info) {
    pzpbtrf_(uplo, n, kd, ab, iab, jab, descab, info);
}

/* pspbtrs — band Cholesky solve */
void pspbtrs_(const char *uplo, int *n, int *kd, int *nrhs,
              float *ab, int *iab, int *jab, int *descab,
              float *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = *kd + 1; int ldb = *n;
    spbtrs_(uplo, n, kd, nrhs, ab, &ldab, b, &ldb, info);
}
void pspbtrs(const char *uplo, int *n, int *kd, int *nrhs,
             float *ab, int *iab, int *jab, int *descab,
             float *b, int *ib, int *jb, int *descb, int *info) {
    pspbtrs_(uplo, n, kd, nrhs, ab, iab, jab, descab, b, ib, jb, descb, info);
}

void pdpbtrs_(const char *uplo, int *n, int *kd, int *nrhs,
              double *ab, int *iab, int *jab, int *descab,
              double *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = *kd + 1; int ldb = *n;
    dpbtrs_(uplo, n, kd, nrhs, ab, &ldab, b, &ldb, info);
}
void pdpbtrs(const char *uplo, int *n, int *kd, int *nrhs,
             double *ab, int *iab, int *jab, int *descab,
             double *b, int *ib, int *jb, int *descb, int *info) {
    pdpbtrs_(uplo, n, kd, nrhs, ab, iab, jab, descab, b, ib, jb, descb, info);
}

void pcpbtrs_(const char *uplo, int *n, int *kd, int *nrhs,
              float _Complex *ab, int *iab, int *jab, int *descab,
              float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = *kd + 1; int ldb = *n;
    cpbtrs_(uplo, n, kd, nrhs, ab, &ldab, b, &ldb, info);
}
void pcpbtrs(const char *uplo, int *n, int *kd, int *nrhs,
             float _Complex *ab, int *iab, int *jab, int *descab,
             float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pcpbtrs_(uplo, n, kd, nrhs, ab, iab, jab, descab, b, ib, jb, descb, info);
}

void pzpbtrs_(const char *uplo, int *n, int *kd, int *nrhs,
              double _Complex *ab, int *iab, int *jab, int *descab,
              double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = *kd + 1; int ldb = *n;
    zpbtrs_(uplo, n, kd, nrhs, ab, &ldab, b, &ldb, info);
}
void pzpbtrs(const char *uplo, int *n, int *kd, int *nrhs,
             double _Complex *ab, int *iab, int *jab, int *descab,
             double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pzpbtrs_(uplo, n, kd, nrhs, ab, iab, jab, descab, b, ib, jb, descb, info);
}

/* pspocon — pos-def condition number */
void pspocon_(const char *uplo, int *n,
              const float *a, int *ia, int *ja, int *desca,
              float *anorm, float *rcond,
              float *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)lwork; (void)liwork;
    int lda = *n;
    spocon_(uplo, n, a, &lda, anorm, rcond, work, iwork, info);
}
void pspocon(const char *uplo, int *n,
             const float *a, int *ia, int *ja, int *desca,
             float *anorm, float *rcond,
             float *work, int *lwork, int *iwork, int *liwork, int *info) {
    pspocon_(uplo, n, a, ia, ja, desca, anorm, rcond, work, lwork, iwork, liwork, info);
}

void pdpocon_(const char *uplo, int *n,
              const double *a, int *ia, int *ja, int *desca,
              double *anorm, double *rcond,
              double *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)lwork; (void)liwork;
    int lda = *n;
    dpocon_(uplo, n, a, &lda, anorm, rcond, work, iwork, info);
}
void pdpocon(const char *uplo, int *n,
             const double *a, int *ia, int *ja, int *desca,
             double *anorm, double *rcond,
             double *work, int *lwork, int *iwork, int *liwork, int *info) {
    pdpocon_(uplo, n, a, ia, ja, desca, anorm, rcond, work, lwork, iwork, liwork, info);
}

void pcpocon_(const char *uplo, int *n,
              const float _Complex *a, int *ia, int *ja, int *desca,
              float *anorm, float *rcond,
              float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)lwork; (void)lrwork;
    int lda = *n;
    cpocon_(uplo, n, a, &lda, anorm, rcond, work, rwork, info);
}
void pcpocon(const char *uplo, int *n,
             const float _Complex *a, int *ia, int *ja, int *desca,
             float *anorm, float *rcond,
             float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info) {
    pcpocon_(uplo, n, a, ia, ja, desca, anorm, rcond, work, lwork, rwork, lrwork, info);
}

void pzpocon_(const char *uplo, int *n,
              const double _Complex *a, int *ia, int *ja, int *desca,
              double *anorm, double *rcond,
              double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)lwork; (void)lrwork;
    int lda = *n;
    zpocon_(uplo, n, a, &lda, anorm, rcond, work, rwork, info);
}
void pzpocon(const char *uplo, int *n,
             const double _Complex *a, int *ia, int *ja, int *desca,
             double *anorm, double *rcond,
             double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info) {
    pzpocon_(uplo, n, a, ia, ja, desca, anorm, rcond, work, lwork, rwork, lrwork, info);
}

/* pspoequ — pos-def equilibration */
void pspoequ_(int *n, const float *a, int *ia, int *ja, int *desca,
              float *s, float *scond, float *amax, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    spoequ_(n, a, &lda, s, scond, amax, info);
}
void pspoequ(int *n, const float *a, int *ia, int *ja, int *desca,
             float *s, float *scond, float *amax, int *info) {
    pspoequ_(n, a, ia, ja, desca, s, scond, amax, info);
}

void pdpoequ_(int *n, const double *a, int *ia, int *ja, int *desca,
              double *s, double *scond, double *amax, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    dpoequ_(n, a, &lda, s, scond, amax, info);
}
void pdpoequ(int *n, const double *a, int *ia, int *ja, int *desca,
             double *s, double *scond, double *amax, int *info) {
    pdpoequ_(n, a, ia, ja, desca, s, scond, amax, info);
}

void pcpoequ_(int *n, const float _Complex *a, int *ia, int *ja, int *desca,
              float *s, float *scond, float *amax, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    cpoequ_(n, a, &lda, s, scond, amax, info);
}
void pcpoequ(int *n, const float _Complex *a, int *ia, int *ja, int *desca,
             float *s, float *scond, float *amax, int *info) {
    pcpoequ_(n, a, ia, ja, desca, s, scond, amax, info);
}

void pzpoequ_(int *n, const double _Complex *a, int *ia, int *ja, int *desca,
              double *s, double *scond, double *amax, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    zpoequ_(n, a, &lda, s, scond, amax, info);
}
void pzpoequ(int *n, const double _Complex *a, int *ia, int *ja, int *desca,
             double *s, double *scond, double *amax, int *info) {
    pzpoequ_(n, a, ia, ja, desca, s, scond, amax, info);
}

/* psporfs — pos-def iterative refinement */
void psporfs_(const char *uplo, int *n, int *nrhs,
              const float *a, int *ia, int *ja, int *desca,
              const float *af, int *iaf, int *jaf, int *descaf,
              const float *b, int *ib, int *jb, int *descb,
              float *x, int *ix, int *jx, int *descx,
              float *ferr, float *berr,
              float *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iaf; (void)jaf; (void)descaf;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)liwork;
    int lda = *n; int ldaf = *n; int ldb = *n; int ldx = *n;
    sporfs_(uplo, n, nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, iwork, info);
}
void psporfs(const char *uplo, int *n, int *nrhs,
             const float *a, int *ia, int *ja, int *desca,
             const float *af, int *iaf, int *jaf, int *descaf,
             const float *b, int *ib, int *jb, int *descb,
             float *x, int *ix, int *jx, int *descx,
             float *ferr, float *berr,
             float *work, int *lwork, int *iwork, int *liwork, int *info) {
    psporfs_(uplo, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf,
             b, ib, jb, descb, x, ix, jx, descx, ferr, berr, work, lwork, iwork, liwork, info);
}

void pdporfs_(const char *uplo, int *n, int *nrhs,
              const double *a, int *ia, int *ja, int *desca,
              const double *af, int *iaf, int *jaf, int *descaf,
              const double *b, int *ib, int *jb, int *descb,
              double *x, int *ix, int *jx, int *descx,
              double *ferr, double *berr,
              double *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iaf; (void)jaf; (void)descaf;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)liwork;
    int lda = *n; int ldaf = *n; int ldb = *n; int ldx = *n;
    dporfs_(uplo, n, nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, iwork, info);
}
void pdporfs(const char *uplo, int *n, int *nrhs,
             const double *a, int *ia, int *ja, int *desca,
             const double *af, int *iaf, int *jaf, int *descaf,
             const double *b, int *ib, int *jb, int *descb,
             double *x, int *ix, int *jx, int *descx,
             double *ferr, double *berr,
             double *work, int *lwork, int *iwork, int *liwork, int *info) {
    pdporfs_(uplo, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf,
             b, ib, jb, descb, x, ix, jx, descx, ferr, berr, work, lwork, iwork, liwork, info);
}

void pcporfs_(const char *uplo, int *n, int *nrhs,
              const float _Complex *a, int *ia, int *ja, int *desca,
              const float _Complex *af, int *iaf, int *jaf, int *descaf,
              const float _Complex *b, int *ib, int *jb, int *descb,
              float _Complex *x, int *ix, int *jx, int *descx,
              float *ferr, float *berr,
              float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iaf; (void)jaf; (void)descaf;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)lrwork;
    int lda = *n; int ldaf = *n; int ldb = *n; int ldx = *n;
    cporfs_(uplo, n, nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, rwork, info);
}
void pcporfs(const char *uplo, int *n, int *nrhs,
             const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *af, int *iaf, int *jaf, int *descaf,
             const float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *x, int *ix, int *jx, int *descx,
             float *ferr, float *berr,
             float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info) {
    pcporfs_(uplo, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf,
             b, ib, jb, descb, x, ix, jx, descx, ferr, berr, work, lwork, rwork, lrwork, info);
}

void pzporfs_(const char *uplo, int *n, int *nrhs,
              const double _Complex *a, int *ia, int *ja, int *desca,
              const double _Complex *af, int *iaf, int *jaf, int *descaf,
              const double _Complex *b, int *ib, int *jb, int *descb,
              double _Complex *x, int *ix, int *jx, int *descx,
              double *ferr, double *berr,
              double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iaf; (void)jaf; (void)descaf;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)lrwork;
    int lda = *n; int ldaf = *n; int ldb = *n; int ldx = *n;
    zporfs_(uplo, n, nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, rwork, info);
}
void pzporfs(const char *uplo, int *n, int *nrhs,
             const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *af, int *iaf, int *jaf, int *descaf,
             const double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *x, int *ix, int *jx, int *descx,
             double *ferr, double *berr,
             double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info) {
    pzporfs_(uplo, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf,
             b, ib, jb, descb, x, ix, jx, descx, ferr, berr, work, lwork, rwork, lrwork, info);
}

/* psposvx — pos-def expert driver */
void psposvx_(const char *fact, const char *uplo, int *n, int *nrhs,
              float *a, int *ia, int *ja, int *desca,
              float *af, int *iaf, int *jaf, int *descaf,
              char *equed, float *s,
              float *b, int *ib, int *jb, int *descb,
              float *x, int *ix, int *jx, int *descx,
              float *rcond, float *ferr, float *berr,
              float *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iaf; (void)jaf; (void)descaf;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)liwork;
    int lda = *n; int ldaf = *n; int ldb = *n; int ldx = *n;
    sposvx_(fact, uplo, n, nrhs, a, &lda, af, &ldaf, equed, s,
            b, &ldb, x, &ldx, rcond, ferr, berr, work, iwork, info);
}
void psposvx(const char *fact, const char *uplo, int *n, int *nrhs,
             float *a, int *ia, int *ja, int *desca,
             float *af, int *iaf, int *jaf, int *descaf,
             char *equed, float *s,
             float *b, int *ib, int *jb, int *descb,
             float *x, int *ix, int *jx, int *descx,
             float *rcond, float *ferr, float *berr,
             float *work, int *lwork, int *iwork, int *liwork, int *info) {
    psposvx_(fact, uplo, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf, equed, s,
             b, ib, jb, descb, x, ix, jx, descx, rcond, ferr, berr, work, lwork, iwork, liwork, info);
}

void pdposvx_(const char *fact, const char *uplo, int *n, int *nrhs,
              double *a, int *ia, int *ja, int *desca,
              double *af, int *iaf, int *jaf, int *descaf,
              char *equed, double *s,
              double *b, int *ib, int *jb, int *descb,
              double *x, int *ix, int *jx, int *descx,
              double *rcond, double *ferr, double *berr,
              double *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iaf; (void)jaf; (void)descaf;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)liwork;
    int lda = *n; int ldaf = *n; int ldb = *n; int ldx = *n;
    dposvx_(fact, uplo, n, nrhs, a, &lda, af, &ldaf, equed, s,
            b, &ldb, x, &ldx, rcond, ferr, berr, work, iwork, info);
}
void pdposvx(const char *fact, const char *uplo, int *n, int *nrhs,
             double *a, int *ia, int *ja, int *desca,
             double *af, int *iaf, int *jaf, int *descaf,
             char *equed, double *s,
             double *b, int *ib, int *jb, int *descb,
             double *x, int *ix, int *jx, int *descx,
             double *rcond, double *ferr, double *berr,
             double *work, int *lwork, int *iwork, int *liwork, int *info) {
    pdposvx_(fact, uplo, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf, equed, s,
             b, ib, jb, descb, x, ix, jx, descx, rcond, ferr, berr, work, lwork, iwork, liwork, info);
}

void pcposvx_(const char *fact, const char *uplo, int *n, int *nrhs,
              float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *af, int *iaf, int *jaf, int *descaf,
              char *equed, float *s,
              float _Complex *b, int *ib, int *jb, int *descb,
              float _Complex *x, int *ix, int *jx, int *descx,
              float *rcond, float *ferr, float *berr,
              float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iaf; (void)jaf; (void)descaf;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)lrwork;
    int lda = *n; int ldaf = *n; int ldb = *n; int ldx = *n;
    cposvx_(fact, uplo, n, nrhs, a, &lda, af, &ldaf, equed, s,
            b, &ldb, x, &ldx, rcond, ferr, berr, work, rwork, info);
}
void pcposvx(const char *fact, const char *uplo, int *n, int *nrhs,
             float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *af, int *iaf, int *jaf, int *descaf,
             char *equed, float *s,
             float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *x, int *ix, int *jx, int *descx,
             float *rcond, float *ferr, float *berr,
             float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info) {
    pcposvx_(fact, uplo, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf, equed, s,
             b, ib, jb, descb, x, ix, jx, descx, rcond, ferr, berr, work, lwork, rwork, lrwork, info);
}

void pzposvx_(const char *fact, const char *uplo, int *n, int *nrhs,
              double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *af, int *iaf, int *jaf, int *descaf,
              char *equed, double *s,
              double _Complex *b, int *ib, int *jb, int *descb,
              double _Complex *x, int *ix, int *jx, int *descx,
              double *rcond, double *ferr, double *berr,
              double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iaf; (void)jaf; (void)descaf;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)lrwork;
    int lda = *n; int ldaf = *n; int ldb = *n; int ldx = *n;
    zposvx_(fact, uplo, n, nrhs, a, &lda, af, &ldaf, equed, s,
            b, &ldb, x, &ldx, rcond, ferr, berr, work, rwork, info);
}
void pzposvx(const char *fact, const char *uplo, int *n, int *nrhs,
             double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *af, int *iaf, int *jaf, int *descaf,
             char *equed, double *s,
             double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *x, int *ix, int *jx, int *descx,
             double *rcond, double *ferr, double *berr,
             double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info) {
    pzposvx_(fact, uplo, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf, equed, s,
             b, ib, jb, descb, x, ix, jx, descx, rcond, ferr, berr, work, lwork, rwork, lrwork, info);
}

/* pspotri — pos-def matrix inverse (after Cholesky) */
void pspotri_(const char *uplo, int *n,
              float *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    spotri_(uplo, n, a, &lda, info);
}
void pspotri(const char *uplo, int *n,
             float *a, int *ia, int *ja, int *desca, int *info) {
    pspotri_(uplo, n, a, ia, ja, desca, info);
}

void pdpotri_(const char *uplo, int *n,
              double *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    dpotri_(uplo, n, a, &lda, info);
}
void pdpotri(const char *uplo, int *n,
             double *a, int *ia, int *ja, int *desca, int *info) {
    pdpotri_(uplo, n, a, ia, ja, desca, info);
}

void pcpotri_(const char *uplo, int *n,
              float _Complex *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    cpotri_(uplo, n, a, &lda, info);
}
void pcpotri(const char *uplo, int *n,
             float _Complex *a, int *ia, int *ja, int *desca, int *info) {
    pcpotri_(uplo, n, a, ia, ja, desca, info);
}

void pzpotri_(const char *uplo, int *n,
              double _Complex *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    zpotri_(uplo, n, a, &lda, info);
}
void pzpotri(const char *uplo, int *n,
             double _Complex *a, int *ia, int *ja, int *desca, int *info) {
    pzpotri_(uplo, n, a, ia, ja, desca, info);
}
"""

HDR_DECLS = r"""
/* Batch 10c: Positive-definite band/dense routines */
void pspbsv_(const char *uplo, int *n, int *kd, int *nrhs, float *ab, int *iab, int *jab, int *descab, float *b, int *ib, int *jb, int *descb, int *info);
void pspbsv(const char *uplo, int *n, int *kd, int *nrhs, float *ab, int *iab, int *jab, int *descab, float *b, int *ib, int *jb, int *descb, int *info);
void pdpbsv_(const char *uplo, int *n, int *kd, int *nrhs, double *ab, int *iab, int *jab, int *descab, double *b, int *ib, int *jb, int *descb, int *info);
void pdpbsv(const char *uplo, int *n, int *kd, int *nrhs, double *ab, int *iab, int *jab, int *descab, double *b, int *ib, int *jb, int *descb, int *info);
void pcpbsv_(const char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *iab, int *jab, int *descab, float _Complex *b, int *ib, int *jb, int *descb, int *info);
void pcpbsv(const char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *iab, int *jab, int *descab, float _Complex *b, int *ib, int *jb, int *descb, int *info);
void pzpbsv_(const char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *iab, int *jab, int *descab, double _Complex *b, int *ib, int *jb, int *descb, int *info);
void pzpbsv(const char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *iab, int *jab, int *descab, double _Complex *b, int *ib, int *jb, int *descb, int *info);
void pspbtrf_(const char *uplo, int *n, int *kd, float *ab, int *iab, int *jab, int *descab, int *info);
void pspbtrf(const char *uplo, int *n, int *kd, float *ab, int *iab, int *jab, int *descab, int *info);
void pdpbtrf_(const char *uplo, int *n, int *kd, double *ab, int *iab, int *jab, int *descab, int *info);
void pdpbtrf(const char *uplo, int *n, int *kd, double *ab, int *iab, int *jab, int *descab, int *info);
void pcpbtrf_(const char *uplo, int *n, int *kd, float _Complex *ab, int *iab, int *jab, int *descab, int *info);
void pcpbtrf(const char *uplo, int *n, int *kd, float _Complex *ab, int *iab, int *jab, int *descab, int *info);
void pzpbtrf_(const char *uplo, int *n, int *kd, double _Complex *ab, int *iab, int *jab, int *descab, int *info);
void pzpbtrf(const char *uplo, int *n, int *kd, double _Complex *ab, int *iab, int *jab, int *descab, int *info);
void pspbtrs_(const char *uplo, int *n, int *kd, int *nrhs, float *ab, int *iab, int *jab, int *descab, float *b, int *ib, int *jb, int *descb, int *info);
void pspbtrs(const char *uplo, int *n, int *kd, int *nrhs, float *ab, int *iab, int *jab, int *descab, float *b, int *ib, int *jb, int *descb, int *info);
void pdpbtrs_(const char *uplo, int *n, int *kd, int *nrhs, double *ab, int *iab, int *jab, int *descab, double *b, int *ib, int *jb, int *descb, int *info);
void pdpbtrs(const char *uplo, int *n, int *kd, int *nrhs, double *ab, int *iab, int *jab, int *descab, double *b, int *ib, int *jb, int *descb, int *info);
void pcpbtrs_(const char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *iab, int *jab, int *descab, float _Complex *b, int *ib, int *jb, int *descb, int *info);
void pcpbtrs(const char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *iab, int *jab, int *descab, float _Complex *b, int *ib, int *jb, int *descb, int *info);
void pzpbtrs_(const char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *iab, int *jab, int *descab, double _Complex *b, int *ib, int *jb, int *descb, int *info);
void pzpbtrs(const char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *iab, int *jab, int *descab, double _Complex *b, int *ib, int *jb, int *descb, int *info);
void pspocon_(const char *uplo, int *n, const float *a, int *ia, int *ja, int *desca, float *anorm, float *rcond, float *work, int *lwork, int *iwork, int *liwork, int *info);
void pspocon(const char *uplo, int *n, const float *a, int *ia, int *ja, int *desca, float *anorm, float *rcond, float *work, int *lwork, int *iwork, int *liwork, int *info);
void pdpocon_(const char *uplo, int *n, const double *a, int *ia, int *ja, int *desca, double *anorm, double *rcond, double *work, int *lwork, int *iwork, int *liwork, int *info);
void pdpocon(const char *uplo, int *n, const double *a, int *ia, int *ja, int *desca, double *anorm, double *rcond, double *work, int *lwork, int *iwork, int *liwork, int *info);
void pcpocon_(const char *uplo, int *n, const float _Complex *a, int *ia, int *ja, int *desca, float *anorm, float *rcond, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);
void pcpocon(const char *uplo, int *n, const float _Complex *a, int *ia, int *ja, int *desca, float *anorm, float *rcond, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);
void pzpocon_(const char *uplo, int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *anorm, double *rcond, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);
void pzpocon(const char *uplo, int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *anorm, double *rcond, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);
void pspoequ_(int *n, const float *a, int *ia, int *ja, int *desca, float *s, float *scond, float *amax, int *info);
void pspoequ(int *n, const float *a, int *ia, int *ja, int *desca, float *s, float *scond, float *amax, int *info);
void pdpoequ_(int *n, const double *a, int *ia, int *ja, int *desca, double *s, double *scond, double *amax, int *info);
void pdpoequ(int *n, const double *a, int *ia, int *ja, int *desca, double *s, double *scond, double *amax, int *info);
void pcpoequ_(int *n, const float _Complex *a, int *ia, int *ja, int *desca, float *s, float *scond, float *amax, int *info);
void pcpoequ(int *n, const float _Complex *a, int *ia, int *ja, int *desca, float *s, float *scond, float *amax, int *info);
void pzpoequ_(int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *s, double *scond, double *amax, int *info);
void pzpoequ(int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *s, double *scond, double *amax, int *info);
void psporfs_(const char *uplo, int *n, int *nrhs, const float *a, int *ia, int *ja, int *desca, const float *af, int *iaf, int *jaf, int *descaf, const float *b, int *ib, int *jb, int *descb, float *x, int *ix, int *jx, int *descx, float *ferr, float *berr, float *work, int *lwork, int *iwork, int *liwork, int *info);
void psporfs(const char *uplo, int *n, int *nrhs, const float *a, int *ia, int *ja, int *desca, const float *af, int *iaf, int *jaf, int *descaf, const float *b, int *ib, int *jb, int *descb, float *x, int *ix, int *jx, int *descx, float *ferr, float *berr, float *work, int *lwork, int *iwork, int *liwork, int *info);
void pdporfs_(const char *uplo, int *n, int *nrhs, const double *a, int *ia, int *ja, int *desca, const double *af, int *iaf, int *jaf, int *descaf, const double *b, int *ib, int *jb, int *descb, double *x, int *ix, int *jx, int *descx, double *ferr, double *berr, double *work, int *lwork, int *iwork, int *liwork, int *info);
void pdporfs(const char *uplo, int *n, int *nrhs, const double *a, int *ia, int *ja, int *desca, const double *af, int *iaf, int *jaf, int *descaf, const double *b, int *ib, int *jb, int *descb, double *x, int *ix, int *jx, int *descx, double *ferr, double *berr, double *work, int *lwork, int *iwork, int *liwork, int *info);
void pcporfs_(const char *uplo, int *n, int *nrhs, const float _Complex *a, int *ia, int *ja, int *desca, const float _Complex *af, int *iaf, int *jaf, int *descaf, const float _Complex *b, int *ib, int *jb, int *descb, float _Complex *x, int *ix, int *jx, int *descx, float *ferr, float *berr, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);
void pcporfs(const char *uplo, int *n, int *nrhs, const float _Complex *a, int *ia, int *ja, int *desca, const float _Complex *af, int *iaf, int *jaf, int *descaf, const float _Complex *b, int *ib, int *jb, int *descb, float _Complex *x, int *ix, int *jx, int *descx, float *ferr, float *berr, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);
void pzporfs_(const char *uplo, int *n, int *nrhs, const double _Complex *a, int *ia, int *ja, int *desca, const double _Complex *af, int *iaf, int *jaf, int *descaf, const double _Complex *b, int *ib, int *jb, int *descb, double _Complex *x, int *ix, int *jx, int *descx, double *ferr, double *berr, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);
void pzporfs(const char *uplo, int *n, int *nrhs, const double _Complex *a, int *ia, int *ja, int *desca, const double _Complex *af, int *iaf, int *jaf, int *descaf, const double _Complex *b, int *ib, int *jb, int *descb, double _Complex *x, int *ix, int *jx, int *descx, double *ferr, double *berr, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);
void psposvx_(const char *fact, const char *uplo, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, float *af, int *iaf, int *jaf, int *descaf, char *equed, float *s, float *b, int *ib, int *jb, int *descb, float *x, int *ix, int *jx, int *descx, float *rcond, float *ferr, float *berr, float *work, int *lwork, int *iwork, int *liwork, int *info);
void psposvx(const char *fact, const char *uplo, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, float *af, int *iaf, int *jaf, int *descaf, char *equed, float *s, float *b, int *ib, int *jb, int *descb, float *x, int *ix, int *jx, int *descx, float *rcond, float *ferr, float *berr, float *work, int *lwork, int *iwork, int *liwork, int *info);
void pdposvx_(const char *fact, const char *uplo, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, double *af, int *iaf, int *jaf, int *descaf, char *equed, double *s, double *b, int *ib, int *jb, int *descb, double *x, int *ix, int *jx, int *descx, double *rcond, double *ferr, double *berr, double *work, int *lwork, int *iwork, int *liwork, int *info);
void pdposvx(const char *fact, const char *uplo, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, double *af, int *iaf, int *jaf, int *descaf, char *equed, double *s, double *b, int *ib, int *jb, int *descb, double *x, int *ix, int *jx, int *descx, double *rcond, double *ferr, double *berr, double *work, int *lwork, int *iwork, int *liwork, int *info);
void pcposvx_(const char *fact, const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *af, int *iaf, int *jaf, int *descaf, char *equed, float *s, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *x, int *ix, int *jx, int *descx, float *rcond, float *ferr, float *berr, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);
void pcposvx(const char *fact, const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *af, int *iaf, int *jaf, int *descaf, char *equed, float *s, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *x, int *ix, int *jx, int *descx, float *rcond, float *ferr, float *berr, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);
void pzposvx_(const char *fact, const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *af, int *iaf, int *jaf, int *descaf, char *equed, double *s, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *x, int *ix, int *jx, int *descx, double *rcond, double *ferr, double *berr, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);
void pzposvx(const char *fact, const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *af, int *iaf, int *jaf, int *descaf, char *equed, double *s, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *x, int *ix, int *jx, int *descx, double *rcond, double *ferr, double *berr, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);
void pspotri_(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, int *info);
void pspotri(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, int *info);
void pdpotri_(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, int *info);
void pdpotri(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, int *info);
void pcpotri_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *info);
void pcpotri(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *info);
void pzpotri_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *info);
void pzpotri(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *info);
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
