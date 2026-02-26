#!/usr/bin/env python3
"""Batch 10a: Sym/Herm equilibration + eigenvalue routines (20 functions)"""
import os
BASE = os.path.dirname(os.path.abspath(__file__))
SRC  = os.path.join(BASE, "src", "scalapack", "scalapack_reference.c")
HDR  = os.path.join(BASE, "include", "scalapack_reference.h")

EXTERNS = r"""
/* Sym/Herm equilibration + eigenvalue routines (Batch 10a) */
extern void ssyequb_(const char *uplo, int *n, const float *a, int *lda,
                     float *s, float *scond, float *amax, float *work, int *info);
extern void dsyequb_(const char *uplo, int *n, const double *a, int *lda,
                     double *s, double *scond, double *amax, double *work, int *info);
extern void cheequb_(const char *uplo, int *n, const float _Complex *a, int *lda,
                     float *s, float *scond, float *amax, float _Complex *work, int *info);
extern void zheequb_(const char *uplo, int *n, const double _Complex *a, int *lda,
                     double *s, double *scond, double *amax, double _Complex *work, int *info);
extern void ssyevd_(const char *jobz, const char *uplo, int *n,
                    float *a, int *lda, float *w,
                    float *work, int *lwork, int *iwork, int *liwork, int *info);
extern void dsyevd_(const char *jobz, const char *uplo, int *n,
                    double *a, int *lda, double *w,
                    double *work, int *lwork, int *iwork, int *liwork, int *info);
extern void cheevd_(const char *jobz, const char *uplo, int *n,
                    float _Complex *a, int *lda, float *w,
                    float _Complex *work, int *lwork, float *rwork, int *lrwork,
                    int *iwork, int *liwork, int *info);
extern void zheevd_(const char *jobz, const char *uplo, int *n,
                    double _Complex *a, int *lda, double *w,
                    double _Complex *work, int *lwork, double *rwork, int *lrwork,
                    int *iwork, int *liwork, int *info);
extern void ssyevx_(const char *jobz, const char *range, const char *uplo,
                    int *n, float *a, int *lda, float *vl, float *vu,
                    int *il, int *iu, float *abstol, int *m, float *w,
                    float *z, int *ldz, float *work, int *lwork,
                    int *iwork, int *ifail, int *info);
extern void dsyevx_(const char *jobz, const char *range, const char *uplo,
                    int *n, double *a, int *lda, double *vl, double *vu,
                    int *il, int *iu, double *abstol, int *m, double *w,
                    double *z, int *ldz, double *work, int *lwork,
                    int *iwork, int *ifail, int *info);
extern void cheevx_(const char *jobz, const char *range, const char *uplo,
                    int *n, float _Complex *a, int *lda, float *vl, float *vu,
                    int *il, int *iu, float *abstol, int *m, float *w,
                    float _Complex *z, int *ldz, float _Complex *work, int *lwork,
                    float *rwork, int *iwork, int *ifail, int *info);
extern void zheevx_(const char *jobz, const char *range, const char *uplo,
                    int *n, double _Complex *a, int *lda, double *vl, double *vu,
                    int *il, int *iu, double *abstol, int *m, double *w,
                    double _Complex *z, int *ldz, double _Complex *work, int *lwork,
                    double *rwork, int *iwork, int *ifail, int *info);
extern void ssygst_(int *itype, const char *uplo, int *n,
                    float *a, int *lda, const float *b, int *ldb, int *info);
extern void dsygst_(int *itype, const char *uplo, int *n,
                    double *a, int *lda, const double *b, int *ldb, int *info);
extern void chegst_(int *itype, const char *uplo, int *n,
                    float _Complex *a, int *lda, const float _Complex *b, int *ldb, int *info);
extern void zhegst_(int *itype, const char *uplo, int *n,
                    double _Complex *a, int *lda, const double _Complex *b, int *ldb, int *info);
extern void ssygv_(int *itype, const char *jobz, const char *uplo, int *n,
                   float *a, int *lda, float *b, int *ldb,
                   float *w, float *work, int *lwork, int *info);
extern void dsygv_(int *itype, const char *jobz, const char *uplo, int *n,
                   double *a, int *lda, double *b, int *ldb,
                   double *w, double *work, int *lwork, int *info);
extern void chegv_(int *itype, const char *jobz, const char *uplo, int *n,
                   float _Complex *a, int *lda, float _Complex *b, int *ldb,
                   float *w, float _Complex *work, int *lwork, float *rwork, int *info);
extern void zhegv_(int *itype, const char *jobz, const char *uplo, int *n,
                   double _Complex *a, int *lda, double _Complex *b, int *ldb,
                   double *w, double _Complex *work, int *lwork, double *rwork, int *info);
"""

IMPLS = r"""
/* ========================================================================
 * Batch 10a: Sym/Herm equilibration + eigenvalue routines
 * ======================================================================== */

/* pssyequb — symmetric equilibration scaling */
void pssyequb_(const char *uplo, int *n,
               const float *a, int *ia, int *ja, int *desca,
               float *s, float *scond, float *amax, float *work, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    ssyequb_(uplo, n, a, &lda, s, scond, amax, work, info);
}
void pssyequb(const char *uplo, int *n, const float *a, int *ia, int *ja, int *desca,
              float *s, float *scond, float *amax, float *work, int *info) {
    pssyequb_(uplo, n, a, ia, ja, desca, s, scond, amax, work, info);
}

void pdsyequb_(const char *uplo, int *n,
               const double *a, int *ia, int *ja, int *desca,
               double *s, double *scond, double *amax, double *work, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    dsyequb_(uplo, n, a, &lda, s, scond, amax, work, info);
}
void pdsyequb(const char *uplo, int *n, const double *a, int *ia, int *ja, int *desca,
              double *s, double *scond, double *amax, double *work, int *info) {
    pdsyequb_(uplo, n, a, ia, ja, desca, s, scond, amax, work, info);
}

void pcheequb_(const char *uplo, int *n,
               const float _Complex *a, int *ia, int *ja, int *desca,
               float *s, float *scond, float *amax, float _Complex *work, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    cheequb_(uplo, n, a, &lda, s, scond, amax, work, info);
}
void pcheequb(const char *uplo, int *n, const float _Complex *a, int *ia, int *ja, int *desca,
              float *s, float *scond, float *amax, float _Complex *work, int *info) {
    pcheequb_(uplo, n, a, ia, ja, desca, s, scond, amax, work, info);
}

void pzheequb_(const char *uplo, int *n,
               const double _Complex *a, int *ia, int *ja, int *desca,
               double *s, double *scond, double *amax, double _Complex *work, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    zheequb_(uplo, n, a, &lda, s, scond, amax, work, info);
}
void pzheequb(const char *uplo, int *n, const double _Complex *a, int *ia, int *ja, int *desca,
              double *s, double *scond, double *amax, double _Complex *work, int *info) {
    pzheequb_(uplo, n, a, ia, ja, desca, s, scond, amax, work, info);
}

/* pssyevd — symmetric eigenvalue (divide-and-conquer) */
void pssyevd_(const char *jobz, const char *uplo, int *n,
              float *a, int *ia, int *ja, int *desca,
              float *w, float *z, int *iz, int *jz, int *descz,
              float *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)z; (void)iz; (void)jz; (void)descz;
    int lda = *n;
    ssyevd_(jobz, uplo, n, a, &lda, w, work, lwork, iwork, liwork, info);
}
void pssyevd(const char *jobz, const char *uplo, int *n,
             float *a, int *ia, int *ja, int *desca,
             float *w, float *z, int *iz, int *jz, int *descz,
             float *work, int *lwork, int *iwork, int *liwork, int *info) {
    pssyevd_(jobz, uplo, n, a, ia, ja, desca, w, z, iz, jz, descz, work, lwork, iwork, liwork, info);
}

void pdsyevd_(const char *jobz, const char *uplo, int *n,
              double *a, int *ia, int *ja, int *desca,
              double *w, double *z, int *iz, int *jz, int *descz,
              double *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)z; (void)iz; (void)jz; (void)descz;
    int lda = *n;
    dsyevd_(jobz, uplo, n, a, &lda, w, work, lwork, iwork, liwork, info);
}
void pdsyevd(const char *jobz, const char *uplo, int *n,
             double *a, int *ia, int *ja, int *desca,
             double *w, double *z, int *iz, int *jz, int *descz,
             double *work, int *lwork, int *iwork, int *liwork, int *info) {
    pdsyevd_(jobz, uplo, n, a, ia, ja, desca, w, z, iz, jz, descz, work, lwork, iwork, liwork, info);
}

void pcheevd_(const char *jobz, const char *uplo, int *n,
              float _Complex *a, int *ia, int *ja, int *desca,
              float *w, float _Complex *z, int *iz, int *jz, int *descz,
              float _Complex *work, int *lwork, float *rwork, int *lrwork,
              int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)z; (void)iz; (void)jz; (void)descz;
    int lda = *n;
    cheevd_(jobz, uplo, n, a, &lda, w, work, lwork, rwork, lrwork, iwork, liwork, info);
}
void pcheevd(const char *jobz, const char *uplo, int *n,
             float _Complex *a, int *ia, int *ja, int *desca,
             float *w, float _Complex *z, int *iz, int *jz, int *descz,
             float _Complex *work, int *lwork, float *rwork, int *lrwork,
             int *iwork, int *liwork, int *info) {
    pcheevd_(jobz, uplo, n, a, ia, ja, desca, w, z, iz, jz, descz, work, lwork, rwork, lrwork, iwork, liwork, info);
}

void pzheevd_(const char *jobz, const char *uplo, int *n,
              double _Complex *a, int *ia, int *ja, int *desca,
              double *w, double _Complex *z, int *iz, int *jz, int *descz,
              double _Complex *work, int *lwork, double *rwork, int *lrwork,
              int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)z; (void)iz; (void)jz; (void)descz;
    int lda = *n;
    zheevd_(jobz, uplo, n, a, &lda, w, work, lwork, rwork, lrwork, iwork, liwork, info);
}
void pzheevd(const char *jobz, const char *uplo, int *n,
             double _Complex *a, int *ia, int *ja, int *desca,
             double *w, double _Complex *z, int *iz, int *jz, int *descz,
             double _Complex *work, int *lwork, double *rwork, int *lrwork,
             int *iwork, int *liwork, int *info) {
    pzheevd_(jobz, uplo, n, a, ia, ja, desca, w, z, iz, jz, descz, work, lwork, rwork, lrwork, iwork, liwork, info);
}

/* pssyevx — symmetric eigenvalue (expert, range selection) */
void pssyevx_(const char *jobz, const char *range, const char *uplo, int *n,
              float *a, int *ia, int *ja, int *desca,
              float *vl, float *vu, int *il, int *iu, float *abstol,
              int *m, int *nz, float *w, float *orfac,
              float *z, int *iz, int *jz, int *descz,
              float *work, int *lwork, int *iwork, int *liwork,
              int *ifail, int *iclustr, float *gap, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)nz; (void)orfac; (void)z; (void)iz; (void)jz; (void)descz;
    (void)iclustr; (void)gap; (void)liwork;
    int lda = *n; int ldz = *n;
    ssyevx_(jobz, range, uplo, n, a, &lda, vl, vu, il, iu, abstol, m, w,
            z, &ldz, work, lwork, iwork, ifail, info);
}
void pssyevx(const char *jobz, const char *range, const char *uplo, int *n,
             float *a, int *ia, int *ja, int *desca,
             float *vl, float *vu, int *il, int *iu, float *abstol,
             int *m, int *nz, float *w, float *orfac,
             float *z, int *iz, int *jz, int *descz,
             float *work, int *lwork, int *iwork, int *liwork,
             int *ifail, int *iclustr, float *gap, int *info) {
    pssyevx_(jobz, range, uplo, n, a, ia, ja, desca, vl, vu, il, iu, abstol,
             m, nz, w, orfac, z, iz, jz, descz, work, lwork, iwork, liwork, ifail, iclustr, gap, info);
}

void pdsyevx_(const char *jobz, const char *range, const char *uplo, int *n,
              double *a, int *ia, int *ja, int *desca,
              double *vl, double *vu, int *il, int *iu, double *abstol,
              int *m, int *nz, double *w, double *orfac,
              double *z, int *iz, int *jz, int *descz,
              double *work, int *lwork, int *iwork, int *liwork,
              int *ifail, int *iclustr, double *gap, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)nz; (void)orfac; (void)z; (void)iz; (void)jz; (void)descz;
    (void)iclustr; (void)gap; (void)liwork;
    int lda = *n; int ldz = *n;
    dsyevx_(jobz, range, uplo, n, a, &lda, vl, vu, il, iu, abstol, m, w,
            z, &ldz, work, lwork, iwork, ifail, info);
}
void pdsyevx(const char *jobz, const char *range, const char *uplo, int *n,
             double *a, int *ia, int *ja, int *desca,
             double *vl, double *vu, int *il, int *iu, double *abstol,
             int *m, int *nz, double *w, double *orfac,
             double *z, int *iz, int *jz, int *descz,
             double *work, int *lwork, int *iwork, int *liwork,
             int *ifail, int *iclustr, double *gap, int *info) {
    pdsyevx_(jobz, range, uplo, n, a, ia, ja, desca, vl, vu, il, iu, abstol,
             m, nz, w, orfac, z, iz, jz, descz, work, lwork, iwork, liwork, ifail, iclustr, gap, info);
}

void pcheevx_(const char *jobz, const char *range, const char *uplo, int *n,
              float _Complex *a, int *ia, int *ja, int *desca,
              float *vl, float *vu, int *il, int *iu, float *abstol,
              int *m, int *nz, float *w, float *orfac,
              float _Complex *z, int *iz, int *jz, int *descz,
              float _Complex *work, int *lwork, float *rwork, int *lrwork,
              int *iwork, int *liwork, int *ifail, int *iclustr, float *gap, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)nz; (void)orfac; (void)z; (void)iz; (void)jz; (void)descz;
    (void)iclustr; (void)gap; (void)lrwork; (void)liwork;
    int lda = *n; int ldz = *n;
    cheevx_(jobz, range, uplo, n, a, &lda, vl, vu, il, iu, abstol, m, w,
            z, &ldz, work, lwork, rwork, iwork, ifail, info);
}
void pcheevx(const char *jobz, const char *range, const char *uplo, int *n,
             float _Complex *a, int *ia, int *ja, int *desca,
             float *vl, float *vu, int *il, int *iu, float *abstol,
             int *m, int *nz, float *w, float *orfac,
             float _Complex *z, int *iz, int *jz, int *descz,
             float _Complex *work, int *lwork, float *rwork, int *lrwork,
             int *iwork, int *liwork, int *ifail, int *iclustr, float *gap, int *info) {
    pcheevx_(jobz, range, uplo, n, a, ia, ja, desca, vl, vu, il, iu, abstol,
             m, nz, w, orfac, z, iz, jz, descz, work, lwork, rwork, lrwork, iwork, liwork, ifail, iclustr, gap, info);
}

void pzheevx_(const char *jobz, const char *range, const char *uplo, int *n,
              double _Complex *a, int *ia, int *ja, int *desca,
              double *vl, double *vu, int *il, int *iu, double *abstol,
              int *m, int *nz, double *w, double *orfac,
              double _Complex *z, int *iz, int *jz, int *descz,
              double _Complex *work, int *lwork, double *rwork, int *lrwork,
              int *iwork, int *liwork, int *ifail, int *iclustr, double *gap, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)nz; (void)orfac; (void)z; (void)iz; (void)jz; (void)descz;
    (void)iclustr; (void)gap; (void)lrwork; (void)liwork;
    int lda = *n; int ldz = *n;
    zheevx_(jobz, range, uplo, n, a, &lda, vl, vu, il, iu, abstol, m, w,
            z, &ldz, work, lwork, rwork, iwork, ifail, info);
}
void pzheevx(const char *jobz, const char *range, const char *uplo, int *n,
             double _Complex *a, int *ia, int *ja, int *desca,
             double *vl, double *vu, int *il, int *iu, double *abstol,
             int *m, int *nz, double *w, double *orfac,
             double _Complex *z, int *iz, int *jz, int *descz,
             double _Complex *work, int *lwork, double *rwork, int *lrwork,
             int *iwork, int *liwork, int *ifail, int *iclustr, double *gap, int *info) {
    pzheevx_(jobz, range, uplo, n, a, ia, ja, desca, vl, vu, il, iu, abstol,
             m, nz, w, orfac, z, iz, jz, descz, work, lwork, rwork, lrwork, iwork, liwork, ifail, iclustr, gap, info);
}

/* pssygst — reduce generalized symmetric eigenproblem to standard */
void pssygst_(int *itype, const char *uplo, int *n,
              float *a, int *ia, int *ja, int *desca,
              float *b, int *ib, int *jb, int *descb,
              float *scale, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)scale;
    int lda = *n; int ldb = *n;
    ssygst_(itype, uplo, n, a, &lda, b, &ldb, info);
}
void pssygst(int *itype, const char *uplo, int *n,
             float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb,
             float *scale, int *info) {
    pssygst_(itype, uplo, n, a, ia, ja, desca, b, ib, jb, descb, scale, info);
}

void pdsygst_(int *itype, const char *uplo, int *n,
              double *a, int *ia, int *ja, int *desca,
              double *b, int *ib, int *jb, int *descb,
              double *scale, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)scale;
    int lda = *n; int ldb = *n;
    dsygst_(itype, uplo, n, a, &lda, b, &ldb, info);
}
void pdsygst(int *itype, const char *uplo, int *n,
             double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb,
             double *scale, int *info) {
    pdsygst_(itype, uplo, n, a, ia, ja, desca, b, ib, jb, descb, scale, info);
}

void pchegst_(int *itype, const char *uplo, int *n,
              float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *b, int *ib, int *jb, int *descb,
              float *scale, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)scale;
    int lda = *n; int ldb = *n;
    chegst_(itype, uplo, n, a, &lda, b, &ldb, info);
}
void pchegst(int *itype, const char *uplo, int *n,
             float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb,
             float *scale, int *info) {
    pchegst_(itype, uplo, n, a, ia, ja, desca, b, ib, jb, descb, scale, info);
}

void pzhegst_(int *itype, const char *uplo, int *n,
              double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *b, int *ib, int *jb, int *descb,
              double *scale, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)scale;
    int lda = *n; int ldb = *n;
    zhegst_(itype, uplo, n, a, &lda, b, &ldb, info);
}
void pzhegst(int *itype, const char *uplo, int *n,
             double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb,
             double *scale, int *info) {
    pzhegst_(itype, uplo, n, a, ia, ja, desca, b, ib, jb, descb, scale, info);
}

/* pssygv — generalized symmetric eigenvalue problem */
void pssygv_(int *itype, const char *jobz, const char *uplo, int *n,
             float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb,
             float *w, float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    ssygv_(itype, jobz, uplo, n, a, &lda, b, &ldb, w, work, lwork, info);
}
void pssygv(int *itype, const char *jobz, const char *uplo, int *n,
            float *a, int *ia, int *ja, int *desca,
            float *b, int *ib, int *jb, int *descb,
            float *w, float *work, int *lwork, int *info) {
    pssygv_(itype, jobz, uplo, n, a, ia, ja, desca, b, ib, jb, descb, w, work, lwork, info);
}

void pdsygv_(int *itype, const char *jobz, const char *uplo, int *n,
             double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb,
             double *w, double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    dsygv_(itype, jobz, uplo, n, a, &lda, b, &ldb, w, work, lwork, info);
}
void pdsygv(int *itype, const char *jobz, const char *uplo, int *n,
            double *a, int *ia, int *ja, int *desca,
            double *b, int *ib, int *jb, int *descb,
            double *w, double *work, int *lwork, int *info) {
    pdsygv_(itype, jobz, uplo, n, a, ia, ja, desca, b, ib, jb, descb, w, work, lwork, info);
}

void pchegv_(int *itype, const char *jobz, const char *uplo, int *n,
             float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb,
             float *w, float _Complex *work, int *lwork, float *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    chegv_(itype, jobz, uplo, n, a, &lda, b, &ldb, w, work, lwork, rwork, info);
}
void pchegv(int *itype, const char *jobz, const char *uplo, int *n,
            float _Complex *a, int *ia, int *ja, int *desca,
            float _Complex *b, int *ib, int *jb, int *descb,
            float *w, float _Complex *work, int *lwork, float *rwork, int *info) {
    pchegv_(itype, jobz, uplo, n, a, ia, ja, desca, b, ib, jb, descb, w, work, lwork, rwork, info);
}

void pzhegv_(int *itype, const char *jobz, const char *uplo, int *n,
             double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb,
             double *w, double _Complex *work, int *lwork, double *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    zhegv_(itype, jobz, uplo, n, a, &lda, b, &ldb, w, work, lwork, rwork, info);
}
void pzhegv(int *itype, const char *jobz, const char *uplo, int *n,
            double _Complex *a, int *ia, int *ja, int *desca,
            double _Complex *b, int *ib, int *jb, int *descb,
            double *w, double _Complex *work, int *lwork, double *rwork, int *info) {
    pzhegv_(itype, jobz, uplo, n, a, ia, ja, desca, b, ib, jb, descb, w, work, lwork, rwork, info);
}
"""

HDR_DECLS = r"""
/* Batch 10a: Sym/Herm equilibration + eigenvalue routines */
void pssyequb_(const char *uplo, int *n, const float *a, int *ia, int *ja, int *desca, float *s, float *scond, float *amax, float *work, int *info);
void pssyequb(const char *uplo, int *n, const float *a, int *ia, int *ja, int *desca, float *s, float *scond, float *amax, float *work, int *info);
void pdsyequb_(const char *uplo, int *n, const double *a, int *ia, int *ja, int *desca, double *s, double *scond, double *amax, double *work, int *info);
void pdsyequb(const char *uplo, int *n, const double *a, int *ia, int *ja, int *desca, double *s, double *scond, double *amax, double *work, int *info);
void pcheequb_(const char *uplo, int *n, const float _Complex *a, int *ia, int *ja, int *desca, float *s, float *scond, float *amax, float _Complex *work, int *info);
void pcheequb(const char *uplo, int *n, const float _Complex *a, int *ia, int *ja, int *desca, float *s, float *scond, float *amax, float _Complex *work, int *info);
void pzheequb_(const char *uplo, int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *s, double *scond, double *amax, double _Complex *work, int *info);
void pzheequb(const char *uplo, int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *s, double *scond, double *amax, double _Complex *work, int *info);
void pssyevd_(const char *jobz, const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, float *w, float *z, int *iz, int *jz, int *descz, float *work, int *lwork, int *iwork, int *liwork, int *info);
void pssyevd(const char *jobz, const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, float *w, float *z, int *iz, int *jz, int *descz, float *work, int *lwork, int *iwork, int *liwork, int *info);
void pdsyevd_(const char *jobz, const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, double *w, double *z, int *iz, int *jz, int *descz, double *work, int *lwork, int *iwork, int *liwork, int *info);
void pdsyevd(const char *jobz, const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, double *w, double *z, int *iz, int *jz, int *descz, double *work, int *lwork, int *iwork, int *liwork, int *info);
void pcheevd_(const char *jobz, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *w, float _Complex *z, int *iz, int *jz, int *descz, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info);
void pcheevd(const char *jobz, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *w, float _Complex *z, int *iz, int *jz, int *descz, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info);
void pzheevd_(const char *jobz, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *w, double _Complex *z, int *iz, int *jz, int *descz, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);
void pzheevd(const char *jobz, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *w, double _Complex *z, int *iz, int *jz, int *descz, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);
void pssyevx_(const char *jobz, const char *range, const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, int *nz, float *w, float *orfac, float *z, int *iz, int *jz, int *descz, float *work, int *lwork, int *iwork, int *liwork, int *ifail, int *iclustr, float *gap, int *info);
void pssyevx(const char *jobz, const char *range, const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, int *nz, float *w, float *orfac, float *z, int *iz, int *jz, int *descz, float *work, int *lwork, int *iwork, int *liwork, int *ifail, int *iclustr, float *gap, int *info);
void pdsyevx_(const char *jobz, const char *range, const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, int *nz, double *w, double *orfac, double *z, int *iz, int *jz, int *descz, double *work, int *lwork, int *iwork, int *liwork, int *ifail, int *iclustr, double *gap, int *info);
void pdsyevx(const char *jobz, const char *range, const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, int *nz, double *w, double *orfac, double *z, int *iz, int *jz, int *descz, double *work, int *lwork, int *iwork, int *liwork, int *ifail, int *iclustr, double *gap, int *info);
void pcheevx_(const char *jobz, const char *range, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, int *nz, float *w, float *orfac, float _Complex *z, int *iz, int *jz, int *descz, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *ifail, int *iclustr, float *gap, int *info);
void pcheevx(const char *jobz, const char *range, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, int *nz, float *w, float *orfac, float _Complex *z, int *iz, int *jz, int *descz, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *ifail, int *iclustr, float *gap, int *info);
void pzheevx_(const char *jobz, const char *range, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, int *nz, double *w, double *orfac, double _Complex *z, int *iz, int *jz, int *descz, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *ifail, int *iclustr, double *gap, int *info);
void pzheevx(const char *jobz, const char *range, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, int *nz, double *w, double *orfac, double _Complex *z, int *iz, int *jz, int *descz, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *ifail, int *iclustr, double *gap, int *info);
void pssygst_(int *itype, const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb, float *scale, int *info);
void pssygst(int *itype, const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb, float *scale, int *info);
void pdsygst_(int *itype, const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb, int *descb, double *scale, int *info);
void pdsygst(int *itype, const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb, int *descb, double *scale, int *info);
void pchegst_(int *itype, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *scale, int *info);
void pchegst(int *itype, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *scale, int *info);
void pzhegst_(int *itype, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *scale, int *info);
void pzhegst(int *itype, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *scale, int *info);
void pssygv_(int *itype, const char *jobz, const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb, float *w, float *work, int *lwork, int *info);
void pssygv(int *itype, const char *jobz, const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb, float *w, float *work, int *lwork, int *info);
void pdsygv_(int *itype, const char *jobz, const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb, int *descb, double *w, double *work, int *lwork, int *info);
void pdsygv(int *itype, const char *jobz, const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb, int *descb, double *w, double *work, int *lwork, int *info);
void pchegv_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *w, float _Complex *work, int *lwork, float *rwork, int *info);
void pchegv(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *w, float _Complex *work, int *lwork, float *rwork, int *info);
void pzhegv_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *w, double _Complex *work, int *lwork, double *rwork, int *info);
void pzhegv(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *w, double _Complex *work, int *lwork, double *rwork, int *info);
"""

with open(SRC, "r", encoding="utf-8") as f:
    src_text = f.read()

MARKER = "\n/* GE driver routines (Batch 8) */"
assert MARKER in src_text, "Batch 8 marker not found"
src_text = src_text.replace(MARKER, EXTERNS + MARKER, 1)
with open(SRC, "w", encoding="utf-8") as f:
    f.write(src_text)
print("[SRC] Externs inserted")

with open(SRC, "a", encoding="utf-8") as f:
    f.write(IMPLS)
print(f"[SRC] Implementations appended")

with open(HDR, "r", encoding="utf-8") as f:
    hdr_text = f.read()
ENDIF = "#endif /* SCALAPACK_REFERENCE_H */"
assert ENDIF in hdr_text
hdr_text = hdr_text.replace(ENDIF, HDR_DECLS + "\n" + ENDIF, 1)
with open(HDR, "w", encoding="utf-8") as f:
    f.write(hdr_text)
print("[HDR] Declarations inserted. Done.")
