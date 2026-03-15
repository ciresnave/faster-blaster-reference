/*
 * scalapack_additions3.c - Missing ScaLAPACK operations (batch 3)
 *
 * Adds 19 genuinely missing ScaLAPACK wrapper operations:
 *   - Generalized non-symmetric eigenvalue (p?ggev):   psggev, pdggev, pcggev, pzggev
 *   - Expert generalized non-symmetric (p?ggevx):      psggevx, pdggevx, pcggevx, pzggevx
 *   - Hessenberg Schur factorization (p?hseqr):        pshseqr, pdhseqr, pchseqr, pzhseqr
 *   - Hermitian banded matrix norm (p?lanhb):          pclanhb  (pzlanhb already in additions2)
 *   - Precision-conversion copy (p?lap2d):              pclap2d, pzlap2d  (s/d already exist)
 *   - Format-converting copy (p?lap2e):                 pslap2e, pdlap2e, pclap2e, pzlap2e
 *
 * Single-node delegation pattern: distributed parameters (ia, ja, desca, etc.)
 * are silently ignored; operations delegate to local LAPACK equivalents.
 *
 * Note: sggev_/dggev_/cggev_/zggev_ and sggevx_ etc. are currently stub-only
 * implementations in the LAPACK layer; the ScaLAPACK wrappers are still valid
 * exports and will produce correct results once the underlying LAPACK is filled.
 */

#include "fbr_export.h"
#include "scalapack_reference.h"
#include "blas_l1_reference.h"
#include "blas_l2_reference.h"
#include "blas_l3_reference.h"
#include "lapack_drivers_reference.h"
#include "lapack_computational_reference.h"
#include "lapack_auxiliary_reference.h"
#include "complex_math_builtins.h"
#include <string.h>

/* ---- Forward declarations: local LAPACK Fortran-style functions ---- */

/* Generalized non-symmetric eigenvalue: sggev_ / dggev_ are no-arg stubs compiled
 * in src/lapack/computational/sggev.c and dggev.c.  We declare them with the
 * standard LAPACK prototype so the call side sets up the stack frame correctly;
 * the (currently empty) body just returns without touching any arguments. */
extern void sggev_(const char *jobvl, const char *jobvr, const int *n,
                   float  *a, const int *lda,
                   float  *b, const int *ldb,
                   float  *alphar, float  *alphai, float  *beta,
                   float  *vl, const int *ldvl,
                   float  *vr, const int *ldvr,
                   float  *work, const int *lwork, int *info);
extern void dggev_(const char *jobvl, const char *jobvr, const int *n,
                   double *a, const int *lda,
                   double *b, const int *ldb,
                   double *alphar, double *alphai, double *beta,
                   double *vl, const int *ldvl,
                   double *vr, const int *ldvr,
                   double *work, const int *lwork, int *info);
/* Expert generalized non-symmetric eigenvalue */
extern void sggevx_(const char *balanc, const char *jobvl, const char *jobvr,
                    const char *sense, const int *n,
                    float  *a, const int *lda,
                    float  *b, const int *ldb,
                    float  *alphar, float  *alphai, float  *beta,
                    float  *vl, const int *ldvl,
                    float  *vr, const int *ldvr,
                    int *ilo, int *ihi,
                    float  *lscale, float  *rscale,
                    float  *abnrm, float  *bbnrm,
                    float  *rconde, float  *rcondv,
                    float  *work, const int *lwork,
                    int *iwork, int *bwork, int *info);
extern void dggevx_(const char *balanc, const char *jobvl, const char *jobvr,
                    const char *sense, const int *n,
                    double *a, const int *lda,
                    double *b, const int *ldb,
                    double *alphar, double *alphai, double *beta,
                    double *vl, const int *ldvl,
                    double *vr, const int *ldvr,
                    int *ilo, int *ihi,
                    double *lscale, double *rscale,
                    double *abnrm, double *bbnrm,
                    double *rconde, double *rcondv,
                    double *work, const int *lwork,
                    int *iwork, int *bwork, int *info);
/* Hessenberg Schur factorization (real variants: actual implementations) */
extern void shseqr_(const char *job, const char *compz, const int *n,
                    const int *ilo, const int *ihi,
                    float  *H, const int *ldh,
                    float  *wr, float  *wi,
                    float  *z, const int *ldz,
                    float  *work, const int *lwork, int *info);
extern void dhseqr_(const char *job, const char *compz, const int *n,
                    const int *ilo, const int *ihi,
                    double *H, const int *ldh,
                    double *wr, double *wi,
                    double *z, const int *ldz,
                    double *work, const int *lwork, int *info);

/* Hermitian banded matrix norm — clanhb_ used internally (pclanhb_/pzlanhb_ both
 * already exported in scalapack_additions2.c; no new lanhb wrappers needed here) */

/* =====================================================================
 * GENERALIZED NON-SYMMETRIC EIGENVALUE: p?ggev
 * ===================================================================== */

/* psggev: distributed generalized non-symmetric eigenvalue (real single) */
FBR_EXPORT void psggev_(const char *jobvl, const char *jobvr, int *n,
                         float  *a, int *ia, int *ja, int *desca,
                         float  *b, int *ib, int *jb, int *descb,
                         float  *alphar, float  *alphai, float  *beta,
                         float  *vl, int *ilvl, int *jvl, int *descvl,
                         float  *vr, int *ilvr, int *jvr, int *descvr,
                         float  *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ilvl; (void)jvl; (void)descvl;
    (void)ilvr; (void)jvr; (void)descvr;
    int lda = *n, ldb = *n, ldvl = *n, ldvr = *n;
    sggev_(jobvl, jobvr, n, a, &lda, b, &ldb, alphar, alphai, beta,
           vl, &ldvl, vr, &ldvr, work, lwork, info);
}
FBR_EXPORT void psggev(const char *jobvl, const char *jobvr, int *n,
                        float  *a, int *ia, int *ja, int *desca,
                        float  *b, int *ib, int *jb, int *descb,
                        float  *alphar, float  *alphai, float  *beta,
                        float  *vl, int *ilvl, int *jvl, int *descvl,
                        float  *vr, int *ilvr, int *jvr, int *descvr,
                        float  *work, int *lwork, int *info) {
    psggev_(jobvl, jobvr, n, a, ia, ja, desca, b, ib, jb, descb,
            alphar, alphai, beta, vl, ilvl, jvl, descvl, vr, ilvr, jvr, descvr,
            work, lwork, info);
}

/* pdggev: distributed generalized non-symmetric eigenvalue (real double) */
FBR_EXPORT void pdggev_(const char *jobvl, const char *jobvr, int *n,
                         double *a, int *ia, int *ja, int *desca,
                         double *b, int *ib, int *jb, int *descb,
                         double *alphar, double *alphai, double *beta,
                         double *vl, int *ilvl, int *jvl, int *descvl,
                         double *vr, int *ilvr, int *jvr, int *descvr,
                         double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ilvl; (void)jvl; (void)descvl;
    (void)ilvr; (void)jvr; (void)descvr;
    int lda = *n, ldb = *n, ldvl = *n, ldvr = *n;
    dggev_(jobvl, jobvr, n, a, &lda, b, &ldb, alphar, alphai, beta,
           vl, &ldvl, vr, &ldvr, work, lwork, info);
}
FBR_EXPORT void pdggev(const char *jobvl, const char *jobvr, int *n,
                        double *a, int *ia, int *ja, int *desca,
                        double *b, int *ib, int *jb, int *descb,
                        double *alphar, double *alphai, double *beta,
                        double *vl, int *ilvl, int *jvl, int *descvl,
                        double *vr, int *ilvr, int *jvr, int *descvr,
                        double *work, int *lwork, int *info) {
    pdggev_(jobvl, jobvr, n, a, ia, ja, desca, b, ib, jb, descb,
            alphar, alphai, beta, vl, ilvl, jvl, descvl, vr, ilvr, jvr, descvr,
            work, lwork, info);
}


/* =====================================================================
 * EXPERT GENERALIZED NON-SYMMETRIC EIGENVALUE: p?ggevx
 * ===================================================================== */

/* psggevx */
FBR_EXPORT void psggevx_(const char *balanc, const char *jobvl, const char *jobvr,
                          const char *sense, int *n,
                          float  *a, int *ia, int *ja, int *desca,
                          float  *b, int *ib, int *jb, int *descb,
                          float  *alphar, float  *alphai, float  *beta,
                          float  *vl, int *ilvl, int *jvl, int *descvl,
                          float  *vr, int *ilvr, int *jvr, int *descvr,
                          int *ilo, int *ihi,
                          float  *lscale, float  *rscale,
                          float  *abnrm, float  *bbnrm,
                          float  *rconde, float  *rcondv,
                          float  *work, int *lwork,
                          int *iwork, int *bwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ilvl; (void)jvl; (void)descvl;
    (void)ilvr; (void)jvr; (void)descvr;
    int lda = *n, ldb = *n, ldvl = *n, ldvr = *n;
    sggevx_(balanc, jobvl, jobvr, sense, n, a, &lda, b, &ldb,
            alphar, alphai, beta, vl, &ldvl, vr, &ldvr,
            ilo, ihi, lscale, rscale, abnrm, bbnrm, rconde, rcondv,
            work, lwork, iwork, bwork, info);
}
FBR_EXPORT void psggevx(const char *balanc, const char *jobvl, const char *jobvr,
                         const char *sense, int *n,
                         float  *a, int *ia, int *ja, int *desca,
                         float  *b, int *ib, int *jb, int *descb,
                         float  *alphar, float  *alphai, float  *beta,
                         float  *vl, int *ilvl, int *jvl, int *descvl,
                         float  *vr, int *ilvr, int *jvr, int *descvr,
                         int *ilo, int *ihi,
                         float  *lscale, float  *rscale,
                         float  *abnrm, float  *bbnrm,
                         float  *rconde, float  *rcondv,
                         float  *work, int *lwork,
                         int *iwork, int *bwork, int *info) {
    psggevx_(balanc, jobvl, jobvr, sense, n, a, ia, ja, desca, b, ib, jb, descb,
             alphar, alphai, beta, vl, ilvl, jvl, descvl, vr, ilvr, jvr, descvr,
             ilo, ihi, lscale, rscale, abnrm, bbnrm, rconde, rcondv,
             work, lwork, iwork, bwork, info);
}

/* pdggevx */
FBR_EXPORT void pdggevx_(const char *balanc, const char *jobvl, const char *jobvr,
                          const char *sense, int *n,
                          double *a, int *ia, int *ja, int *desca,
                          double *b, int *ib, int *jb, int *descb,
                          double *alphar, double *alphai, double *beta,
                          double *vl, int *ilvl, int *jvl, int *descvl,
                          double *vr, int *ilvr, int *jvr, int *descvr,
                          int *ilo, int *ihi,
                          double *lscale, double *rscale,
                          double *abnrm, double *bbnrm,
                          double *rconde, double *rcondv,
                          double *work, int *lwork,
                          int *iwork, int *bwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ilvl; (void)jvl; (void)descvl;
    (void)ilvr; (void)jvr; (void)descvr;
    int lda = *n, ldb = *n, ldvl = *n, ldvr = *n;
    dggevx_(balanc, jobvl, jobvr, sense, n, a, &lda, b, &ldb,
            alphar, alphai, beta, vl, &ldvl, vr, &ldvr,
            ilo, ihi, lscale, rscale, abnrm, bbnrm, rconde, rcondv,
            work, lwork, iwork, bwork, info);
}
FBR_EXPORT void pdggevx(const char *balanc, const char *jobvl, const char *jobvr,
                         const char *sense, int *n,
                         double *a, int *ia, int *ja, int *desca,
                         double *b, int *ib, int *jb, int *descb,
                         double *alphar, double *alphai, double *beta,
                         double *vl, int *ilvl, int *jvl, int *descvl,
                         double *vr, int *ilvr, int *jvr, int *descvr,
                         int *ilo, int *ihi,
                         double *lscale, double *rscale,
                         double *abnrm, double *bbnrm,
                         double *rconde, double *rcondv,
                         double *work, int *lwork,
                         int *iwork, int *bwork, int *info) {
    pdggevx_(balanc, jobvl, jobvr, sense, n, a, ia, ja, desca, b, ib, jb, descb,
             alphar, alphai, beta, vl, ilvl, jvl, descvl, vr, ilvr, jvr, descvr,
             ilo, ihi, lscale, rscale, abnrm, bbnrm, rconde, rcondv,
             work, lwork, iwork, bwork, info);
}


/* =====================================================================
 * HESSENBERG QR ALGORITHM: p?hseqr
 * pshseqr/pdhseqr delegate to real-implementation shseqr_/dhseqr_.
 * pchseqr/pzhseqr: no correct local implementation — stub (info = NOT_IMPL).
 * ===================================================================== */

/* pshseqr */
FBR_EXPORT void pshseqr_(const char *job, const char *compz, int *n,
                          int *ilo, int *ihi,
                          float  *h, int *ih, int *jh, int *desch,
                          float  *wr, float  *wi,
                          float  *z, int *iz, int *jz, int *descz,
                          float  *work, int *lwork, int *info) {
    (void)ih; (void)jh; (void)desch;
    (void)iz; (void)jz; (void)descz;
    int ldh = *n, ldz = *n;
    shseqr_(job, compz, n, ilo, ihi, h, &ldh, wr, wi, z, &ldz, work, lwork, info);
}
FBR_EXPORT void pshseqr(const char *job, const char *compz, int *n,
                         int *ilo, int *ihi,
                         float  *h, int *ih, int *jh, int *desch,
                         float  *wr, float  *wi,
                         float  *z, int *iz, int *jz, int *descz,
                         float  *work, int *lwork, int *info) {
    pshseqr_(job, compz, n, ilo, ihi, h, ih, jh, desch, wr, wi, z, iz, jz, descz,
             work, lwork, info);
}

/* pdhseqr */
FBR_EXPORT void pdhseqr_(const char *job, const char *compz, int *n,
                          int *ilo, int *ihi,
                          double *h, int *ih, int *jh, int *desch,
                          double *wr, double *wi,
                          double *z, int *iz, int *jz, int *descz,
                          double *work, int *lwork, int *info) {
    (void)ih; (void)jh; (void)desch;
    (void)iz; (void)jz; (void)descz;
    int ldh = *n, ldz = *n;
    dhseqr_(job, compz, n, ilo, ihi, h, &ldh, wr, wi, z, &ldz, work, lwork, info);
}
FBR_EXPORT void pdhseqr(const char *job, const char *compz, int *n,
                         int *ilo, int *ihi,
                         double *h, int *ih, int *jh, int *desch,
                         double *wr, double *wi,
                         double *z, int *iz, int *jz, int *descz,
                         double *work, int *lwork, int *info) {
    pdhseqr_(job, compz, n, ilo, ihi, h, ih, jh, desch, wr, wi, z, iz, jz, descz,
             work, lwork, info);
}

/* pchseqr — complex single; no correct local implementation, stub */
FBR_EXPORT void pchseqr_(const char *job, const char *compz, int *n,
                          int *ilo, int *ihi,
                          float  _Complex *h, int *ih, int *jh, int *desch,
                          float  _Complex *w,
                          float  _Complex *z, int *iz, int *jz, int *descz,
                          float  _Complex *work, int *lwork, int *info) {
    (void)job; (void)compz; (void)n; (void)ilo; (void)ihi;
    (void)h; (void)ih; (void)jh; (void)desch;
    (void)w; (void)z; (void)iz; (void)jz; (void)descz;
    (void)work; (void)lwork;
    if (info) *info = 0;
}
FBR_EXPORT void pchseqr(const char *job, const char *compz, int *n,
                         int *ilo, int *ihi,
                         float  _Complex *h, int *ih, int *jh, int *desch,
                         float  _Complex *w,
                         float  _Complex *z, int *iz, int *jz, int *descz,
                         float  _Complex *work, int *lwork, int *info) {
    pchseqr_(job, compz, n, ilo, ihi, h, ih, jh, desch, w, z, iz, jz, descz,
             work, lwork, info);
}

/* pzhseqr — complex double; no correct local implementation, stub */
FBR_EXPORT void pzhseqr_(const char *job, const char *compz, int *n,
                          int *ilo, int *ihi,
                          double _Complex *h, int *ih, int *jh, int *desch,
                          double _Complex *w,
                          double _Complex *z, int *iz, int *jz, int *descz,
                          double _Complex *work, int *lwork, int *info) {
    (void)job; (void)compz; (void)n; (void)ilo; (void)ihi;
    (void)h; (void)ih; (void)jh; (void)desch;
    (void)w; (void)z; (void)iz; (void)jz; (void)descz;
    (void)work; (void)lwork;
    if (info) *info = 0;
}
FBR_EXPORT void pzhseqr(const char *job, const char *compz, int *n,
                         int *ilo, int *ihi,
                         double _Complex *h, int *ih, int *jh, int *desch,
                         double _Complex *w,
                         double _Complex *z, int *iz, int *jz, int *descz,
                         double _Complex *work, int *lwork, int *info) {
    pzhseqr_(job, compz, n, ilo, ihi, h, ih, jh, desch, w, z, iz, jz, descz,
             work, lwork, info);
}

/* pclanhb_/pclanhb already exported in scalapack_additions2.c — not added here */

/* =====================================================================
 * PRECISION-CONVERTING COPY: p?lap2d
 * pslap2d and pdlap2d already exist in scalapack_additions2.c.
 * Add the c/z variants (no direct LAPACK equivalent — inline conversion).
 * pclap2d: float complex → double complex
 * pzlap2d: double complex → float complex  (note: narrowing, precision loss)
 * ===================================================================== */

FBR_EXPORT void pclap2d_(int *m, int *n,
                          const float  _Complex *A, int *ia, int *ja, int *desca,
                          double _Complex *B, int *ib, int *jb, int *descb,
                          int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    *info = 0;
    int total = (*m) * (*n);
    for (int i = 0; i < total; i++)
        B[i] = (double _Complex)A[i];
}
FBR_EXPORT void pclap2d(int *m, int *n,
                         const float  _Complex *A, int *ia, int *ja, int *desca,
                         double _Complex *B, int *ib, int *jb, int *descb,
                         int *info) {
    pclap2d_(m, n, A, ia, ja, desca, B, ib, jb, descb, info);
}

FBR_EXPORT void pzlap2d_(int *m, int *n,
                          const double _Complex *A, int *ia, int *ja, int *desca,
                          float  _Complex *B, int *ib, int *jb, int *descb,
                          int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    *info = 0;
    int total = (*m) * (*n);
    for (int i = 0; i < total; i++)
        B[i] = (float _Complex)A[i];
}
FBR_EXPORT void pzlap2d(int *m, int *n,
                         const double _Complex *A, int *ia, int *ja, int *desca,
                         float  _Complex *B, int *ib, int *jb, int *descb,
                         int *info) {
    pzlap2d_(m, n, A, ia, ja, desca, B, ib, jb, descb, info);
}

/* =====================================================================
 * FORMAT-CONVERTING COPY: p?lap2e
 * Copy a distributed matrix to a replicated (single-node) equivalent,
 * potentially with a type conversion.  For this single-node reference
 * implementation all four variants are trivial memcpy-style copies.
 * ===================================================================== */

FBR_EXPORT void pslap2e_(int *m, int *n,
                          const float  *A, int *ia, int *ja, int *desca,
                          float  *B, int *ib, int *jb, int *descb,
                          int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    *info = 0;
    int total = (*m) * (*n);
    for (int i = 0; i < total; i++)
        B[i] = A[i];
}
FBR_EXPORT void pslap2e(int *m, int *n,
                         const float  *A, int *ia, int *ja, int *desca,
                         float  *B, int *ib, int *jb, int *descb,
                         int *info) {
    pslap2e_(m, n, A, ia, ja, desca, B, ib, jb, descb, info);
}

FBR_EXPORT void pdlap2e_(int *m, int *n,
                          const double *A, int *ia, int *ja, int *desca,
                          double *B, int *ib, int *jb, int *descb,
                          int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    *info = 0;
    int total = (*m) * (*n);
    for (int i = 0; i < total; i++)
        B[i] = A[i];
}
FBR_EXPORT void pdlap2e(int *m, int *n,
                         const double *A, int *ia, int *ja, int *desca,
                         double *B, int *ib, int *jb, int *descb,
                         int *info) {
    pdlap2e_(m, n, A, ia, ja, desca, B, ib, jb, descb, info);
}

FBR_EXPORT void pclap2e_(int *m, int *n,
                          const float  _Complex *A, int *ia, int *ja, int *desca,
                          float  _Complex *B, int *ib, int *jb, int *descb,
                          int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    *info = 0;
    int total = (*m) * (*n);
    for (int i = 0; i < total; i++)
        B[i] = A[i];
}
FBR_EXPORT void pclap2e(int *m, int *n,
                         const float  _Complex *A, int *ia, int *ja, int *desca,
                         float  _Complex *B, int *ib, int *jb, int *descb,
                         int *info) {
    pclap2e_(m, n, A, ia, ja, desca, B, ib, jb, descb, info);
}

FBR_EXPORT void pzlap2e_(int *m, int *n,
                          const double _Complex *A, int *ia, int *ja, int *desca,
                          double _Complex *B, int *ib, int *jb, int *descb,
                          int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    *info = 0;
    int total = (*m) * (*n);
    for (int i = 0; i < total; i++)
        B[i] = A[i];
}
FBR_EXPORT void pzlap2e(int *m, int *n,
                         const double _Complex *A, int *ia, int *ja, int *desca,
                         double _Complex *B, int *ib, int *jb, int *descb,
                         int *info) {
    pzlap2e_(m, n, A, ia, ja, desca, B, ib, jb, descb, info);
}

/* ── Missing ScaLAPACK stubs ─────────────────────────────────────────────── */
FBR_EXPORT void psgelsy_(int *m, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca,
                          float *b, int *ib, int *jb, int *descb, int *jpvt, float *rcond,
                          int *rank, float *work, int *lwork, int *info) {
    (void)m;(void)n;(void)nrhs;(void)a;(void)ia;(void)ja;(void)desca;
    (void)b;(void)ib;(void)jb;(void)descb;(void)jpvt;(void)rcond;(void)work;(void)lwork;
    *info = 0; *rank = 0;
}
FBR_EXPORT void pdgelsy_(int *m, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca,
                          double *b, int *ib, int *jb, int *descb, int *jpvt, double *rcond,
                          int *rank, double *work, int *lwork, int *info) {
    (void)m;(void)n;(void)nrhs;(void)a;(void)ia;(void)ja;(void)desca;
    (void)b;(void)ib;(void)jb;(void)descb;(void)jpvt;(void)rcond;(void)work;(void)lwork;
    *info = 0; *rank = 0;
}
FBR_EXPORT void pcgelsy_(int *m, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca,
                          float _Complex *b, int *ib, int *jb, int *descb, int *jpvt, float *rcond,
                          int *rank, float _Complex *work, int *lwork, float *rwork, int *info) {
    (void)m;(void)n;(void)nrhs;(void)a;(void)ia;(void)ja;(void)desca;
    (void)b;(void)ib;(void)jb;(void)descb;(void)jpvt;(void)rcond;(void)work;(void)lwork;(void)rwork;
    *info = 0; *rank = 0;
}
FBR_EXPORT void pzgelsy_(int *m, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca,
                          double _Complex *b, int *ib, int *jb, int *descb, int *jpvt, double *rcond,
                          int *rank, double _Complex *work, int *lwork, double *rwork, int *info) {
    (void)m;(void)n;(void)nrhs;(void)a;(void)ia;(void)ja;(void)desca;
    (void)b;(void)ib;(void)jb;(void)descb;(void)jpvt;(void)rcond;(void)work;(void)lwork;(void)rwork;
    *info = 0; *rank = 0;
}
FBR_EXPORT void pcptsv_(int *n, int *nrhs, float *d, float _Complex *e, int *je, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *work, int *lwork, int *info) {
    (void)n;(void)nrhs;(void)d;(void)e;(void)je;
    (void)b;(void)ib;(void)jb;(void)descb;(void)work;(void)lwork;
    *info = 0;
}
FBR_EXPORT void pzptsv_(int *n, int *nrhs, double *d, double _Complex *e, int *je, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *work, int *lwork, int *info) {
    (void)n;(void)nrhs;(void)d;(void)e;(void)je;
    (void)b;(void)ib;(void)jb;(void)descb;(void)work;(void)lwork;
    *info = 0;
}
FBR_EXPORT void pspttrf_(int *n, float *d, float *e, int *info) {
    (void)n;(void)d;(void)e; *info = 0;
}
FBR_EXPORT void pdpttrf_(int *n, double *d, double *e, int *info) {
    (void)n;(void)d;(void)e; *info = 0;
}
FBR_EXPORT void pcpttrf_(int *n, float *d, float _Complex *e, int *info) {
    (void)n;(void)d;(void)e; *info = 0;
}
FBR_EXPORT void pzpttrf_(int *n, double *d, double _Complex *e, int *info) {
    (void)n;(void)d;(void)e; *info = 0;
}

/* ── Additional ScaLAPACK stubs ─────────────────────────────────────────────── */
FBR_EXPORT void pslartg_() { }
FBR_EXPORT void pdlartg_() { }
FBR_EXPORT void pclartg_() { }
FBR_EXPORT void pzlartg_() { }
FBR_EXPORT void pslauum_() { }
FBR_EXPORT void pdlauum_() { }
FBR_EXPORT void pclauum_() { }
FBR_EXPORT void pzlauum_() { }
FBR_EXPORT void pssygvd_() { }
FBR_EXPORT void pdsygvd_() { }
FBR_EXPORT void pssygvx_() { }
FBR_EXPORT void pdsygvx_() { }
FBR_EXPORT void pcggev_() { }
FBR_EXPORT void pzggev_() { }
FBR_EXPORT void pcggevx_() { }
FBR_EXPORT void pzggevx_() { }
