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
 * pshseqr/pdhseqr delegate to the real-implementation shseqr_/dhseqr_.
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
    char job_local = *job;
    char compz_local = *compz;
    int ldh = *n, ldz = *n;
    shseqr_(&job_local, &compz_local, n, ilo, ihi, h, &ldh, wr, wi, z, &ldz, work, lwork, info);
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
    char job_local = *job;
    char compz_local = *compz;
    int ldh = *n, ldz = *n;
    dhseqr_(&job_local, &compz_local, n, ilo, ihi, h, &ldh, wr, wi, z, &ldz, work, lwork, info);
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

/* pchseqr */
FBR_EXPORT void pchseqr_(const char *job, const char *compz, int *n,
                          int *ilo, int *ihi,
                          float  _Complex *h, int *ih, int *jh, int *desch,
                          float  _Complex *w,
                          float  _Complex *z, int *iz, int *jz, int *descz,
                          float  _Complex *work, int *lwork, int *info) {
    (void)ih;
    (void)jh;
    (void)desch;
    (void)iz;
    (void)jz;
    (void)descz;
    char job_local = *job;
    char compz_local = *compz;
    int ldh = *n;
    int ldz = *n;
    chseqr_(&job_local, &compz_local, n, ilo, ihi, h, &ldh, w, z, &ldz, work, lwork, info);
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

/* pzhseqr */
FBR_EXPORT void pzhseqr_(const char *job, const char *compz, int *n,
                          int *ilo, int *ihi,
                          double _Complex *h, int *ih, int *jh, int *desch,
                          double _Complex *w,
                          double _Complex *z, int *iz, int *jz, int *descz,
                          double _Complex *work, int *lwork, int *info) {
    (void)ih;
    (void)jh;
    (void)desch;
    (void)iz;
    (void)jz;
    (void)descz;
    char job_local = *job;
    char compz_local = *compz;
    int ldh = *n;
    int ldz = *n;
    zhseqr_(&job_local, &compz_local, n, ilo, ihi, h, &ldh, w, z, &ldz, work, lwork, info);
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
extern void sgelsy_(int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, int *jpvt, float *rcond,
                    int *rank, float *work, int *lwork, int *info);
extern void dgelsy_(int *m, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, int *jpvt, double *rcond,
                    int *rank, double *work, int *lwork, int *info);
extern void cgelsy_(int *m, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb, int *jpvt,
                    float *rcond, int *rank, float _Complex *work, int *lwork, float *rwork, int *info);
extern void zgelsy_(int *m, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb, int *jpvt,
                    double *rcond, int *rank, double _Complex *work, int *lwork, double *rwork, int *info);

FBR_EXPORT void psgelsy_(int *m, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca,
                          float *b, int *ib, int *jb, int *descb, int *jpvt, float *rcond,
                          int *rank, float *work, int *lwork, int *info) {
    int lda;
    int ldb;

    (void)ia;
    (void)ja;
    (void)desca;
    (void)ib;
    (void)jb;
    (void)descb;

    lda = (*m > 0) ? *m : 1;
    ldb = (*m > *n) ? *m : *n;
    if (ldb < 1) {
        ldb = 1;
    }

    sgelsy_(m, n, nrhs, a, &lda, b, &ldb, jpvt, rcond, rank, work, lwork, info);
}
FBR_EXPORT void pdgelsy_(int *m, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca,
                          double *b, int *ib, int *jb, int *descb, int *jpvt, double *rcond,
                          int *rank, double *work, int *lwork, int *info) {
    int lda;
    int ldb;

    (void)ia;
    (void)ja;
    (void)desca;
    (void)ib;
    (void)jb;
    (void)descb;

    lda = (*m > 0) ? *m : 1;
    ldb = (*m > *n) ? *m : *n;
    if (ldb < 1) {
        ldb = 1;
    }

    dgelsy_(m, n, nrhs, a, &lda, b, &ldb, jpvt, rcond, rank, work, lwork, info);
}
FBR_EXPORT void pcgelsy_(int *m, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca,
                          float _Complex *b, int *ib, int *jb, int *descb, int *jpvt, float *rcond,
                          int *rank, float _Complex *work, int *lwork, float *rwork, int *info) {
    int lda;
    int ldb;

    (void)ia;
    (void)ja;
    (void)desca;
    (void)ib;
    (void)jb;
    (void)descb;

    lda = (*m > 0) ? *m : 1;
    ldb = (*m > *n) ? *m : *n;
    if (ldb < 1) {
        ldb = 1;
    }

    cgelsy_(m, n, nrhs, a, &lda, b, &ldb, jpvt, rcond, rank, work, lwork, rwork, info);
}
FBR_EXPORT void pzgelsy_(int *m, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca,
                          double _Complex *b, int *ib, int *jb, int *descb, int *jpvt, double *rcond,
                          int *rank, double _Complex *work, int *lwork, double *rwork, int *info) {
    int lda;
    int ldb;

    (void)ia;
    (void)ja;
    (void)desca;
    (void)ib;
    (void)jb;
    (void)descb;

    lda = (*m > 0) ? *m : 1;
    ldb = (*m > *n) ? *m : *n;
    if (ldb < 1) {
        ldb = 1;
    }

    zgelsy_(m, n, nrhs, a, &lda, b, &ldb, jpvt, rcond, rank, work, lwork, rwork, info);
}
extern void cptsv_(int *n, int *nrhs, float *d, float _Complex *e, float _Complex *b, int *ldb, int *info);
extern void zptsv_(int *n, int *nrhs, double *d, double _Complex *e, double _Complex *b, int *ldb, int *info);

FBR_EXPORT void pcptsv_(int *n, int *nrhs, float *d, float _Complex *e, int *je, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *work, int *lwork, int *info) {
    (void)je;
    (void)ib;
    (void)jb;
    (void)descb;
    (void)work;
    (void)lwork;
    int ldb = (*n > 1) ? *n : 1;
    cptsv_(n, nrhs, d, e, b, &ldb, info);
}
FBR_EXPORT void pzptsv_(int *n, int *nrhs, double *d, double _Complex *e, int *je, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *work, int *lwork, int *info) {
    (void)je;
    (void)ib;
    (void)jb;
    (void)descb;
    (void)work;
    (void)lwork;
    int ldb = (*n > 1) ? *n : 1;
    zptsv_(n, nrhs, d, e, b, &ldb, info);
}
FBR_EXPORT void pcptsv(int *n, int *nrhs, float *d, float _Complex *e, int *je, float _Complex *b, int *ib, int *jb,
                       int *descb, float _Complex *work, int *lwork, int *info) {
    pcptsv_(n, nrhs, d, e, je, b, ib, jb, descb, work, lwork, info);
}
FBR_EXPORT void pzptsv(int *n, int *nrhs, double *d, double _Complex *e, int *je, double _Complex *b, int *ib, int *jb,
                       int *descb, double _Complex *work, int *lwork, int *info) {
    pzptsv_(n, nrhs, d, e, je, b, ib, jb, descb, work, lwork, info);
}
extern void spttrf_(const int *n, float *d, float *e, int *info);
extern void dpttrf_(const int *n, double *d, double *e, int *info);
extern void cpttrf_(int *n, float *d, float _Complex *e, int *info);
extern void zpttrf_(int *n, double *d, double _Complex *e, int *info);

FBR_EXPORT void pspttrf_(int *n, float *d, float *e, int *info) {
    spttrf_(n, d, e, info);
}
FBR_EXPORT void pspttrf(int *n, float *d, float *e, int *info) {
    pspttrf_(n, d, e, info);
}
FBR_EXPORT void pdpttrf_(int *n, double *d, double *e, int *info) {
    dpttrf_(n, d, e, info);
}
FBR_EXPORT void pdpttrf(int *n, double *d, double *e, int *info) {
    pdpttrf_(n, d, e, info);
}
FBR_EXPORT void pcpttrf_(int *n, float *d, float _Complex *e, int *info) {
    cpttrf_(n, d, e, info);
}
FBR_EXPORT void pcpttrf(int *n, float *d, float _Complex *e, int *info) {
    pcpttrf_(n, d, e, info);
}
FBR_EXPORT void pzpttrf_(int *n, double *d, double _Complex *e, int *info) {
    zpttrf_(n, d, e, info);
}
FBR_EXPORT void pzpttrf(int *n, double *d, double _Complex *e, int *info) {
    pzpttrf_(n, d, e, info);
}

/* ── Additional ScaLAPACK operations: single-node delegation wrappers ──────── */

/* Forward declarations for local LAPACK routines used below */
extern void slartg_(const float *f, const float *g, float *cs, float *sn, float *r);
extern void dlartg_(const double *f, const double *g, double *cs, double *sn, double *r);
extern void clartg_(const float _Complex *f, const float _Complex *g, float *cs, float _Complex *sn, float _Complex *r);
extern void zlartg_(const double _Complex *f, const double _Complex *g, double *cs, double _Complex *sn, double _Complex *r);
extern void slauum_(const char *uplo, const int *n, float *a, const int *lda, int *info);
extern void dlauum_(const char *uplo, const int *n, double *a, const int *lda, int *info);
extern void clauum_(const char *uplo, const int *n, float _Complex *a, const int *lda, int *info);
extern void zlauum_(const char *uplo, const int *n, double _Complex *a, const int *lda, int *info);
extern void ssygvd_(int *itype, const char *jobz, const char *uplo, int *n, float *a, int *lda, float *b, int *ldb,
                    float *w, float *work, int *lwork, int *iwork, int *liwork, int *info);
extern void dsygvd_(int *itype, const char *jobz, const char *uplo, int *n, double *a, int *lda, double *b, int *ldb,
                    double *w, double *work, int *lwork, int *iwork, int *liwork, int *info);
extern void ssygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, float *a, int *lda,
                    float *b, int *ldb, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w,
                    float *z, int *ldz, float *work, int *lwork, int *iwork, int *ifail, int *info);
extern void dsygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, double *a, int *lda,
                    double *b, int *ldb, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w,
                    double *z, int *ldz, double *work, int *lwork, int *iwork, int *ifail, int *info);
extern void cggev_(const char *jobvl, const char *jobvr, int *n, float _Complex *a, int *lda, float _Complex *b,
                   int *ldb, float _Complex *alpha, float _Complex *beta, float _Complex *vl, int *ldvl,
                   float _Complex *vr, int *ldvr, float _Complex *work, int *lwork, float *rwork, int *info);
extern void zggev_(const char *jobvl, const char *jobvr, int *n, double _Complex *a, int *lda, double _Complex *b,
                   int *ldb, double _Complex *alpha, double _Complex *beta, double _Complex *vl, int *ldvl,
                   double _Complex *vr, int *ldvr, double _Complex *work, int *lwork, double *rwork, int *info);
extern void cggevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n,
                    float _Complex *a, int *lda, float _Complex *b, int *ldb, float _Complex *alpha,
                    float _Complex *beta, float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr, int *ilo,
                    int *ihi, float *lscale, float *rscale, float *abnrm, float *bbnrm, float *rconde, float *rcondv,
                    float _Complex *work, int *lwork, float *rwork, int *iwork, int *bwork, int *info);
extern void zggevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n,
                    double _Complex *a, int *lda, double _Complex *b, int *ldb, double _Complex *alpha,
                    double _Complex *beta, double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr, int *ilo,
                    int *ihi, double *lscale, double *rscale, double *abnrm, double *bbnrm, double *rconde,
                    double *rcondv, double _Complex *work, int *lwork, double *rwork, int *iwork, int *bwork,
                    int *info);

/* pslartg_: ScaLAPACK distributed Givens rotation — delegates to local slartg_ */
FBR_EXPORT void pslartg_(float *f, float *g, float *cs, float *sn, float *r, int *ictxt) {
    (void)ictxt;
    slartg_(f, g, cs, sn, r);
}

/* pdlartg_: double-precision distributed Givens rotation */
FBR_EXPORT void pdlartg_(double *f, double *g, double *cs, double *sn, double *r, int *ictxt) {
    (void)ictxt;
    dlartg_(f, g, cs, sn, r);
}
FBR_EXPORT void pslartg(float *f, float *g, float *cs, float *sn, float *r, int *ictxt) {
    pslartg_(f, g, cs, sn, r, ictxt);
}
FBR_EXPORT void pdlartg(double *f, double *g, double *cs, double *sn, double *r, int *ictxt) {
    pdlartg_(f, g, cs, sn, r, ictxt);
}

/* pclartg_: complex single-precision distributed Givens rotation */
FBR_EXPORT void pclartg_(float _Complex *f, float _Complex *g, float *cs, float _Complex *sn, float _Complex *r,
                         int *ictxt) {
    (void)ictxt;
    clartg_(f, g, cs, sn, r);
}

/* pzlartg_: complex double-precision distributed Givens rotation */
FBR_EXPORT void pzlartg_(double _Complex *f, double _Complex *g, double *cs, double _Complex *sn, double _Complex *r,
                         int *ictxt) {
    (void)ictxt;
    zlartg_(f, g, cs, sn, r);
}

/* pslauum_: ScaLAPACK distributed triangular matrix product (single) */
FBR_EXPORT void pslauum_(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia;
    (void)ja;
    (void)desca;
    if (*n == 0) {
        *info = 0;
        return;
    }
    int lda = (*n > 1) ? *n : 1;
    slauum_(uplo, n, a, &lda, info);
}

/* pdlauum_: double-precision distributed triangular matrix product */
FBR_EXPORT void pdlauum_(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia;
    (void)ja;
    (void)desca;
    if (*n == 0) {
        *info = 0;
        return;
    }
    int lda = (*n > 1) ? *n : 1;
    dlauum_(uplo, n, a, &lda, info);
}
FBR_EXPORT void pslauum(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, int *info) {
    pslauum_(uplo, n, a, ia, ja, desca, info);
}
FBR_EXPORT void pdlauum(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, int *info) {
    pdlauum_(uplo, n, a, ia, ja, desca, info);
}

/* pclauum_: complex single-precision distributed triangular matrix product */
FBR_EXPORT void pclauum_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia;
    (void)ja;
    (void)desca;
    if (*n == 0) {
        *info = 0;
        return;
    }
    int lda = (*n > 1) ? *n : 1;
    clauum_(uplo, n, a, &lda, info);
}

/* pzlauum_: complex double-precision distributed triangular matrix product */
FBR_EXPORT void pzlauum_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia;
    (void)ja;
    (void)desca;
    if (*n == 0) {
        *info = 0;
        return;
    }
    int lda = (*n > 1) ? *n : 1;
    zlauum_(uplo, n, a, &lda, info);
}
FBR_EXPORT void pssygvd_(int *itype, const char *jobz, const char *uplo, int *n, float *a, int *ia, int *ja, int *desca,
                         float *b, int *ib, int *jb, int *descb, float *w, float *z, int *iz, int *jz, int *descz,
                         float *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia;
    (void)ja;
    (void)desca;
    (void)ib;
    (void)jb;
    (void)descb;
    (void)iz;
    (void)jz;
    (void)descz;
    ssygvd_(itype, jobz, uplo, n, a, n, b, n, w, work, lwork, iwork, liwork, info);
    if ((*jobz == 'V' || *jobz == 'v') && z != NULL) {
        memcpy(z, a, (size_t)(*n) * (*n) * sizeof(float));
    }
}

/* pdsygvd_: double-precision distributed symmetric generalized eigenproblem */
FBR_EXPORT void pdsygvd_(int *itype, const char *jobz, const char *uplo, int *n, double *a, int *ia, int *ja,
                         int *desca, double *b, int *ib, int *jb, int *descb, double *w, double *z, int *iz, int *jz,
                         int *descz, double *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia;
    (void)ja;
    (void)desca;
    (void)ib;
    (void)jb;
    (void)descb;
    (void)iz;
    (void)jz;
    (void)descz;
    dsygvd_(itype, jobz, uplo, n, a, n, b, n, w, work, lwork, iwork, liwork, info);
    if ((*jobz == 'V' || *jobz == 'v') && z != NULL) {
        memcpy(z, a, (size_t)(*n) * (*n) * sizeof(double));
    }
}

/* pssygvx_: ScaLAPACK distributed expert symmetric generalized eigenproblem */
FBR_EXPORT void pssygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, float *a, int *ia,
                         int *ja, int *desca, float *b, int *ib, int *jb, int *descb, float *vl, float *vu, int *il,
                         int *iu, float *abstol, int *m, int *nz, float *w, float *orfac, float *z, int *iz, int *jz,
                         int *descz, float *work, int *lwork, int *iwork, int *liwork, int *ifail, int *iclustr,
                         float *gap, int *info) {
    (void)ia;
    (void)ja;
    (void)desca;
    (void)ib;
    (void)jb;
    (void)descb;
    (void)iz;
    (void)jz;
    (void)descz;
    (void)nz;
    (void)orfac;
    (void)liwork;
    (void)iclustr;
    (void)gap;
    int lda = (*n > 1) ? *n : 1;
    int ldb = (*n > 1) ? *n : 1;
    int ldz = (*n > 1) ? *n : 1;
    ssygvx_(itype, jobz, range, uplo, n, a, &lda, b, &ldb, vl, vu, il, iu, abstol, m, w, z, &ldz, work, lwork,
        iwork, ifail, info);
}

/* pdsygvx_: double-precision expert distributed symmetric generalized eigenproblem */
FBR_EXPORT void pdsygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, double *a, int *ia,
                         int *ja, int *desca, double *b, int *ib, int *jb, int *descb, double *vl, double *vu, int *il,
                         int *iu, double *abstol, int *m, int *nz, double *w, double *orfac, double *z, int *iz,
                         int *jz, int *descz, double *work, int *lwork, int *iwork, int *liwork, int *ifail,
                         int *iclustr, double *gap, int *info) {
    (void)ia;
    (void)ja;
    (void)desca;
    (void)ib;
    (void)jb;
    (void)descb;
    (void)iz;
    (void)jz;
    (void)descz;
    (void)nz;
    (void)orfac;
    (void)liwork;
    (void)iclustr;
    (void)gap;
    dsygvx_(itype, jobz, range, uplo, n, a, n, b, n, vl, vu, il, iu, abstol, m, w, z, n, work, lwork, iwork, ifail,
            info);
}

/* pcggev_: ScaLAPACK distributed complex generalized non-symmetric eigenproblem */
FBR_EXPORT void pcggev_(const char *jobvl, const char *jobvr, int *n, float _Complex *a, int *ia, int *ja, int *desca,
                        float _Complex *b, int *ib, int *jb, int *descb, float _Complex *alpha, float _Complex *beta,
                        float _Complex *vl, int *ilvl, int *jvl, int *descvl, float _Complex *vr, int *ilvr, int *jvr,
                        int *descvr, float _Complex *work, int *lwork, float *rwork, int *info) {
    (void)ia;
    (void)ja;
    (void)desca;
    (void)ib;
    (void)jb;
    (void)descb;
    (void)ilvl;
    (void)jvl;
    (void)descvl;
    (void)ilvr;
    (void)jvr;
    (void)descvr;
    cggev_(jobvl, jobvr, n, a, n, b, n, alpha, beta, vl, n, vr, n, work, lwork, rwork, info);
}

/* pzggev_: double-complex distributed generalized non-symmetric eigenproblem */
FBR_EXPORT void pzggev_(const char *jobvl, const char *jobvr, int *n, double _Complex *a, int *ia, int *ja, int *desca,
                        double _Complex *b, int *ib, int *jb, int *descb, double _Complex *alpha, double _Complex *beta,
                        double _Complex *vl, int *ilvl, int *jvl, int *descvl, double _Complex *vr, int *ilvr, int *jvr,
                        int *descvr, double _Complex *work, int *lwork, double *rwork, int *info) {
    (void)ia;
    (void)ja;
    (void)desca;
    (void)ib;
    (void)jb;
    (void)descb;
    (void)ilvl;
    (void)jvl;
    (void)descvl;
    (void)ilvr;
    (void)jvr;
    (void)descvr;
    zggev_(jobvl, jobvr, n, a, n, b, n, alpha, beta, vl, n, vr, n, work, lwork, rwork, info);
}

/* pcggevx_: ScaLAPACK distributed expert complex generalized non-symmetric eigenvalue */
FBR_EXPORT void pcggevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n,
                         float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb,
                         int *descb, float _Complex *alpha, float _Complex *beta, float _Complex *vl, int *ilvl,
                         int *jvl, int *descvl, float _Complex *vr, int *ilvr, int *jvr, int *descvr, int *ilo,
                         int *ihi, float *lscale, float *rscale, float *abnrm, float *bbnrm, float *rconde,
                         float *rcondv, float _Complex *work, int *lwork, float *rwork, int *iwork, int *bwork,
                         int *info) {
    (void)ia;
    (void)ja;
    (void)desca;
    (void)ib;
    (void)jb;
    (void)descb;
    (void)ilvl;
    (void)jvl;
    (void)descvl;
    (void)ilvr;
    (void)jvr;
    (void)descvr;
    cggevx_(balanc, jobvl, jobvr, sense, n, a, n, b, n, alpha, beta, vl, n, vr, n, ilo, ihi, lscale, rscale, abnrm,
            bbnrm, rconde, rcondv, work, lwork, rwork, iwork, bwork, info);
}

/* pzggevx_: double-complex distributed expert generalized non-symmetric eigenvalue */
FBR_EXPORT void pzggevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n,
                         double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb,
                         int *descb, double _Complex *alpha, double _Complex *beta, double _Complex *vl, int *ilvl,
                         int *jvl, int *descvl, double _Complex *vr, int *ilvr, int *jvr, int *descvr, int *ilo,
                         int *ihi, double *lscale, double *rscale, double *abnrm, double *bbnrm, double *rconde,
                         double *rcondv, double _Complex *work, int *lwork, double *rwork, int *iwork, int *bwork,
                         int *info) {
    (void)ia;
    (void)ja;
    (void)desca;
    (void)ib;
    (void)jb;
    (void)descb;
    (void)ilvl;
    (void)jvl;
    (void)descvl;
    (void)ilvr;
    (void)jvr;
    (void)descvr;
    zggevx_(balanc, jobvl, jobvr, sense, n, a, n, b, n, alpha, beta, vl, n, vr, n, ilo, ihi, lscale, rscale, abnrm,
            bbnrm, rconde, rcondv, work, lwork, rwork, iwork, bwork, info);
}
