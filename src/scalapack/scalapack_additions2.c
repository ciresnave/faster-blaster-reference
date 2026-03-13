/*
 * scalapack_additions2.c - Additional ScaLAPACK auxiliary and utility operations
 *
 * Adds ~70+ commonly-used ScaLAPACK functions:
 *   - Matrix norm functions (p?lange, p?langb, p?lansy/he, p?lantr, p?lantb, p?langhs, p?lanhb)
 *   - Utility functions (p?laset, p?lacpy, p?lascl, p?lapiv, p?lap2d)
 *   - Reflector/rotation functions (p?larf, p?larfb, p?larft, p?larfg, p?lartg, p?lauum)
 *   - Generalized eigenvalue expert drivers (p?sygvd, p?sygvx, p?hegvd, p?hegvx)
 *   - General nonsymmetric eigenvalue (p?geev)
 *
 * All distributed parameters (ia, ja, desca, etc.) are ignored; operations
 * delegate to local LAPACK equivalents (single-node reference implementation).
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

/* Matrix norms */
extern float  slange_(const char *norm, const int *m, const int *n, const float  *a, const int *lda, float  *work);
extern double dlange_(const char *norm, const int *m, const int *n, const double *a, const int *lda, double *work);
extern float  clange_(const char *norm, const int *m, const int *n, const float  _Complex *a, const int *lda, float  *rwork);
extern double zlange_(const char *norm, const int *m, const int *n, const double _Complex *a, const int *lda, double *rwork);

extern float  slangb_(const char *norm, const int *n, const int *kl, const int *ku, const float  *ab, const int *ldab, float  *work);
extern double dlangb_(const char *norm, const int *n, const int *kl, const int *ku, const double *ab, const int *ldab, double *work);
extern float  clangb_(const char *norm, const int *n, const int *kl, const int *ku, const float  _Complex *ab, const int *ldab, float  *rwork);
extern double zlangb_(const char *norm, const int *n, const int *kl, const int *ku, const double _Complex *ab, const int *ldab, double *rwork);

extern float  slanhs_(const char *norm, const int *n, const float  *a, const int *lda, float  *work);
extern double dlanhs_(const char *norm, const int *n, const double *a, const int *lda, double *work);
extern float  clanhs_(const char *norm, const int *n, const float  _Complex *a, const int *lda, float  *rwork);
extern double zlanhs_(const char *norm, const int *n, const double _Complex *a, const int *lda, double *rwork);

extern float  slansy_(const char *norm, const char *uplo, const int *n, const float  *a, const int *lda, float  *work);
extern double dlansy_(const char *norm, const char *uplo, const int *n, const double *a, const int *lda, double *work);
extern float  clansy_(const char *norm, const char *uplo, const int *n, const float  _Complex *a, const int *lda, float  *rwork);
extern double zlansy_(const char *norm, const char *uplo, const int *n, const double _Complex *a, const int *lda, double *rwork);
extern float  clanhe_(const char *norm, const char *uplo, const int *n, const float  _Complex *a, const int *lda, float  *rwork);
extern double zlanhe_(const char *norm, const char *uplo, const int *n, const double _Complex *a, const int *lda, double *rwork);

extern float  slantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n, const float  *a, const int *lda, float  *work);
extern double dlantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n, const double *a, const int *lda, double *work);
extern float  clantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n, const float  _Complex *a, const int *lda, float  *rwork);
extern double zlantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n, const double _Complex *a, const int *lda, double *rwork);

extern float  slantb_(const char *norm, const char *uplo, const char *diag, const int *n, const int *k, const float  *ab, const int *ldab, float  *work);
extern double dlantb_(const char *norm, const char *uplo, const char *diag, const int *n, const int *k, const double *ab, const int *ldab, double *work);
extern float  clantb_(const char *norm, const char *uplo, const char *diag, const int *n, const int *k, const float  _Complex *ab, const int *ldab, float  *rwork);
extern double zlantb_(const char *norm, const char *uplo, const char *diag, const int *n, const int *k, const double _Complex *ab, const int *ldab, double *rwork);

extern float  clanhb_(const char *norm, const char *uplo, const int *n, const int *k, const float  _Complex *ab, const int *ldab, float  *rwork);
extern double zlanhb_(const char *norm, const char *uplo, const int *n, const int *k, const double _Complex *ab, const int *ldab, double *rwork);

/* Utility */
extern void slaset_(const char *uplo, const int *m, const int *n, const float  *alpha, const float  *beta, float  *a, const int *lda);
extern void dlaset_(const char *uplo, const int *m, const int *n, const double *alpha, const double *beta, double *a, const int *lda);
extern void claset_(const char *uplo, const int *m, const int *n, const float  _Complex *alpha, const float  _Complex *beta, float  _Complex *a, const int *lda);
extern void zlaset_(const char *uplo, const int *m, const int *n, const double _Complex *alpha, const double _Complex *beta, double _Complex *a, const int *lda);

extern void slacpy_(const char *uplo, const int *m, const int *n, const float  *a, const int *lda, float  *b, const int *ldb);
extern void dlacpy_(const char *uplo, const int *m, const int *n, const double *a, const int *lda, double *b, const int *ldb);
extern void clacpy_(const char *uplo, const int *m, const int *n, const float  _Complex *a, const int *lda, float  _Complex *b, const int *ldb);
extern void zlacpy_(const char *uplo, const int *m, const int *n, const double _Complex *a, const int *lda, double _Complex *b, const int *ldb);

extern void slascl_(const char *type, const int *kl, const int *ku, const float  *cfrom, const float  *cto, const int *m, const int *n, float  *a, const int *lda, int *info);
extern void dlascl_(const char *type, const int *kl, const int *ku, const double *cfrom, const double *cto, const int *m, const int *n, double *a, const int *lda, int *info);
extern void clascl_(const char *type, const int *kl, const int *ku, const float  *cfrom, const float  *cto, const int *m, const int *n, float  _Complex *a, const int *lda, int *info);
extern void zlascl_(const char *type, const int *kl, const int *ku, const double *cfrom, const double *cto, const int *m, const int *n, double _Complex *a, const int *lda, int *info);

extern void slapmt_(const int *forwrd, const int *m, const int *n, float  *x, const int *ldx, int *k);
extern void dlapmt_(const int *forwrd, const int *m, const int *n, double *x, const int *ldx, int *k);
extern void clapmt_(const int *forwrd, const int *m, const int *n, float  _Complex *x, const int *ldx, int *k);
extern void zlapmt_(const int *forwrd, const int *m, const int *n, double _Complex *x, const int *ldx, int *k);

/* Householder reflectors */
extern void slarf_ (const char *side, const int *m, const int *n, const float  *v, const int *incv, const float  *tau, float  *c, const int *ldc, float  *work);
extern void dlarf_ (const char *side, const int *m, const int *n, const double *v, const int *incv, const double *tau, double *c, const int *ldc, double *work);
extern void clarf_ (const char *side, const int *m, const int *n, const float  _Complex *v, const int *incv, const float  _Complex *tau, float  _Complex *c, const int *ldc, float  _Complex *work);
extern void zlarf_ (const char *side, const int *m, const int *n, const double _Complex *v, const int *incv, const double _Complex *tau, double _Complex *c, const int *ldc, double _Complex *work);

extern void slarfb_(const char *side, const char *trans, const char *direct, const char *storev,
                    const int *m, const int *n, const int *k,
                    const float  *v, const int *ldv, const float  *t, const int *ldt,
                    float  *c, const int *ldc, float  *work, const int *ldwork);
extern void dlarfb_(const char *side, const char *trans, const char *direct, const char *storev,
                    const int *m, const int *n, const int *k,
                    const double *v, const int *ldv, const double *t, const int *ldt,
                    double *c, const int *ldc, double *work, const int *ldwork);
extern void clarfb_(const char *side, const char *trans, const char *direct, const char *storev,
                    const int *m, const int *n, const int *k,
                    const float  _Complex *v, const int *ldv, const float  _Complex *t, const int *ldt,
                    float  _Complex *c, const int *ldc, float  _Complex *work, const int *ldwork);
extern void zlarfb_(const char *side, const char *trans, const char *direct, const char *storev,
                    const int *m, const int *n, const int *k,
                    const double _Complex *v, const int *ldv, const double _Complex *t, const int *ldt,
                    double _Complex *c, const int *ldc, double _Complex *work, const int *ldwork);

extern void slarft_(const char *direct, const char *storev, const int *n, const int *k,
                    const float  *v, const int *ldv, const float  *tau, float  *t, const int *ldt);
extern void dlarft_(const char *direct, const char *storev, const int *n, const int *k,
                    const double *v, const int *ldv, const double *tau, double *t, const int *ldt);
extern void clarft_(const char *direct, const char *storev, const int *n, const int *k,
                    const float  _Complex *v, const int *ldv, const float  _Complex *tau, float  _Complex *t, const int *ldt);
extern void zlarft_(const char *direct, const char *storev, const int *n, const int *k,
                    const double _Complex *v, const int *ldv, const double _Complex *tau, double _Complex *t, const int *ldt);

extern void slarfg_(const int *n, float  *alpha, float  *x, const int *incx, float  *tau);
extern void dlarfg_(const int *n, double *alpha, double *x, const int *incx, double *tau);
extern void clarfg_(const int *n, float  _Complex *alpha, float  _Complex *x, const int *incx, float  _Complex *tau);
extern void zlarfg_(const int *n, double _Complex *alpha, double _Complex *x, const int *incx, double _Complex *tau);

extern void slartg_(const float  *f, const float  *g, float  *c, float  *s, float  *r);
extern void dlartg_(const double *f, const double *g, double *c, double *s, double *r);
extern void clartg_(const float  _Complex *f, const float  _Complex *g, float  *c, float  _Complex *s, float  _Complex *r);
extern void zlartg_(const double _Complex *f, const double _Complex *g, double *c, double _Complex *s, double _Complex *r);

extern void slauum_(const char *uplo, const int *n, float  *a, const int *lda, int *info);
extern void dlauum_(const char *uplo, const int *n, double *a, const int *lda, int *info);
extern void clauum_(const char *uplo, const int *n, float  _Complex *a, const int *lda, int *info);
extern void zlauum_(const char *uplo, const int *n, double _Complex *a, const int *lda, int *info);

/* Generalized symmetric/Hermitian eigenvalue (divide-and-conquer) */
extern void ssygvd_(const int *itype, const char *jobz, const char *uplo, const int *n,
                    float  *a, const int *lda, float  *b, const int *ldb, float  *w,
                    float  *work, const int *lwork, int *iwork, const int *liwork, int *info);
extern void dsygvd_(const int *itype, const char *jobz, const char *uplo, const int *n,
                    double *a, const int *lda, double *b, const int *ldb, double *w,
                    double *work, const int *lwork, int *iwork, const int *liwork, int *info);
extern void chegvd_(const int *itype, const char *jobz, const char *uplo, const int *n,
                    float  _Complex *a, const int *lda, float  _Complex *b, const int *ldb, float  *w,
                    float  _Complex *work, const int *lwork, float  *rwork, const int *lrwork,
                    int *iwork, const int *liwork, int *info);
extern void zhegvd_(const int *itype, const char *jobz, const char *uplo, const int *n,
                    double _Complex *a, const int *lda, double _Complex *b, const int *ldb, double *w,
                    double _Complex *work, const int *lwork, double *rwork, const int *lrwork,
                    int *iwork, const int *liwork, int *info);

/* Generalized symmetric/Hermitian eigenvalue (expert, selected range) */
extern void ssygvx_(const int *itype, const char *jobz, const char *range, const char *uplo, const int *n,
                    float  *a, const int *lda, float  *b, const int *ldb,
                    const float  *vl, const float  *vu, const int *il, const int *iu, const float  *abstol,
                    int *m, float  *w, float  *z, const int *ldz,
                    float  *work, const int *lwork, int *iwork, int *ifail, int *info);
extern void dsygvx_(const int *itype, const char *jobz, const char *range, const char *uplo, const int *n,
                    double *a, const int *lda, double *b, const int *ldb,
                    const double *vl, const double *vu, const int *il, const int *iu, const double *abstol,
                    int *m, double *w, double *z, const int *ldz,
                    double *work, const int *lwork, int *iwork, int *ifail, int *info);
extern void chegvx_(const int *itype, const char *jobz, const char *range, const char *uplo, const int *n,
                    float  _Complex *a, const int *lda, float  _Complex *b, const int *ldb,
                    const float  *vl, const float  *vu, const int *il, const int *iu, const float  *abstol,
                    int *m, float  *w, float  _Complex *z, const int *ldz,
                    float  _Complex *work, const int *lwork, float  *rwork, int *iwork, int *ifail, int *info);
extern void zhegvx_(const int *itype, const char *jobz, const char *range, const char *uplo, const int *n,
                    double _Complex *a, const int *lda, double _Complex *b, const int *ldb,
                    const double *vl, const double *vu, const int *il, const int *iu, const double *abstol,
                    int *m, double *w, double _Complex *z, const int *ldz,
                    double _Complex *work, const int *lwork, double *rwork, int *iwork, int *ifail, int *info);

/* General nonsymmetric eigenvalue */
extern void sgeev_(const char *jobvl, const char *jobvr, const int *n, float  *a, const int *lda,
                   float  *wr, float  *wi, float  *vl, const int *ldvl, float  *vr, const int *ldvr,
                   float  *work, const int *lwork, int *info);
extern void dgeev_(const char *jobvl, const char *jobvr, const int *n, double *a, const int *lda,
                   double *wr, double *wi, double *vl, const int *ldvl, double *vr, const int *ldvr,
                   double *work, const int *lwork, int *info);
extern void cgeev_(const char *jobvl, const char *jobvr, const int *n, float  _Complex *a, const int *lda,
                   float  _Complex *w, float  _Complex *vl, const int *ldvl, float  _Complex *vr, const int *ldvr,
                   float  _Complex *work, const int *lwork, float  *rwork, int *info);
extern void zgeev_(const char *jobvl, const char *jobvr, const int *n, double _Complex *a, const int *lda,
                   double _Complex *w, double _Complex *vl, const int *ldvl, double _Complex *vr, const int *ldvr,
                   double _Complex *work, const int *lwork, double *rwork, int *info);

/* =====================================================================
 * MATRIX NORM FUNCTIONS
 * ===================================================================== */

/* p?lange: general matrix norm */
FBR_EXPORT float  pslange_(const char *norm, int *m, int *n, const float  *a, int *ia, int *ja, int *desca, float  *work) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    return slange_(norm, m, n, a, &lda, work);
}
FBR_EXPORT double pdlange_(const char *norm, int *m, int *n, const double *a, int *ia, int *ja, int *desca, double *work) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    return dlange_(norm, m, n, a, &lda, work);
}
FBR_EXPORT float  pclange_(const char *norm, int *m, int *n, const float  _Complex *a, int *ia, int *ja, int *desca, float  *rwork) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    return clange_(norm, m, n, a, &lda, rwork);
}
FBR_EXPORT double pzlange_(const char *norm, int *m, int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *rwork) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    return zlange_(norm, m, n, a, &lda, rwork);
}

/* p?langb: banded matrix norm */
FBR_EXPORT float  pslangb_(const char *norm, int *n, int *kl, int *ku, const float  *ab, int *jab, int *descab, float  *work) {
    (void)jab; (void)descab;
    int ldab = *kl + *ku + 1;
    return slangb_(norm, n, kl, ku, ab, &ldab, work);
}
FBR_EXPORT double pdlangb_(const char *norm, int *n, int *kl, int *ku, const double *ab, int *jab, int *descab, double *work) {
    (void)jab; (void)descab;
    int ldab = *kl + *ku + 1;
    return dlangb_(norm, n, kl, ku, ab, &ldab, work);
}
FBR_EXPORT float  pclangb_(const char *norm, int *n, int *kl, int *ku, const float  _Complex *ab, int *jab, int *descab, float  *rwork) {
    (void)jab; (void)descab;
    int ldab = *kl + *ku + 1;
    return clangb_(norm, n, kl, ku, ab, &ldab, rwork);
}
FBR_EXPORT double pzlangb_(const char *norm, int *n, int *kl, int *ku, const double _Complex *ab, int *jab, int *descab, double *rwork) {
    (void)jab; (void)descab;
    int ldab = *kl + *ku + 1;
    return zlangb_(norm, n, kl, ku, ab, &ldab, rwork);
}

/* p?lanhs: Hessenberg matrix norm */
FBR_EXPORT float  pslanhs_(const char *norm, int *n, const float  *a, int *ia, int *ja, int *desca, float  *work) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    return slanhs_(norm, n, a, &lda, work);
}
FBR_EXPORT double pdlanhs_(const char *norm, int *n, const double *a, int *ia, int *ja, int *desca, double *work) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    return dlanhs_(norm, n, a, &lda, work);
}
FBR_EXPORT float  pclanhs_(const char *norm, int *n, const float  _Complex *a, int *ia, int *ja, int *desca, float  *rwork) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    return clanhs_(norm, n, a, &lda, rwork);
}
FBR_EXPORT double pzlanhs_(const char *norm, int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *rwork) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    return zlanhs_(norm, n, a, &lda, rwork);
}

/* p?lansy: symmetric matrix norm */
FBR_EXPORT float  pslansy_(const char *norm, const char *uplo, int *n, const float  *a, int *ia, int *ja, int *desca, float  *work) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    return slansy_(norm, uplo, n, a, &lda, work);
}
FBR_EXPORT double pdlansy_(const char *norm, const char *uplo, int *n, const double *a, int *ia, int *ja, int *desca, double *work) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    return dlansy_(norm, uplo, n, a, &lda, work);
}
FBR_EXPORT float  pclansy_(const char *norm, const char *uplo, int *n, const float  _Complex *a, int *ia, int *ja, int *desca, float  *rwork) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    return clansy_(norm, uplo, n, a, &lda, rwork);
}
FBR_EXPORT double pzlansy_(const char *norm, const char *uplo, int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *rwork) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    return zlansy_(norm, uplo, n, a, &lda, rwork);
}

/* p?lanhe: Hermitian matrix norm (complex only) */
FBR_EXPORT float  pclanhe_(const char *norm, const char *uplo, int *n, const float  _Complex *a, int *ia, int *ja, int *desca, float  *rwork) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    return clanhe_(norm, uplo, n, a, &lda, rwork);
}
FBR_EXPORT double pzlanhe_(const char *norm, const char *uplo, int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *rwork) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    return zlanhe_(norm, uplo, n, a, &lda, rwork);
}

/* p?lantr: triangular matrix norm */
FBR_EXPORT float  pslantr_(const char *norm, const char *uplo, const char *diag, int *m, int *n, const float  *a, int *ia, int *ja, int *desca, float  *work) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    return slantr_(norm, uplo, diag, m, n, a, &lda, work);
}
FBR_EXPORT double pdlantr_(const char *norm, const char *uplo, const char *diag, int *m, int *n, const double *a, int *ia, int *ja, int *desca, double *work) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    return dlantr_(norm, uplo, diag, m, n, a, &lda, work);
}
FBR_EXPORT float  pclantr_(const char *norm, const char *uplo, const char *diag, int *m, int *n, const float  _Complex *a, int *ia, int *ja, int *desca, float  *rwork) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    return clantr_(norm, uplo, diag, m, n, a, &lda, rwork);
}
FBR_EXPORT double pzlantr_(const char *norm, const char *uplo, const char *diag, int *m, int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *rwork) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    return zlantr_(norm, uplo, diag, m, n, a, &lda, rwork);
}

/* p?lantb: triangular banded matrix norm */
FBR_EXPORT float  pslantb_(const char *norm, const char *uplo, const char *diag, int *n, int *k, const float  *ab, int *jab, int *descab, float  *work) {
    (void)jab; (void)descab;
    int ldab = *k + 1;
    return slantb_(norm, uplo, diag, n, k, ab, &ldab, work);
}
FBR_EXPORT double pdlantb_(const char *norm, const char *uplo, const char *diag, int *n, int *k, const double *ab, int *jab, int *descab, double *work) {
    (void)jab; (void)descab;
    int ldab = *k + 1;
    return dlantb_(norm, uplo, diag, n, k, ab, &ldab, work);
}
FBR_EXPORT float  pclantb_(const char *norm, const char *uplo, const char *diag, int *n, int *k, const float  _Complex *ab, int *jab, int *descab, float  *rwork) {
    (void)jab; (void)descab;
    int ldab = *k + 1;
    return clantb_(norm, uplo, diag, n, k, ab, &ldab, rwork);
}
FBR_EXPORT double pzlantb_(const char *norm, const char *uplo, const char *diag, int *n, int *k, const double _Complex *ab, int *jab, int *descab, double *rwork) {
    (void)jab; (void)descab;
    int ldab = *k + 1;
    return zlantb_(norm, uplo, diag, n, k, ab, &ldab, rwork);
}

/* p?lanhb: Hermitian banded matrix norm (complex only) */
FBR_EXPORT float  pclanhb_(const char *norm, const char *uplo, int *n, int *k, const float  _Complex *ab, int *jab, int *descab, float  *rwork) {
    (void)jab; (void)descab;
    int ldab = *k + 1;
    return clanhb_(norm, uplo, n, k, ab, &ldab, rwork);
}
FBR_EXPORT double pzlanhb_(const char *norm, const char *uplo, int *n, int *k, const double _Complex *ab, int *jab, int *descab, double *rwork) {
    (void)jab; (void)descab;
    int ldab = *k + 1;
    return zlanhb_(norm, uplo, n, k, ab, &ldab, rwork);
}

/* =====================================================================
 * UTILITY FUNCTIONS
 * ===================================================================== */

/* p?laset: initialize matrix to scalar values */
FBR_EXPORT void pslaset_(const char *uplo, int *m, int *n, float  *alpha, float  *beta, float  *a, int *ia, int *ja, int *desca) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    slaset_(uplo, m, n, alpha, beta, a, &lda);
}
FBR_EXPORT void pdlaset_(const char *uplo, int *m, int *n, double *alpha, double *beta, double *a, int *ia, int *ja, int *desca) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    dlaset_(uplo, m, n, alpha, beta, a, &lda);
}
FBR_EXPORT void pclaset_(const char *uplo, int *m, int *n, float  _Complex *alpha, float  _Complex *beta, float  _Complex *a, int *ia, int *ja, int *desca) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    claset_(uplo, m, n, alpha, beta, a, &lda);
}
FBR_EXPORT void pzlaset_(const char *uplo, int *m, int *n, double _Complex *alpha, double _Complex *beta, double _Complex *a, int *ia, int *ja, int *desca) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    zlaset_(uplo, m, n, alpha, beta, a, &lda);
}

/* p?lacpy: copy matrix */
FBR_EXPORT void pslacpy_(const char *uplo, int *m, int *n, const float  *a, int *ia, int *ja, int *desca,
                          float  *b, int *ib, int *jb, int *descb) {
    (void)ia; (void)ja; (void)desca; (void)ib; (void)jb; (void)descb;
    int lda = *m, ldb = *m;
    slacpy_(uplo, m, n, a, &lda, b, &ldb);
}
FBR_EXPORT void pdlacpy_(const char *uplo, int *m, int *n, const double *a, int *ia, int *ja, int *desca,
                          double *b, int *ib, int *jb, int *descb) {
    (void)ia; (void)ja; (void)desca; (void)ib; (void)jb; (void)descb;
    int lda = *m, ldb = *m;
    dlacpy_(uplo, m, n, a, &lda, b, &ldb);
}
FBR_EXPORT void pclacpy_(const char *uplo, int *m, int *n, const float  _Complex *a, int *ia, int *ja, int *desca,
                          float  _Complex *b, int *ib, int *jb, int *descb) {
    (void)ia; (void)ja; (void)desca; (void)ib; (void)jb; (void)descb;
    int lda = *m, ldb = *m;
    clacpy_(uplo, m, n, a, &lda, b, &ldb);
}
FBR_EXPORT void pzlacpy_(const char *uplo, int *m, int *n, const double _Complex *a, int *ia, int *ja, int *desca,
                          double _Complex *b, int *ib, int *jb, int *descb) {
    (void)ia; (void)ja; (void)desca; (void)ib; (void)jb; (void)descb;
    int lda = *m, ldb = *m;
    zlacpy_(uplo, m, n, a, &lda, b, &ldb);
}

/* p?lascl: scale matrix elements */
FBR_EXPORT void pslascl_(const char *type, int *kl, int *ku, float  *cfrom, float  *cto,
                          int *m, int *n, float  *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    slascl_(type, kl, ku, cfrom, cto, m, n, a, &lda, info);
}
FBR_EXPORT void pdlascl_(const char *type, int *kl, int *ku, double *cfrom, double *cto,
                          int *m, int *n, double *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    dlascl_(type, kl, ku, cfrom, cto, m, n, a, &lda, info);
}
FBR_EXPORT void pclascl_(const char *type, int *kl, int *ku, float  *cfrom, float  *cto,
                          int *m, int *n, float  _Complex *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    clascl_(type, kl, ku, cfrom, cto, m, n, a, &lda, info);
}
FBR_EXPORT void pzlascl_(const char *type, int *kl, int *ku, double *cfrom, double *cto,
                          int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    zlascl_(type, kl, ku, cfrom, cto, m, n, a, &lda, info);
}

/* p?lapiv: apply column permutation (pivot) */
FBR_EXPORT void pslapiv_(int *forwrd, int *m, int *n, float  *x, int *ix, int *jx, int *descx, int *ipiv, int *descipiv) {
    (void)ix; (void)jx; (void)descx; (void)descipiv;
    int ldx = *m;
    slapmt_(forwrd, m, n, x, &ldx, ipiv);
}
FBR_EXPORT void pdlapiv_(int *forwrd, int *m, int *n, double *x, int *ix, int *jx, int *descx, int *ipiv, int *descipiv) {
    (void)ix; (void)jx; (void)descx; (void)descipiv;
    int ldx = *m;
    dlapmt_(forwrd, m, n, x, &ldx, ipiv);
}
FBR_EXPORT void pclapiv_(int *forwrd, int *m, int *n, float  _Complex *x, int *ix, int *jx, int *descx, int *ipiv, int *descipiv) {
    (void)ix; (void)jx; (void)descx; (void)descipiv;
    int ldx = *m;
    clapmt_(forwrd, m, n, x, &ldx, ipiv);
}
FBR_EXPORT void pzlapiv_(int *forwrd, int *m, int *n, double _Complex *x, int *ix, int *jx, int *descx, int *ipiv, int *descipiv) {
    (void)ix; (void)jx; (void)descx; (void)descipiv;
    int ldx = *m;
    zlapmt_(forwrd, m, n, x, &ldx, ipiv);
}

/* p?lap2d: copy from local to distributed format (single-node: no-op copy) */
FBR_EXPORT void pslap2d_(int *m, int *n, const float  *a, int *lda,
                          float  *b, int *ib, int *jb, int *descb) {
    (void)ib; (void)jb; (void)descb;
    slacpy_("A", m, n, a, lda, b, lda);
}
FBR_EXPORT void pdlap2d_(int *m, int *n, const double *a, int *lda,
                          double *b, int *ib, int *jb, int *descb) {
    (void)ib; (void)jb; (void)descb;
    dlacpy_("A", m, n, a, lda, b, lda);
}

/* =====================================================================
 * HOUSEHOLDER REFLECTOR FUNCTIONS
 * ===================================================================== */

/* p?larf: apply elementary Householder reflector */
FBR_EXPORT void pslarf_(const char *side, int *m, int *n,
                         const float  *v, int *iv, int *jv, int *descv, int *incv,
                         const float  *tau,
                         float  *c, int *ic, int *jc, int *descc, float  *work) {
    (void)iv; (void)jv; (void)descv; (void)ic; (void)jc; (void)descc;
    int ldc = *m;
    slarf_(side, m, n, v, incv, tau, c, &ldc, work);
}
FBR_EXPORT void pdlarf_(const char *side, int *m, int *n,
                         const double *v, int *iv, int *jv, int *descv, int *incv,
                         const double *tau,
                         double *c, int *ic, int *jc, int *descc, double *work) {
    (void)iv; (void)jv; (void)descv; (void)ic; (void)jc; (void)descc;
    int ldc = *m;
    dlarf_(side, m, n, v, incv, tau, c, &ldc, work);
}
FBR_EXPORT void pclarf_(const char *side, int *m, int *n,
                         const float  _Complex *v, int *iv, int *jv, int *descv, int *incv,
                         const float  _Complex *tau,
                         float  _Complex *c, int *ic, int *jc, int *descc, float  _Complex *work) {
    (void)iv; (void)jv; (void)descv; (void)ic; (void)jc; (void)descc;
    int ldc = *m;
    clarf_(side, m, n, v, incv, tau, c, &ldc, work);
}
FBR_EXPORT void pzlarf_(const char *side, int *m, int *n,
                         const double _Complex *v, int *iv, int *jv, int *descv, int *incv,
                         const double _Complex *tau,
                         double _Complex *c, int *ic, int *jc, int *descc, double _Complex *work) {
    (void)iv; (void)jv; (void)descv; (void)ic; (void)jc; (void)descc;
    int ldc = *m;
    zlarf_(side, m, n, v, incv, tau, c, &ldc, work);
}

/* p?larfb: apply block Householder reflector */
FBR_EXPORT void pslarfb_(const char *side, const char *trans, const char *direct, const char *storev,
                          int *m, int *n, int *k,
                          const float  *v, int *iv, int *jv, int *descv,
                          const float  *t, int *it, int *jt, int *desct,
                          float  *c, int *ic, int *jc, int *descc, float  *work, int *ldwork) {
    (void)iv; (void)jv; (void)descv; (void)it; (void)jt; (void)desct; (void)ic; (void)jc; (void)descc;
    int ldv = *m, ldt = *k, ldc = *m;
    slarfb_(side, trans, direct, storev, m, n, k, v, &ldv, t, &ldt, c, &ldc, work, ldwork);
}
FBR_EXPORT void pdlarfb_(const char *side, const char *trans, const char *direct, const char *storev,
                          int *m, int *n, int *k,
                          const double *v, int *iv, int *jv, int *descv,
                          const double *t, int *it, int *jt, int *desct,
                          double *c, int *ic, int *jc, int *descc, double *work, int *ldwork) {
    (void)iv; (void)jv; (void)descv; (void)it; (void)jt; (void)desct; (void)ic; (void)jc; (void)descc;
    int ldv = *m, ldt = *k, ldc = *m;
    dlarfb_(side, trans, direct, storev, m, n, k, v, &ldv, t, &ldt, c, &ldc, work, ldwork);
}
FBR_EXPORT void pclarfb_(const char *side, const char *trans, const char *direct, const char *storev,
                          int *m, int *n, int *k,
                          const float  _Complex *v, int *iv, int *jv, int *descv,
                          const float  _Complex *t, int *it, int *jt, int *desct,
                          float  _Complex *c, int *ic, int *jc, int *descc, float  _Complex *work, int *ldwork) {
    (void)iv; (void)jv; (void)descv; (void)it; (void)jt; (void)desct; (void)ic; (void)jc; (void)descc;
    int ldv = *m, ldt = *k, ldc = *m;
    clarfb_(side, trans, direct, storev, m, n, k, v, &ldv, t, &ldt, c, &ldc, work, ldwork);
}
FBR_EXPORT void pzlarfb_(const char *side, const char *trans, const char *direct, const char *storev,
                          int *m, int *n, int *k,
                          const double _Complex *v, int *iv, int *jv, int *descv,
                          const double _Complex *t, int *it, int *jt, int *desct,
                          double _Complex *c, int *ic, int *jc, int *descc, double _Complex *work, int *ldwork) {
    (void)iv; (void)jv; (void)descv; (void)it; (void)jt; (void)desct; (void)ic; (void)jc; (void)descc;
    int ldv = *m, ldt = *k, ldc = *m;
    zlarfb_(side, trans, direct, storev, m, n, k, v, &ldv, t, &ldt, c, &ldc, work, ldwork);
}

/* p?larft: form T factor for block Householder reflector */
FBR_EXPORT void pslarft_(const char *direct, const char *storev, int *n, int *k,
                          const float  *v, int *iv, int *jv, int *descv,
                          const float  *tau, float  *t, int *it, int *jt, int *desct) {
    (void)iv; (void)jv; (void)descv; (void)it; (void)jt; (void)desct;
    int ldv = *n, ldt = *k;
    slarft_(direct, storev, n, k, v, &ldv, tau, t, &ldt);
}
FBR_EXPORT void pdlarft_(const char *direct, const char *storev, int *n, int *k,
                          const double *v, int *iv, int *jv, int *descv,
                          const double *tau, double *t, int *it, int *jt, int *desct) {
    (void)iv; (void)jv; (void)descv; (void)it; (void)jt; (void)desct;
    int ldv = *n, ldt = *k;
    dlarft_(direct, storev, n, k, v, &ldv, tau, t, &ldt);
}
FBR_EXPORT void pclarft_(const char *direct, const char *storev, int *n, int *k,
                          const float  _Complex *v, int *iv, int *jv, int *descv,
                          const float  _Complex *tau, float  _Complex *t, int *it, int *jt, int *desct) {
    (void)iv; (void)jv; (void)descv; (void)it; (void)jt; (void)desct;
    int ldv = *n, ldt = *k;
    clarft_(direct, storev, n, k, v, &ldv, tau, t, &ldt);
}
FBR_EXPORT void pzlarft_(const char *direct, const char *storev, int *n, int *k,
                          const double _Complex *v, int *iv, int *jv, int *descv,
                          const double _Complex *tau, double _Complex *t, int *it, int *jt, int *desct) {
    (void)iv; (void)jv; (void)descv; (void)it; (void)jt; (void)desct;
    int ldv = *n, ldt = *k;
    zlarft_(direct, storev, n, k, v, &ldv, tau, t, &ldt);
}

/* p?larfg: generate Householder reflector */
FBR_EXPORT void pslarfg_(int *n, float  *alpha, int *iax, int *jax,
                          float  *x, int *ix, int *jx, int *descx, int *incx, float  *tau) {
    (void)iax; (void)jax; (void)ix; (void)jx; (void)descx;
    slarfg_(n, alpha, x, incx, tau);
}
FBR_EXPORT void pdlarfg_(int *n, double *alpha, int *iax, int *jax,
                          double *x, int *ix, int *jx, int *descx, int *incx, double *tau) {
    (void)iax; (void)jax; (void)ix; (void)jx; (void)descx;
    dlarfg_(n, alpha, x, incx, tau);
}
FBR_EXPORT void pclarfg_(int *n, float  _Complex *alpha, int *iax, int *jax,
                          float  _Complex *x, int *ix, int *jx, int *descx, int *incx, float  _Complex *tau) {
    (void)iax; (void)jax; (void)ix; (void)jx; (void)descx;
    clarfg_(n, alpha, x, incx, tau);
}
FBR_EXPORT void pzlarfg_(int *n, double _Complex *alpha, int *iax, int *jax,
                          double _Complex *x, int *ix, int *jx, int *descx, int *incx, double _Complex *tau) {
    (void)iax; (void)jax; (void)ix; (void)jx; (void)descx;
    zlarfg_(n, alpha, x, incx, tau);
}

/* p?lartg: generate Givens rotation */
FBR_EXPORT void pslartg_(float  *f, float  *g, float  *c, float  *s, float  *r) {
    slartg_(f, g, c, s, r);
}
FBR_EXPORT void pdlartg_(double *f, double *g, double *c, double *s, double *r) {
    dlartg_(f, g, c, s, r);
}
FBR_EXPORT void pclartg_(float  _Complex *f, float  _Complex *g, float  *c, float  _Complex *s, float  _Complex *r) {
    clartg_(f, g, c, s, r);
}
FBR_EXPORT void pzlartg_(double _Complex *f, double _Complex *g, double *c, double _Complex *s, double _Complex *r) {
    zlartg_(f, g, c, s, r);
}

/* p?lauum: compute product U'*U or L*L' of triangular factor */
FBR_EXPORT void pslauum_(const char *uplo, int *n, float  *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    slauum_(uplo, n, a, &lda, info);
}
FBR_EXPORT void pdlauum_(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    dlauum_(uplo, n, a, &lda, info);
}
FBR_EXPORT void pclauum_(const char *uplo, int *n, float  _Complex *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    clauum_(uplo, n, a, &lda, info);
}
FBR_EXPORT void pzlauum_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    zlauum_(uplo, n, a, &lda, info);
}

/* =====================================================================
 * GENERALIZED EIGENVALUE EXPERT DRIVERS
 * ===================================================================== */

/* p?sygvd: generalized symmetric eigenvalue problem (divide-and-conquer) */
FBR_EXPORT void pssygvd_(int *itype, const char *jobz, const char *uplo, int *n,
                          float  *a, int *ia, int *ja, int *desca,
                          float  *b, int *ib, int *jb, int *descb,
                          float  *w, float  *z, int *iz, int *jz, int *descz,
                          float  *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca; (void)ib; (void)jb; (void)descb;
    (void)iz; (void)jz; (void)descz;
    int lda = *n, ldb = *n;
    ssygvd_(itype, jobz, uplo, n, a, &lda, b, &ldb, w, work, lwork, iwork, liwork, info);
    if (*jobz == 'V' || *jobz == 'v') {
        memcpy(z, a, (size_t)(*n) * (*n) * sizeof(float));
    }
}
FBR_EXPORT void pdsygvd_(int *itype, const char *jobz, const char *uplo, int *n,
                          double *a, int *ia, int *ja, int *desca,
                          double *b, int *ib, int *jb, int *descb,
                          double *w, double *z, int *iz, int *jz, int *descz,
                          double *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca; (void)ib; (void)jb; (void)descb;
    (void)iz; (void)jz; (void)descz;
    int lda = *n, ldb = *n;
    dsygvd_(itype, jobz, uplo, n, a, &lda, b, &ldb, w, work, lwork, iwork, liwork, info);
    if (*jobz == 'V' || *jobz == 'v') {
        memcpy(z, a, (size_t)(*n) * (*n) * sizeof(double));
    }
}
FBR_EXPORT void pchegvd_(int *itype, const char *jobz, const char *uplo, int *n,
                          float  _Complex *a, int *ia, int *ja, int *desca,
                          float  _Complex *b, int *ib, int *jb, int *descb,
                          float  *w, float  _Complex *z, int *iz, int *jz, int *descz,
                          float  _Complex *work, int *lwork, float  *rwork, int *lrwork,
                          int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca; (void)ib; (void)jb; (void)descb;
    (void)iz; (void)jz; (void)descz;
    int lda = *n, ldb = *n;
    chegvd_(itype, jobz, uplo, n, a, &lda, b, &ldb, w, work, lwork, rwork, lrwork, iwork, liwork, info);
    if (*jobz == 'V' || *jobz == 'v') {
        memcpy(z, a, (size_t)(*n) * (*n) * sizeof(float _Complex));
    }
}
FBR_EXPORT void pzhegvd_(int *itype, const char *jobz, const char *uplo, int *n,
                          double _Complex *a, int *ia, int *ja, int *desca,
                          double _Complex *b, int *ib, int *jb, int *descb,
                          double *w, double _Complex *z, int *iz, int *jz, int *descz,
                          double _Complex *work, int *lwork, double *rwork, int *lrwork,
                          int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca; (void)ib; (void)jb; (void)descb;
    (void)iz; (void)jz; (void)descz;
    int lda = *n, ldb = *n;
    zhegvd_(itype, jobz, uplo, n, a, &lda, b, &ldb, w, work, lwork, rwork, lrwork, iwork, liwork, info);
    if (*jobz == 'V' || *jobz == 'v') {
        memcpy(z, a, (size_t)(*n) * (*n) * sizeof(double _Complex));
    }
}

/* p?sygvx: generalized symmetric eigenvalue problem (expert, selected range) */
FBR_EXPORT void pssygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n,
                          float  *a, int *ia, int *ja, int *desca,
                          float  *b, int *ib, int *jb, int *descb,
                          float  *vl, float  *vu, int *il, int *iu, float  *abstol,
                          int *m, float  *w, float  *z, int *iz, int *jz, int *descz,
                          float  *orfac, float  *work, int *lwork, int *iwork, int *liwork,
                          int *ifail, int *iclustr, float  *gap, int *info) {
    (void)ia; (void)ja; (void)desca; (void)ib; (void)jb; (void)descb;
    (void)iz; (void)jz; (void)descz; (void)orfac; (void)iclustr; (void)gap; (void)liwork;
    int lda = *n, ldb = *n, ldz = *n;
    ssygvx_(itype, jobz, range, uplo, n, a, &lda, b, &ldb, vl, vu, il, iu, abstol,
            m, w, z, &ldz, work, lwork, iwork, ifail, info);
}
FBR_EXPORT void pdsygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n,
                          double *a, int *ia, int *ja, int *desca,
                          double *b, int *ib, int *jb, int *descb,
                          double *vl, double *vu, int *il, int *iu, double *abstol,
                          int *m, double *w, double *z, int *iz, int *jz, int *descz,
                          double *orfac, double *work, int *lwork, int *iwork, int *liwork,
                          int *ifail, int *iclustr, double *gap, int *info) {
    (void)ia; (void)ja; (void)desca; (void)ib; (void)jb; (void)descb;
    (void)iz; (void)jz; (void)descz; (void)orfac; (void)iclustr; (void)gap; (void)liwork;
    int lda = *n, ldb = *n, ldz = *n;
    dsygvx_(itype, jobz, range, uplo, n, a, &lda, b, &ldb, vl, vu, il, iu, abstol,
            m, w, z, &ldz, work, lwork, iwork, ifail, info);
}
FBR_EXPORT void pchegvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n,
                          float  _Complex *a, int *ia, int *ja, int *desca,
                          float  _Complex *b, int *ib, int *jb, int *descb,
                          float  *vl, float  *vu, int *il, int *iu, float  *abstol,
                          int *m, float  *w, float  _Complex *z, int *iz, int *jz, int *descz,
                          float  *orfac, float  _Complex *work, int *lwork, float  *rwork, int *lrwork,
                          int *iwork, int *liwork, int *ifail, int *iclustr, float  *gap, int *info) {
    (void)ia; (void)ja; (void)desca; (void)ib; (void)jb; (void)descb;
    (void)iz; (void)jz; (void)descz; (void)orfac; (void)iclustr; (void)gap; (void)lrwork; (void)liwork;
    int lda = *n, ldb = *n, ldz = *n;
    chegvx_(itype, jobz, range, uplo, n, a, &lda, b, &ldb, vl, vu, il, iu, abstol,
            m, w, z, &ldz, work, lwork, rwork, iwork, ifail, info);
}
FBR_EXPORT void pzhegvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n,
                          double _Complex *a, int *ia, int *ja, int *desca,
                          double _Complex *b, int *ib, int *jb, int *descb,
                          double *vl, double *vu, int *il, int *iu, double *abstol,
                          int *m, double *w, double _Complex *z, int *iz, int *jz, int *descz,
                          double *orfac, double _Complex *work, int *lwork, double *rwork, int *lrwork,
                          int *iwork, int *liwork, int *ifail, int *iclustr, double *gap, int *info) {
    (void)ia; (void)ja; (void)desca; (void)ib; (void)jb; (void)descb;
    (void)iz; (void)jz; (void)descz; (void)orfac; (void)iclustr; (void)gap; (void)lrwork; (void)liwork;
    int lda = *n, ldb = *n, ldz = *n;
    zhegvx_(itype, jobz, range, uplo, n, a, &lda, b, &ldb, vl, vu, il, iu, abstol,
            m, w, z, &ldz, work, lwork, rwork, iwork, ifail, info);
}

/* =====================================================================
 * GENERAL NONSYMMETRIC EIGENVALUE DRIVERS
 * ===================================================================== */

/* p?geev: compute eigenvalues and eigenvectors of non-symmetric matrix */
FBR_EXPORT void psgeev_(const char *jobvl, const char *jobvr, int *n,
                         float  *a, int *ia, int *ja, int *desca,
                         float  *wr, float  *wi,
                         float  *vl, int *ivl, int *jvl, int *descvl,
                         float  *vr, int *ivr, int *jvr, int *descvr,
                         float  *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ivl; (void)jvl; (void)descvl; (void)ivr; (void)jvr; (void)descvr;
    int lda = *n, ldvl = *n, ldvr = *n;
    sgeev_(jobvl, jobvr, n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, lwork, info);
}
FBR_EXPORT void pdgeev_(const char *jobvl, const char *jobvr, int *n,
                         double *a, int *ia, int *ja, int *desca,
                         double *wr, double *wi,
                         double *vl, int *ivl, int *jvl, int *descvl,
                         double *vr, int *ivr, int *jvr, int *descvr,
                         double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ivl; (void)jvl; (void)descvl; (void)ivr; (void)jvr; (void)descvr;
    int lda = *n, ldvl = *n, ldvr = *n;
    dgeev_(jobvl, jobvr, n, a, &lda, wr, wi, vl, &ldvl, vr, &ldvr, work, lwork, info);
}
FBR_EXPORT void pcgeev_(const char *jobvl, const char *jobvr, int *n,
                         float  _Complex *a, int *ia, int *ja, int *desca,
                         float  _Complex *w,
                         float  _Complex *vl, int *ivl, int *jvl, int *descvl,
                         float  _Complex *vr, int *ivr, int *jvr, int *descvr,
                         float  _Complex *work, int *lwork, float  *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ivl; (void)jvl; (void)descvl; (void)ivr; (void)jvr; (void)descvr;
    int lda = *n, ldvl = *n, ldvr = *n;
    cgeev_(jobvl, jobvr, n, a, &lda, w, vl, &ldvl, vr, &ldvr, work, lwork, rwork, info);
}
FBR_EXPORT void pzgeev_(const char *jobvl, const char *jobvr, int *n,
                         double _Complex *a, int *ia, int *ja, int *desca,
                         double _Complex *w,
                         double _Complex *vl, int *ivl, int *jvl, int *descvl,
                         double _Complex *vr, int *ivr, int *jvr, int *descvr,
                         double _Complex *work, int *lwork, double *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ivl; (void)jvl; (void)descvl; (void)ivr; (void)jvr; (void)descvr;
    int lda = *n, ldvl = *n, ldvr = *n;
    zgeev_(jobvl, jobvr, n, a, &lda, w, vl, &ldvl, vr, &ldvr, work, lwork, rwork, info);
}
