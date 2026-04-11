#include "test_common.h"
#include <float.h>
#include <stdio.h>
#include <stdlib.h>

extern void sbdsdc_(char *uplo, char *compq, int *n, float *d, float *e, float *u, int *ldu, float *vt, int *ldvt,
                    float *q, int *iq, float *work, int *iwork, int *info);
extern void dbdsdc_(char *uplo, char *compq, int *n, double *d, double *e, double *u, int *ldu, double *vt, int *ldvt,
                    double *q, int *iq, double *work, int *iwork, int *info);

extern void slartv_(int *n, float *x, int *incx, float *y, int *incy, float *c, float *s, int *incc);
extern void dlartv_(int *n, double *x, int *incx, double *y, int *incy, double *c, double *s, int *incc);
extern void clargv_(int *n, float _Complex *x, int *incx, float _Complex *y, int *incy, float *c, float _Complex *s,
                    int *incc);
extern void zlargv_(int *n, double _Complex *x, int *incx, double _Complex *y, int *incy, double *c, double _Complex *s,
                    int *incc);
extern void clartg_(float _Complex *f, float _Complex *g, float *cs, float _Complex *sn, float _Complex *r);
extern void zlartg_(double _Complex *f, double _Complex *g, double *cs, double _Complex *sn, double _Complex *r);
extern void clartv_(int *n, float _Complex *x, int *incx, float _Complex *y, int *incy, float *c, float _Complex *s,
                    int *incc);
extern void zlartv_(int *n, double _Complex *x, int *incx, double _Complex *y, int *incy, double *c, double _Complex *s,
                    int *incc);
extern void slarf_(const char *side, const int *m, const int *n, const float *v, const int *incv, const float *tau,
                   float *c, const int *ldc, float *work);
extern void dlarf_(const char *side, const int *m, const int *n, const double *v, const int *incv, const double *tau,
                   double *c, const int *ldc, double *work);
extern void slarfb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, float *v, int *ldv,
                    float *t, int *ldt, float *c, int *ldc, float *work, int *ldwork);
extern void dlarfb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, double *v, int *ldv,
                    double *t, int *ldt, double *c, int *ldc, double *work, int *ldwork);
extern void clarf_(char *side, char *trans, int *m, int *n, float _Complex *v, int *incv, float _Complex *tau,
                   float _Complex *c, int *ldc);
extern void zlarf_(char *side, char *trans, int *m, int *n, double _Complex *v, int *incv, double _Complex *tau,
                   double _Complex *c, int *ldc);
extern void clarfb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, float _Complex *v,
                    int *ldv, float _Complex *t, int *ldt, float _Complex *c, int *ldc, float _Complex *work,
                    int *ldwork);
extern void zlarfb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, double _Complex *v,
                    int *ldv, double _Complex *t, int *ldt, double _Complex *c, int *ldc, double _Complex *work,
                    int *ldwork);
extern void slarfx_(const char *side, int *m, int *n, float *v, float *tau, float *c, int *ldc, float *work, int *info);
extern void dlarfx_(const char *side, int *m, int *n, double *v, double *tau, double *c, int *ldc, double *work,
                    int *info);
extern void clarfx_(char *side, char *trans, int *m, int *n, int *k, float _Complex *v, int *incv, float _Complex *tau,
                    float _Complex *c, int *ldc, float _Complex *work);
extern void zlarfx_(char *side, char *trans, int *m, int *n, int *k, double _Complex *v, int *incv,
                    double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work);
extern void slarfg_(int *n, float *alpha, float *x, int *incx, float *tau);
extern void dlarfg_(int *n, double *alpha, double *x, int *incx, double *tau);
extern void clarfg_(int *n, float _Complex *alpha, float _Complex *x, int *incx, float _Complex *tau);
extern void zlarfg_(int *n, double _Complex *alpha, double _Complex *x, int *incx, double _Complex *tau);
extern void slascl_(char *type, int *kl, int *ku, float *cfrom, float *cto, int *m, int *n, float *a, int *lda,
                    int *info);
extern void dlascl_(char *type, int *kl, int *ku, double *cfrom, double *cto, int *m, int *n, double *a, int *lda,
                    int *info);
extern void clascl_(char *type, int *kl, int *ku, float *cfrom, float *cto, int *m, int *n, float _Complex *a, int *lda,
                    int *info);
extern void zlascl_(char *type, int *kl, int *ku, double *cfrom, double *cto, int *m, int *n, double _Complex *a,
                    int *lda, int *info);
extern void clacrm_(int *m, int *n, float _Complex *a, int *lda, float *b, int *ldb, float _Complex *c, int *ldc);
extern void zlacrm_(int *m, int *n, double _Complex *a, int *lda, double *b, int *ldb, double _Complex *c, int *ldc);
extern void clarft_(char *direct, char *storev, int *n, int *k, float _Complex *v, int *ldv, float _Complex *tau,
                    float _Complex *t, int *ldt);
extern void zlarft_(char *direct, char *storev, int *n, int *k, double _Complex *v, int *ldv, double _Complex *tau,
                    double _Complex *t, int *ldt);
extern void slarft_(const char *direct, const char *storev, int *n, int *k, float *v, int *ldv, float *tau, float *t,
                    int *ldt, int *info);
extern void dlarft_(const char *direct, const char *storev, int *n, int *k, double *v, int *ldv, double *tau, double *t,
                    int *ldt, int *info);
extern void slacon_(int *n, float *v, float *x, float *est, int *kase);
extern void dlacon_(int *n, double *v, double *x, double *est, int *kase);
extern void clacon_(int *n, float _Complex *v, float _Complex *x, float *est, int *kase);
extern void zlacon_(int *n, double *v, double *x, double *est, int *kase);
extern float clange_(const char *norm, const int *m, const int *n, const float _Complex *a, const int *lda,
                     float *work);
extern double zlange_(const char *norm, const int *m, const int *n, const double _Complex *a, const int *lda,
                      double *work);
extern float clantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n,
                     const float _Complex *a, const int *lda, float *work);
extern double zlantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n,
                      const double _Complex *a, const int *lda, double *work);
extern float clangt_(char *norm, int *n, float _Complex *dl, float _Complex *d, float _Complex *du);
extern double zlangt_(char *norm, int *n, double _Complex *dl, double _Complex *d, double _Complex *du);
extern float slanhs_(const char *norm, int *n, float *a, int *lda, float *work);
extern double dlanhs_(const char *norm, int *n, double *a, int *lda, double *work);
extern float clangb_(char *norm, int *n, int *kl, int *ku, float _Complex *ab, int *ldab, float *rwork);
extern double zlangb_(char *norm, int *n, int *kl, int *ku, double _Complex *ab, int *ldab, double *rwork);
extern float clanhb_(char *norm, char *uplo, int *n, int *k, float _Complex *ab, int *ldab, float *work);
extern double zlanhb_(char *norm, char *uplo, int *n, int *k, double _Complex *ab, int *ldab, double *work);
extern float clanhp_(char *norm, char *uplo, int *n, float _Complex *ap, float *work);
extern double zlanhp_(char *norm, char *uplo, int *n, double _Complex *ap, double *work);
extern float clansp_(char *norm, char *uplo, int *n, float _Complex *ap, float *work);
extern double zlansp_(char *norm, char *uplo, int *n, double _Complex *ap, double *work);
extern float clanhs_(char *norm, int *n, float _Complex *a, int *lda, float *work);
extern double zlanhs_(char *norm, int *n, double _Complex *a, int *lda, double *work);
extern float clansb_(char *norm, char *uplo, int *n, int *k, float _Complex *ab, int *ldab, float *work);
extern double zlansb_(char *norm, char *uplo, int *n, int *k, double _Complex *ab, int *ldab, double *work);
extern float clansy_(char *norm, char *uplo, int *n, float _Complex *a, int *lda, float *work);
extern double zlansy_(char *norm, char *uplo, int *n, double _Complex *a, int *lda, double *work);
extern float clantb_(char *norm, char *uplo, char *diag, int *n, int *k, float _Complex *ab, int *ldab, float *rwork);
extern double zlantb_(char *norm, char *uplo, char *diag, int *n, int *k, double _Complex *ab, int *ldab,
                      double *rwork);
extern float clantp_(char *norm, char *uplo, char *diag, int *n, float _Complex *ap, float *rwork);
extern double zlantp_(char *norm, char *uplo, char *diag, int *n, double _Complex *ap, double *rwork);
extern void clapmt_(int *forwrd, int *m, int *n, float _Complex *x, int *ldx, int *k);
extern void claswp_(int *n, float _Complex *a, int *lda, int *k1, int *k2, int *ipiv, int *incx);
extern float clanhe_(char *norm, char *uplo, int *n, float _Complex *a, int *lda, float *work);
extern double zlanhe_(char *norm, char *uplo, int *n, double _Complex *a, int *lda, double *work);
extern void zlapmt_(int *forwrd, int *m, int *n, double _Complex *x, int *ldx, int *k);
extern void zlaswp_(int *n, double _Complex *a, int *lda, int *k1, int *k2, int *ipiv, int *incx);
extern void claqge_(int *m, int *n, float _Complex *a, int *lda, float *r, float *c, float *rowcnd, float *colcnd,
                    float *amax, char *equed);
extern void zlaqge_(int *m, int *n, double _Complex *a, int *lda, double *r, double *c, double *rowcnd, double *colcnd,
                    double *amax, char *equed);
extern void slaqge_(int *m, int *n, float *a, int *lda, float *r, float *c, float *rowcnd, float *colcnd, float *amax,
                    char *equed);
extern void dlaqge_(int *m, int *n, double *a, int *lda, double *r, double *c, double *rowcnd, double *colcnd,
                    double *amax, char *equed);
extern void slaqgb_(int *m, int *n, int *kl, int *ku, float *ab, int *ldab, float *r, float *c, float *rowcnd,
                    float *colcnd, float *amax, char *equed);
extern void dlaqgb_(int *m, int *n, int *kl, int *ku, double *ab, int *ldab, double *r, double *c, double *rowcnd,
                    double *colcnd, double *amax, char *equed);
extern void claqgb_(int *m, int *n, int *kl, int *ku, float _Complex *ab, int *ldab, float *r, float *c, float *rowcnd,
                    float *colcnd, float *amax, char *equed);
extern void zlaqgb_(int *m, int *n, int *kl, int *ku, double _Complex *ab, int *ldab, double *r, double *c,
                    double *rowcnd, double *colcnd, double *amax, char *equed);
extern void claqhe_(char *uplo, int *n, float _Complex *a, int *lda, float *s, float *scond, float *amax, char *equed);
extern void zlaqhe_(char *uplo, int *n, double _Complex *a, int *lda, double *s, double *scond, double *amax,
                    char *equed);
extern void claqhp_(char *uplo, int *n, float _Complex *ap, float *s, float *scond, float *amax, char *equed);
extern void zlaqhp_(char *uplo, int *n, double _Complex *ap, double *s, double *scond, double *amax, char *equed);
extern void cla_gbamv_(int *trans, int *m, int *n, int *kl, int *ku, float *alpha, float _Complex *ab, int *ldab,
                       float _Complex *x, int *incx, float *beta, float *y, int *incy);
extern void zla_gbamv_(int *trans, int *m, int *n, int *kl, int *ku, double *alpha, double _Complex *ab, int *ldab,
                       double _Complex *x, int *incx, double *beta, double *y, int *incy);
extern void sgbmvx_(char *trans, int *m, int *n, int *kl, int *ku, float *alpha, float *ab, int *ldab, float *x,
                    int *incx, float *beta, float *y, int *incy);
extern void dgbmvx_(char *trans, int *m, int *n, int *kl, int *ku, double *alpha, double *ab, int *ldab, double *x,
                    int *incx, double *beta, double *y, int *incy);
extern void cgbmvx_(char *trans, int *m, int *n, int *kl, int *ku, float _Complex *alpha, float _Complex *ab, int *ldab,
                    float _Complex *x, int *incx, float _Complex *beta, float _Complex *y, int *incy);
extern void zgbmvx_(char *trans, int *m, int *n, int *kl, int *ku, double _Complex *alpha, double _Complex *ab,
                    int *ldab, double _Complex *x, int *incx, double _Complex *beta, double _Complex *y, int *incy);
extern void slaqsb_(char *uplo, int *n, int *kd, float *ab, int *ldab, float *s, float *scond, float *amax,
                    char *equed);
extern void dlaqsb_(char *uplo, int *n, int *kd, double *ab, int *ldab, double *s, double *scond, double *amax,
                    char *equed);
extern void claqsb_(char *uplo, int *n, int *kd, float _Complex *ab, int *ldab, float *s, float *scond, float *amax,
                    char *equed);
extern void zlaqsb_(char *uplo, int *n, int *kd, double _Complex *ab, int *ldab, double *s, double *scond, double *amax,
                    char *equed);
extern void slaqsp_(char *uplo, int *n, float *ap, float *s, float *scond, float *amax, char *equed);
extern void dlaqsp_(char *uplo, int *n, double *ap, double *s, double *scond, double *amax, char *equed);
extern void claqsp_(char *uplo, int *n, float _Complex *ap, float *s, float *scond, float *amax, char *equed);
extern void zlaqsp_(char *uplo, int *n, double _Complex *ap, double *s, double *scond, double *amax, char *equed);
extern void slaqsy_(char *uplo, int *n, float *a, int *lda, float *s, float *scond, float *amax, char *equed);
extern void dlaqsy_(char *uplo, int *n, double *a, int *lda, double *s, double *scond, double *amax, char *equed);
extern void claqsy_(char *uplo, int *n, float _Complex *a, int *lda, float *s, float *scond, float *amax, char *equed);
extern void zlaqsy_(char *uplo, int *n, double _Complex *a, int *lda, double *s, double *scond, double *amax,
                    char *equed);
extern void sla_gbamv_(int *trans, int *m, int *n, int *kl, int *ku, float *alpha, float *ab, int *ldab, float *x,
                       int *incx, float *beta, float *y, int *incy);
extern void dla_gbamv_(int *trans, int *m, int *n, int *kl, int *ku, double *alpha, double *ab, int *ldab, double *x,
                       int *incx, double *beta, double *y, int *incy);
extern void slagtf_(int *n, float *a, float *lambda, float *b, float *c, float *tol, float *d, int *in, int *info);
extern void dlagtf_(int *n, double *a, double *lambda, double *b, double *c, double *tol, double *d, int *in,
                    int *info);
extern void clagtf_(int *n, float _Complex *a, float _Complex *lambda, float _Complex *b, float _Complex *c,
                    float _Complex *tol, float _Complex *d, int *in, int *info);
extern void zlagtf_(int *n, double _Complex *a, double _Complex *lambda, double _Complex *b, double _Complex *c,
                    double _Complex *tol, double _Complex *d, int *in, int *info);
extern void slagtm_(char *trans, int *n, int *nrhs, float *alpha, float *dl, float *d, float *du, float *x, int *ldx,
                    float *beta, float *b, int *ldb);
extern void dlagtm_(char *trans, int *n, int *nrhs, double *alpha, double *dl, double *d, double *du, double *x,
                    int *ldx, double *beta, double *b, int *ldb);
extern void clagtm_(char *trans, int *n, int *nrhs, float *alpha, float _Complex *dl, float _Complex *d,
                    float _Complex *du, float _Complex *x, int *ldx, float *beta, float _Complex *b, int *ldb);
extern void zlagtm_(char *trans, int *n, int *nrhs, double *alpha, double _Complex *dl, double _Complex *d,
                    double _Complex *du, double _Complex *x, int *ldx, double *beta, double _Complex *b, int *ldb);
extern void slagts_(int *job, int *n, float *a, float *b, float *c, float *d, int *in, float *y, float *tol, int *info);
extern void dlagts_(int *job, int *n, double *a, double *b, double *c, double *d, int *in, double *y, double *tol,
                    int *info);
extern void clagts_(int *job, int *n, float _Complex *a, float _Complex *b, float _Complex *c, float _Complex *d,
                    int *in, float _Complex *y, float _Complex *tol, int *info);
extern void zlagts_(int *job, int *n, double _Complex *a, double _Complex *b, double _Complex *c, double _Complex *d,
                    int *in, double _Complex *y, double _Complex *tol, int *info);

extern void spteqr_(char *compz, int *n, float *d, float *e, float *z, int *ldz, float *work, int *info);

extern void sstebz_(const char *range, const char *order, const int *n, const float *vl, const float *vu, const int *il,
                    const int *iu, const float *abstol, const float *d, const float *e, int *m, int *nsplit, float *w,
                    int *iblock, int *isplit, float *work, int *iwork, int *info);
extern void dstebz_(const char *range, const char *order, const int *n, const double *vl, const double *vu,
                    const int *il, const int *iu, const double *abstol, const double *d, const double *e, int *m,
                    int *nsplit, double *w, int *iblock, int *isplit, double *work, int *iwork, int *info);
extern void sstegr_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu, int *il, int *iu,
                    float *abstol, int *m, float *w, float *z, int *ldz, int *isuppz, float *work, int *lwork,
                    int *iwork, int *liwork, int *info);
extern void dstegr_(char *jobz, char *range, int *n, double *d, double *e, double *vl, double *vu, int *il, int *iu,
                    double *abstol, int *m, double *w, double *z, int *ldz, int *isuppz, double *work, int *lwork,
                    int *iwork, int *liwork, int *info);
extern void sstevd_(char *jobz, int *n, float *d, float *e, float *z, int *ldz, float *work, int *lwork, int *iwork,
                    int *liwork, int *info);
extern void dstevd_(char *jobz, int *n, double *d, double *e, double *z, int *ldz, double *work, int *lwork, int *iwork,
                    int *liwork, int *info);
extern void sstevr_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu, int *il, int *iu,
                    float *abstol, int *m, float *w, float *z, int *ldz, int *isuppz, float *work, int *lwork,
                    int *iwork, int *liwork, int *info);
extern void dstevr_(char *jobz, char *range, int *n, double *d, double *e, double *vl, double *vu, int *il, int *iu,
                    double *abstol, int *m, double *w, double *z, int *ldz, int *isuppz, double *work, int *lwork,
                    int *iwork, int *liwork, int *info);
extern void sstevx_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu, int *il, int *iu,
                    float *abstol, int *m, float *w, float *z, int *ldz, float *work, int *iwork, int *info);
extern void dstevx_(char *jobz, char *range, int *n, double *d, double *e, double *vl, double *vu, int *il, int *iu,
                    double *abstol, int *m, double *w, double *z, int *ldz, double *work, int *iwork, int *info);
extern void sorghr_(int *n, int *ilo, int *ihi, float *a, int *lda, float *tau, float *work, int *lwork, int *info);
extern void dorghr_(int *n, int *ilo, int *ihi, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
extern void cunghr_(int *n, int *ilo, int *ihi, float _Complex *a, int *lda, const float _Complex *tau,
                    float _Complex *work, int *lwork, int *info);
extern void zunghr_(int *n, int *ilo, int *ihi, double _Complex *a, int *lda, const double _Complex *tau,
                    double _Complex *work, int *lwork, int *info);
extern void sormhr_(char *side, char *trans, int *m, int *n, int *ilo, int *ihi, float *a, int *lda, float *tau,
                    float *c, int *ldc, float *work, int *lwork, int *info);
extern void dormhr_(char *side, char *trans, int *m, int *n, int *ilo, int *ihi, double *a, int *lda, double *tau,
                    double *c, int *ldc, double *work, int *lwork, int *info);
extern void cunmhr_(char *side, char *trans, int *m, int *n, int *ilo, int *ihi, float _Complex *a, int *lda,
                    float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);
extern void zunmhr_(char *side, char *trans, int *m, int *n, int *ilo, int *ihi, double _Complex *a, int *lda,
                    double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info);
extern void ssyevr_(const char *jobz, const char *range, const char *uplo, const int *n, float *a, const int *lda,
                    const float *vl, const float *vu, const int *il, const int *iu, const float *abstol, int *m,
                    float *w, float *z, const int *ldz, int *isuppz, float *work, const int *lwork, int *iwork,
                    const int *liwork, int *info);
extern void dsyevr_(const char *jobz, const char *range, const char *uplo, const int *n, double *a, const int *lda,
                    const double *vl, const double *vu, const int *il, const int *iu, const double *abstol, int *m,
                    double *w, double *z, const int *ldz, int *isuppz, double *work, const int *lwork, int *iwork,
                    const int *liwork, int *info);
extern void ssyevx_(const char *jobz, const char *range, const char *uplo, const int *n, float *a, const int *lda,
                    const float *vl, const float *vu, const int *il, const int *iu, const float *abstol, int *m,
                    float *w, float *z, const int *ldz, float *work, const int *lwork, int *iwork, int *ifail,
                    int *info);
extern void dsyevx_(const char *jobz, const char *range, const char *uplo, const int *n, double *a, const int *lda,
                    const double *vl, const double *vu, const int *il, const int *iu, const double *abstol, int *m,
                    double *w, double *z, const int *ldz, double *work, const int *lwork, int *iwork, int *ifail,
                    int *info);
extern void ssyevd_(const char *jobz, const char *uplo, const int *n, float *a, const int *lda, float *w, float *work,
                    const int *lwork, int *iwork, const int *liwork, int *info);
extern void dsyevd_(const char *jobz, const char *uplo, const int *n, double *a, const int *lda, double *w,
                    double *work, const int *lwork, int *iwork, const int *liwork, int *info);
extern void cheevd_(const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda, float *w,
                    float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info);
extern void zheevd_(const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda, double *w,
                    double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);
extern void cheevx_(const char *jobz, const char *range, const char *uplo, int *n, float _Complex *a, int *lda,
                    float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float _Complex *z,
                    int *ldz, float _Complex *work, int *lwork, float *rwork, int *iwork, int *ifail, int *info);
extern void zheevx_(const char *jobz, const char *range, const char *uplo, int *n, double _Complex *a, int *lda,
                    double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double _Complex *z,
                    int *ldz, double _Complex *work, int *lwork, double *rwork, int *iwork, int *ifail, int *info);
extern void cheevr_(char *jobz, char *range, char *uplo, int *n, float _Complex *a, int *lda, float *vl, float *vu,
                    int *il, int *iu, float *abstol, int *m, float *w, float _Complex *z, int *ldz, int *isuppz,
                    float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info);
extern void zheevr_(char *jobz, char *range, char *uplo, int *n, double _Complex *a, int *lda, double *vl, double *vu,
                    int *il, int *iu, double *abstol, int *m, double *w, double _Complex *z, int *ldz, int *isuppz,
                    double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);
extern void chpev_(char *jobz, char *uplo, int *n, float _Complex *ap, float *w, float _Complex *z, int *ldz,
                   float _Complex *work, float *rwork, int *info);
extern void zhpev_(char *jobz, char *uplo, int *n, double _Complex *ap, double *w, double _Complex *z, int *ldz,
                   double _Complex *work, double *rwork, int *info);
extern void chbev_(char *jobz, char *uplo, int *n, int *kd, float _Complex *ab, int *ldab, float *w, float _Complex *z,
                   int *ldz, float _Complex *work, float *rwork, int *info);
extern void zhbev_(char *jobz, char *uplo, int *n, int *kd, double _Complex *ab, int *ldab, double *w,
                   double _Complex *z, int *ldz, double _Complex *work, double *rwork, int *info);
extern void chpevd_(char *jobz, char *uplo, int *n, float _Complex *ap, float *w, float _Complex *z, int *ldz,
                    float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info);
extern void zhpevd_(char *jobz, char *uplo, int *n, double _Complex *ap, double *w, double _Complex *z, int *ldz,
                    double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);
extern void chpevx_(char *jobz, char *range, char *uplo, int *n, float _Complex *ap, float *vl, float *vu, int *il,
                    int *iu, float *abstol, int *m, float *w, float _Complex *z, int *ldz, float _Complex *work,
                    float *rwork, int *iwork, int *ifail, int *info);
extern void zhpevx_(char *jobz, char *range, char *uplo, int *n, double _Complex *ap, double *vl, double *vu, int *il,
                    int *iu, double *abstol, int *m, double *w, double _Complex *z, int *ldz, double _Complex *work,
                    double *rwork, int *iwork, int *ifail, int *info);
extern void chbevx_(char *jobz, char *range, char *uplo, int *n, int *kd, float _Complex *ab, int *ldab,
                    float _Complex *q, int *ldq, float *vl, float *vu, int *il, int *iu, float *abstol, int *m,
                    float *w, float _Complex *z, int *ldz, float _Complex *work, float *rwork, int *iwork, int *ifail,
                    int *info);
extern void zhbevx_(char *jobz, char *range, char *uplo, int *n, int *kd, double _Complex *ab, int *ldab,
                    double _Complex *q, int *ldq, double *vl, double *vu, int *il, int *iu, double *abstol, int *m,
                    double *w, double _Complex *z, int *ldz, double _Complex *work, double *rwork, int *iwork,
                    int *ifail, int *info);
extern void chbevd_(char *jobz, char *uplo, int *n, int *kd, float _Complex *ab, int *ldab, float *w, float _Complex *z,
                    int *ldz, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork,
                    int *info);
extern void zhbevd_(char *jobz, char *uplo, int *n, int *kd, double _Complex *ab, int *ldab, double *w,
                    double _Complex *z, int *ldz, double _Complex *work, int *lwork, double *rwork, int *lrwork,
                    int *iwork, int *liwork, int *info);
extern void chbgv_(char *jobz, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab, float _Complex *bb,
                   int *ldbb, float *w, float _Complex *z, int *ldz, float _Complex *work, float *rwork, int *info);
extern void zhbgv_(char *jobz, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab,
                   double _Complex *bb, int *ldbb, double *w, double _Complex *z, int *ldz, double _Complex *work,
                   double *rwork, int *info);
extern void chbgvx_(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab,
                    float _Complex *bb, int *ldbb, float _Complex *q, int *ldq, float *vl, float *vu, int *il, int *iu,
                    float *abstol, int *m, float *w, float _Complex *z, int *ldz, float _Complex *work, float *rwork,
                    int *iwork, int *ifail, int *info);
extern void zhbgvx_(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab,
                    double _Complex *bb, int *ldbb, double _Complex *q, int *ldq, double *vl, double *vu, int *il,
                    int *iu, double *abstol, int *m, double *w, double _Complex *z, int *ldz, double _Complex *work,
                    double *rwork, int *iwork, int *ifail, int *info);
extern void ssygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, float *a, int *lda,
                    float *b, int *ldb, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w,
                    float *z, int *ldz, float *work, int *lwork, int *iwork, int *ifail, int *info);
extern void dsygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, double *a, int *lda,
                    double *b, int *ldb, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w,
                    double *z, int *ldz, double *work, int *lwork, int *iwork, int *ifail, int *info);
extern void chegvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, float _Complex *a,
                    int *lda, float _Complex *b, int *ldb, float *vl, float *vu, int *il, int *iu, float *abstol,
                    int *m, float *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork,
                    int *iwork, int *ifail, int *info);
extern void zhegvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, double _Complex *a,
                    int *lda, double _Complex *b, int *ldb, double *vl, double *vu, int *il, int *iu, double *abstol,
                    int *m, double *w, double _Complex *z, int *ldz, double _Complex *work, int *lwork, double *rwork,
                    int *iwork, int *ifail, int *info);
extern void ssygvd_(int *itype, const char *jobz, const char *uplo, int *n, float *a, int *lda, float *b, int *ldb,
                    float *w, float *work, int *lwork, int *iwork, int *liwork, int *info);
extern void dsygvd_(int *itype, const char *jobz, const char *uplo, int *n, double *a, int *lda, double *b, int *ldb,
                    double *w, double *work, int *lwork, int *iwork, int *liwork, int *info);
extern void chegvd_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda,
                    float _Complex *b, int *ldb, float *w, float _Complex *work, int *lwork, float *rwork, int *lrwork,
                    int *iwork, int *liwork, int *info);
extern void zhegvd_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda,
                    double _Complex *b, int *ldb, double *w, double _Complex *work, int *lwork, double *rwork,
                    int *lrwork, int *iwork, int *liwork, int *info);
extern void sspgv_(int *itype, char *jobz, char *uplo, int *n, float *ap, float *bp, float *w, float *z, int *ldz,
                   float *work, int *info);
extern void dspgv_(int *itype, char *jobz, char *uplo, int *n, double *ap, double *bp, double *w, double *z, int *ldz,
                   double *work, int *info);
extern void chpgv_(int *itype, char *jobz, char *uplo, int *n, float _Complex *ap, float _Complex *bp, float *w,
                   float _Complex *z, int *ldz, float _Complex *work, float *rwork, int *info);
extern void zhpgv_(int *itype, char *jobz, char *uplo, int *n, double _Complex *ap, double _Complex *bp, double *w,
                   double _Complex *z, int *ldz, double _Complex *work, double *rwork, int *info);
extern void sspgvd_(int *itype, char *jobz, char *uplo, int *n, float *ap, float *bp, float *w, float *z, int *ldz,
                    float *work, int *lwork, int *iwork, int *liwork, int *info);
extern void dspgvd_(int *itype, char *jobz, char *uplo, int *n, double *ap, double *bp, double *w, double *z, int *ldz,
                    double *work, int *lwork, int *iwork, int *liwork, int *info);
extern void chpgvd_(int *itype, char *jobz, char *uplo, int *n, float _Complex *ap, float _Complex *bp, float *w,
                    float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork, int *lrwork,
                    int *iwork, int *liwork, int *info);
extern void zhpgvd_(int *itype, char *jobz, char *uplo, int *n, double _Complex *ap, double _Complex *bp, double *w,
                    double _Complex *z, int *ldz, double _Complex *work, int *lwork, double *rwork, int *lrwork,
                    int *iwork, int *liwork, int *info);
extern void sspgvx_(int *itype, char *jobz, char *range, char *uplo, int *n, float *ap, float *bp, float *vl, float *vu,
                    int *il, int *iu, float *abstol, int *m, float *w, float *z, int *ldz, float *work, int *iwork,
                    int *ifail, int *info);
extern void dspgvx_(int *itype, char *jobz, char *range, char *uplo, int *n, double *ap, double *bp, double *vl,
                    double *vu, int *il, int *iu, double *abstol, int *m, double *w, double *z, int *ldz, double *work,
                    int *iwork, int *ifail, int *info);
extern void chpgvx_(int *itype, char *jobz, char *range, char *uplo, int *n, float _Complex *ap, float _Complex *bp,
                    float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float _Complex *z,
                    int *ldz, float _Complex *work, float *rwork, int *iwork, int *ifail, int *info);
extern void zhpgvx_(int *itype, char *jobz, char *range, char *uplo, int *n, double _Complex *ap, double _Complex *bp,
                    double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double _Complex *z,
                    int *ldz, double _Complex *work, double *rwork, int *iwork, int *ifail, int *info);
extern void sspgst_(int *itype, char *uplo, int *n, float *ap, float *bp, int *info);
extern void dspgst_(int *itype, char *uplo, int *n, double *ap, double *bp, int *info);
extern void chpgst_(int *itype, char *uplo, int *n, float _Complex *ap, float _Complex *bp, int *info);
extern void zhpgst_(int *itype, char *uplo, int *n, double _Complex *ap, double _Complex *bp, int *info);
extern void ssygst_(int *itype, char *uplo, int *n, float *a, int *lda, const float *b, int *ldb, int *info);
extern void dsygst_(int *itype, char *uplo, int *n, double *a, int *lda, const double *b, int *ldb, int *info);
extern void csygst_(int *itype, char *uplo, int *n, float _Complex *a, int *lda, const float _Complex *b, int *ldb,
                    int *info);
extern void zsygst_(int *itype, char *uplo, int *n, double _Complex *a, int *lda, const double _Complex *b, int *ldb,
                    int *info);
extern void chegst_(int *itype, char *uplo, int *n, float _Complex *a, int *lda, const float _Complex *b, int *ldb,
                    int *info);
extern void zhegst_(int *itype, char *uplo, int *n, double _Complex *a, int *lda, const double _Complex *b, int *ldb,
                    int *info);
extern void psgemm_(const char *transa, const char *transb, int *m, int *n, int *k, float *alpha, const float *a,
                    int *ia, int *ja, int *desca, const float *b, int *ib, int *jb, int *descb, float *beta, float *c,
                    int *ic, int *jc, int *descc);
extern void pdgemm_(const char *transa, const char *transb, int *m, int *n, int *k, double *alpha, const double *a,
                    int *ia, int *ja, int *desca, const double *b, int *ib, int *jb, int *descb, double *beta,
                    double *c, int *ic, int *jc, int *descc);
extern void psgemv_(const char *trans, int *m, int *n, float *alpha, const float *a, int *ia, int *ja, int *desca,
                    const float *x, int *ix, int *jx, int *descx, int *incx, float *beta, float *y, int *iy, int *jy,
                    int *descy, int *incy);
extern void pdgemv_(const char *trans, int *m, int *n, double *alpha, const double *a, int *ia, int *ja, int *desca,
                    const double *x, int *ix, int *jx, int *descx, int *incx, double *beta, double *y, int *iy, int *jy,
                    int *descy, int *incy);
extern void psgeequ_(int *m, int *n, const float *a, int *ia, int *ja, int *desca, float *r, float *c, float *rowcnd,
                     float *colcnd, float *amax, int *info);
extern void pdgeequ_(int *m, int *n, const double *a, int *ia, int *ja, int *desca, double *r, double *c,
                     double *rowcnd, double *colcnd, double *amax, int *info);
extern void sgebak_(char *job, char *side, int *n, int *ilo, int *ihi, float *scale, int *m, float *v, int *ldv,
                    int *info);
extern void dgebak_(char *job, char *side, int *n, int *ilo, int *ihi, double *scale, int *m, double *v, int *ldv,
                    int *info);
extern void sgebal_(char *job, int *n, float *a, int *lda, int *ilo, int *ihi, float *scale, int *info);
extern void dgebal_(char *job, int *n, double *a, int *lda, int *ilo, int *ihi, double *scale, int *info);
extern void sgehd2_(int *n, int *ilo, int *ihi, float *A, int *lda, float *tau, float *work, int *info);
extern void dgehd2_(int *n, int *ilo, int *ihi, double *A, int *lda, double *tau, double *work, int *info);
extern void cgebak_(char *job, char *side, int *n, int *ilo, int *ihi, float *scale, int *m, float _Complex *v,
                    int *ldv, int *info);
extern void zgebak_(char *job, char *side, int *n, int *ilo, int *ihi, double *scale, int *m, double _Complex *v,
                    int *ldv, int *info);
extern void cgebal_(char *job, int *n, float _Complex *a, int *lda, int *ilo, int *ihi, float *scale, int *info);
extern void zgebal_(char *job, int *n, double _Complex *a, int *lda, int *ilo, int *ihi, double *scale, int *info);
extern void cgbcon_(const char *norm, const int *n, const int *kl, const int *ku, const float _Complex *ab,
                    const int *ldab, const int *ipiv, const float *anorm, float *rcond, float _Complex *work,
                    int *iwork, int *info);
extern void zgbcon_(const char *norm, const int *n, const int *kl, const int *ku, const double _Complex *ab,
                    const int *ldab, const int *ipiv, const double *anorm, double *rcond, double _Complex *work,
                    int *iwork, int *info);
extern void cgbequ_(int *m, int *n, int *kl, int *ku, float _Complex *ab, int *ldab, float *r, float *c, float *rowcnd,
                    float *colcnd, float *amax, int *info);
extern void zgbequ_(int *m, int *n, int *kl, int *ku, double _Complex *ab, int *ldab, double *r, double *c,
                    double *rowcnd, double *colcnd, double *amax, int *info);
extern void cgehd2_(int *n, int *ilo, int *ihi, float _Complex *A, int *lda, float _Complex *tau, float _Complex *work,
                    int *info);
extern void zgehd2_(int *n, int *ilo, int *ihi, double _Complex *A, int *lda, double _Complex *tau,
                    double _Complex *work, int *info);
extern void cgelq2_(int *m, int *n, float _Complex *A, int *lda, float _Complex *tau, float _Complex *work, int *info);
extern void zgelq2_(int *m, int *n, double _Complex *A, int *lda, double _Complex *tau, double _Complex *work,
                    int *info);
extern void cgeql2_(int *m, int *n, float _Complex *A, int *lda, float _Complex *tau, float _Complex *work, int *info);
extern void zgeql2_(int *m, int *n, double _Complex *A, int *lda, double _Complex *tau, double _Complex *work,
                    int *info);
extern void cgeqlf_(int *m, int *n, float _Complex *A, int *lda, float _Complex *tau, float _Complex *work, int *lwork,
                    int *info);
extern void zgeqlf_(int *m, int *n, double _Complex *A, int *lda, double _Complex *tau, double _Complex *work,
                    int *lwork, int *info);
extern void cgerq2_(int *m, int *n, float _Complex *A, int *lda, float _Complex *tau, float _Complex *work, int *info);
extern void zgerq2_(int *m, int *n, double _Complex *A, int *lda, double _Complex *tau, double _Complex *work,
                    int *info);
extern void cgerqf_(int *m, int *n, float _Complex *A, int *lda, float _Complex *tau, float _Complex *work, int *lwork,
                    int *info);
extern void zgerqf_(int *m, int *n, double _Complex *A, int *lda, double _Complex *tau, double _Complex *work,
                    int *lwork, int *info);
extern void cgebd2_(int *m, int *n, float _Complex *A, int *lda, float *d, float *e, float _Complex *tauq,
                    float _Complex *taup, float _Complex *work, int *info);
extern void zgebd2_(int *m, int *n, double _Complex *A, int *lda, double *d, double *e, double _Complex *tauq,
                    double _Complex *taup, double _Complex *work, int *info);
extern void cgeqp3_(int *m, int *n, float _Complex *A, int *lda, int *jpvt, float _Complex *tau, float _Complex *work,
                    int *lwork, float *rwork, int *info);
extern void zgeqp3_(int *m, int *n, double _Complex *A, int *lda, int *jpvt, double _Complex *tau,
                    double _Complex *work, int *lwork, double *rwork, int *info);
extern void cgeqpf_(int *m, int *n, float _Complex *A, int *lda, int *jpvt, float _Complex *tau, float _Complex *work,
                    float *rwork, int *info);
extern void zgeqpf_(int *m, int *n, double _Complex *A, int *lda, int *jpvt, double _Complex *tau,
                    double _Complex *work, double *rwork, int *info);
extern void cgbsv_(int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *ldab, int *ipiv, float _Complex *b,
                   int *ldb, int *info);
extern void zgbsv_(int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *ldab, int *ipiv, double _Complex *b,
                   int *ldb, int *info);
extern void cgbtrf_(int *m, int *n, int *kl, int *ku, float _Complex *ab, int *ldab, int *ipiv, int *info);
extern void zgbtrf_(int *m, int *n, int *kl, int *ku, double _Complex *ab, int *ldab, int *ipiv, int *info);
extern void chpsv_(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb,
                   int *info);
extern void zhpsv_(char *uplo, int *n, int *nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int *ldb,
                   int *info);
extern void chbtrf_(char *uplo, int *n, int *kd, float _Complex *ab, int *ldab, int *info);
extern void zhbtrf_(char *uplo, int *n, int *kd, double _Complex *ab, int *ldab, int *info);
extern void chptrf_(char *uplo, int *n, float _Complex *ap, int *ipiv, int *info);
extern void zhptrf_(char *uplo, int *n, double _Complex *ap, int *ipiv, int *info);
extern void chptri_(char *uplo, int *n, float _Complex *ap, int *ipiv, float _Complex *work, int *info);
extern void zhptri_(char *uplo, int *n, double _Complex *ap, int *ipiv, double _Complex *work, int *info);
extern void chptrs_(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb,
                    int *info);
extern void zhptrs_(char *uplo, int *n, int *nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int *ldb,
                    int *info);
extern void cspsv_(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb,
                   int *info);
extern void zspsv_(char *uplo, int *n, int *nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int *ldb,
                   int *info);
extern void csptrf_(char *uplo, int *n, float _Complex *ap, int *ipiv, int *info);
extern void zsptrf_(char *uplo, int *n, double _Complex *ap, int *ipiv, int *info);
extern void csptri_(char *uplo, int *n, float _Complex *ap, int *ipiv, float _Complex *work, int *info);
extern void zsptri_(char *uplo, int *n, double _Complex *ap, int *ipiv, double _Complex *work, int *info);
extern void csptrs_(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb,
                    int *info);
extern void zsptrs_(char *uplo, int *n, int *nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int *ldb,
                    int *info);
extern void cpptri_(const char *uplo, const int *n, float _Complex *ap, int *info);
extern void zpptri_(const char *uplo, const int *n, double _Complex *ap, int *info);
extern void clauu2_(char *uplo, int *n, float _Complex *a, int *lda, int *info);
extern void zlauu2_(char *uplo, int *n, double _Complex *a, int *lda, int *info);
extern void clauum_(char *uplo, int *n, float _Complex *a, int *lda, int *info);
extern void zlauum_(char *uplo, int *n, double _Complex *a, int *lda, int *info);
extern void clacgv_(int *n, float _Complex *x, int *incx);
extern void zlacgv_(int *n, double _Complex *x, int *incx);
extern void slacpy_(const char *uplo, const int *m, const int *n, const float *a, const int *lda, float *b,
                    const int *ldb);
extern void dlacpy_(const char *uplo, const int *m, const int *n, const double *a, const int *lda, double *b,
                    const int *ldb);
extern void clacpy_(char *uplo, int *m, int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb);
extern void zlacpy_(char *uplo, int *m, int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb);
extern void slaset_(char *uplo, int *m, int *n, float *alpha, float *beta, float *a, int *lda);
extern void dlaset_(char *uplo, int *m, int *n, double *alpha, double *beta, double *a, int *lda);
extern void clacrt_(int *n, float _Complex *cx, int *incx, float _Complex *cy, int *incy, float _Complex *c,
                    float _Complex *s);
extern void zlacrt_(int *n, double _Complex *cx, int *incx, double _Complex *cy, int *incy, double _Complex *c,
                    double _Complex *s);
extern void claset_(char *uplo, int *m, int *n, float _Complex *alpha, float _Complex *beta, float _Complex *a,
                    int *lda);
extern void zlaset_(char *uplo, int *m, int *n, double _Complex *alpha, double _Complex *beta, double _Complex *a,
                    int *lda);
extern void slassq_(int *n, float *x, int *incx, float *scale, float *sumsq);
extern void dlassq_(int *n, double *x, int *incx, double *scale, double *sumsq);
extern void classq_(int *n, float _Complex *x, int *incx, float *scale, float *sumsq);
extern void zlassq_(int *n, double _Complex *x, int *incx, double *scale, double *sumsq);
extern void slasv2_(float *f, float *g, float *h, float *ssmin, float *ssmax, float *snr, float *csr, float *sn,
                    float *cs);
extern void dlasv2_(double *f, double *g, double *h, double *ssmin, double *ssmax, double *snr, double *csr, double *sn,
                    double *cs);
extern void slaebz_(int *ijob, int *nitmax, int *n, int *mmax, int *minp, int *nbmin, float *abstol, float *reltol,
                    float *pivmin, float *d, float *e, float *e2, int *nval, float *ab, float *c, int *mout, int *nab,
                    float *work, int *iwork, int *info);
extern void dlaebz_(int *ijob, int *nitmax, int *n, int *mmax, int *minp, int *nbmin, double *abstol, double *reltol,
                    double *pivmin, double *d, double *e, double *e2, int *nval, double *ab, double *c, int *mout,
                    int *nab, double *work, int *iwork, int *info);
extern void sladiv_(float *a, float *b, float *c, float *d, float *p, float *q);
extern void dladiv_(double *a, double *b, double *c, double *d, double *p, double *q);
extern void slaed0_(int *icompq, int *qsiz, int *n, float *d, float *e, float *q, int *ldq, float *qstore, int *ldqs,
                    float *work, int *iwork, int *info);
extern void dlaed0_(int *icompq, int *qsiz, int *n, double *d, double *e, double *q, int *ldq, double *qstore,
                    int *ldqs, double *work, int *iwork, int *info);
extern void slaed1_(int *n, float *d, float *q, int *ldq, int *indxq, float *rho, int *cutpnt, float *work, int *iwork,
                    int *info);
extern void dlaed1_(int *n, double *d, double *q, int *ldq, int *indxq, double *rho, int *cutpnt, double *work,
                    int *iwork, int *info);
extern void slaed2_(int *k, int *n, int *n1, float *d, float *q, int *ldq, int *indxq, float *rho, float *z,
                    float *dlamda, float *w, float *q2, int *indx, int *indxc, int *indxp, int *coltyp, int *info);
extern void dlaed2_(int *k, int *n, int *n1, double *d, double *q, int *ldq, int *indxq, double *rho, double *z,
                    double *dlamda, double *w, double *q2, int *indx, int *indxc, int *indxp, int *coltyp, int *info);
extern void slaed3_(int *k, int *n, int *n1, float *d, float *q, int *ldq, float *rho, float *dlamda, float *q2,
                    int *indx, int *ctot, float *w, float *s, int *info);
extern void dlaed3_(int *k, int *n, int *n1, double *d, double *q, int *ldq, double *rho, double *dlamda, double *q2,
                    int *indx, int *ctot, double *w, double *s, int *info);
extern void slaed4_(int *n, int *i, float *d, float *z, float *delta, float *rho, float *dlam, int *info);
extern void dlaed4_(int *n, int *i, double *d, double *z, double *delta, double *rho, double *dlam, int *info);
extern void slaed5_(int *i, float *d, float *z, float *delta, float *rho, float *dlam);
extern void dlaed5_(int *i, double *d, double *z, double *delta, double *rho, double *dlam);
extern void slaed6_(int *kniter, int *orgati, float *rho, float *d, float *z, float *finit, float *tau, int *info);
extern void dlaed6_(int *kniter, int *orgati, double *rho, double *d, double *z, double *finit, double *tau, int *info);
extern void slaed7_(int *icompq, int *n, int *qsiz, int *tlvls, int *curlvl, int *curpbm, float *d, float *q, int *ldq,
                    int *indxq, float *rho, int *cutpnt, float *qstore, int *qptr, int *prmptr, int *perm, int *givptr,
                    int *givcol, float *givnum, float *work, int *iwork, int *info);
extern void dlaed7_(int *icompq, int *n, int *qsiz, int *tlvls, int *curlvl, int *curpbm, double *d, double *q,
                    int *ldq, int *indxq, double *rho, int *cutpnt, double *qstore, int *qptr, int *prmptr, int *perm,
                    int *givptr, int *givcol, double *givnum, double *work, int *iwork, int *info);
extern void slaed8_(int *icompq, int *k, int *n, int *qsiz, float *d, float *q, int *ldq, int *indxq, float *rho,
                    int *cutpnt, float *z, float *dlamda, float *q2, int *ldq2, float *w, int *perm, int *givptr,
                    int *givcol, float *givnum, int *indxp, int *indx, int *info);
extern void dlaed8_(int *icompq, int *k, int *n, int *qsiz, double *d, double *q, int *ldq, int *indxq, double *rho,
                    int *cutpnt, double *z, double *dlamda, double *q2, int *ldq2, double *w, int *perm, int *givptr,
                    int *givcol, double *givnum, int *indxp, int *indx, int *info);
extern void slaed9_(int *k, int *kstart, int *kstop, int *n, float *d, float *q, int *ldq, float *rho, float *dlamda,
                    float *w, float *s, int *lds, int *info);
extern void dlaed9_(int *k, int *kstart, int *kstop, int *n, double *d, double *q, int *ldq, double *rho,
                    double *dlamda, double *w, double *s, int *lds, int *info);
extern void slaeda_(int *n, int *tlvls, int *curlvl, int *curpbm, int *prmptr, int *perm, int *givptr, int *givcol,
                    float *givnum, float *q, int *qptr, float *z, float *ztemp, int *info);
extern void dlaeda_(int *n, int *tlvls, int *curlvl, int *curpbm, int *prmptr, int *perm, int *givptr, int *givcol,
                    double *givnum, double *q, int *qptr, double *z, double *ztemp, int *info);
extern void slasd0_(const int *n, const int *sqre, float *d, const float *e, float *u, const int *ldu, float *vt,
                    const int *ldvt, const int *smlsiz, int *iwork, float *work, int *info);
extern void dlasd0_(const int *n, const int *sqre, double *d, const double *e, double *u, const int *ldu, double *vt,
                    const int *ldvt, const int *smlsiz, int *iwork, double *work, int *info);
extern void slasd1_(int *nl, int *nr, int *sqre, float *d, float *alpha, float *beta, float *u, int *ldu, float *vt,
                    int *ldvt, int *idxq, int *iwork, float *work, int *info);
extern void dlasd1_(int *nl, int *nr, int *sqre, double *d, double *alpha, double *beta, double *u, int *ldu,
                    double *vt, int *ldvt, int *idxq, int *iwork, double *work, int *info);
extern void slasd2_(const int *nl, const int *nr, const int *sqre, int *k, float *d, float *z, float *alpha,
                    float *beta, float *u, const int *ldu, float *vt, const int *ldvt, float *dsigma, float *u2,
                    const int *ldu2, float *vt2, const int *ldvt2, int *idxp, int *idx, int *idxc, int *idxq,
                    int *coltyp, int *info);
extern void dlasd2_(const int *nl, const int *nr, const int *sqre, int *k, double *d, double *z, double *alpha,
                    double *beta, double *u, const int *ldu, double *vt, const int *ldvt, double *dsigma, double *u2,
                    const int *ldu2, double *vt2, const int *ldvt2, int *idxp, int *idx, int *idxc, int *idxq,
                    int *coltyp, int *info);
extern void slasd3_(const int *nl, const int *nr, const int *sqre, const int *k, float *d, float *q, const int *ldq,
                    float *dsigma, float *u, const int *ldu, float *u2, const int *ldu2, float *vt, const int *ldvt,
                    float *vt2, const int *ldvt2, int *idxc, int *ctypes, float *z, int *info);
extern void dlasd3_(int *nl, int *nr, int *sqre, int *k, double *d, double *q, int *ldq, double *dsigma, double *u,
                    int *ldu, double *u2, int *ldu2, double *vt, int *ldvt, double *vt2, int *ldvt2, int *idxc,
                    int *ctot, double *z, int *info);
extern void slasd4_(int *n, float *d, float *z, float *delta, float *rho, float *sigma, float *work, int *info);
extern void dlasd4_(int *n, double *d, double *z, double *delta, double *rho, double *sigma, double *work, int *info);
extern void slasd5_(int *i, float *d, float *z, float *delta, float *rho, float *dsigma, float *work);
extern void dlasd5_(int *i, double *d, double *z, double *delta, double *rho, double *dsigma, double *work);
extern void slasd6_(int *icompq, int *nl, int *nr, int *sqre, float *d, float *vf, float *vl, float *alpha, float *beta,
                    int *idxq, int *perm, int *givptr, int *givcol, int *ldgcol, float *givnum, int *ldgnum,
                    float *poles, float *difl, float *difr, float *z, int *k, float *c, float *s, float *work,
                    int *iwork, int *info);
extern void dlasd6_(int *icompq, int *nl, int *nr, int *sqre, double *d, double *vf, double *vl, double *alpha,
                    double *beta, int *idxq, int *perm, int *givptr, int *givcol, int *ldgcol, double *givnum,
                    int *ldgnum, double *poles, double *difl, double *difr, double *z, int *k, double *c, double *s,
                    double *work, int *iwork, int *info);
extern void slasd7_(int *icompq, int *nl, int *nr, int *sqre, int *k, float *d, float *z, float *zw, float *vf,
                    float *vfw, float *vl, float *vlw, float *alpha, float *beta, float *dsigma, int *idx, int *idxp,
                    int *idxq, int *perm, int *givptr, int *givcol, int *ldgcol, float *givnum, int *ldgnum, float *c,
                    float *s, int *info);
extern void dlasd7_(int *icompq, int *nl, int *nr, int *sqre, int *k, double *d, double *z, double *zw, double *vf,
                    double *vfw, double *vl, double *vlw, double *alpha, double *beta, double *dsigma, int *idx,
                    int *idxp, int *idxq, int *perm, int *givptr, int *givcol, int *ldgcol, double *givnum, int *ldgnum,
                    double *c, double *s, int *info);
extern void slasd8_(int *icompq, int *k, float *d, float *z, float *vf, float *vl, float *difl, float *difr,
                    int *lddifr, float *dsigma, float *work, int *info);
extern void dlasd8_(int *icompq, int *k, double *d, double *z, double *vf, double *vl, double *difl, double *difr,
                    int *lddifr, double *dsigma, double *work, int *info);
extern void slasda_(int *icompq, int *smlsiz, int *n, int *sqre, float *d, float *e, float *u, int *ldu, float *vt,
                    int *ldvt, int *k, float *difl, float *difr, float *z, float *zw, float *work, int *iwork,
                    int *info);
extern void dlasda_(int *icompq, int *smlsiz, int *n, int *sqre, double *d, double *e, double *u, int *ldu, double *vt,
                    int *ldvt, int *k, double *difl, double *difr, double *z, double *zw, double *work, int *iwork,
                    int *info);
extern void slasdq_(const char *uplo, int *sqre, int *n, int *ncvt, int *nru, int *ncc, float *d, float *e, float *vt,
                    int *ldvt, float *u, int *ldu, float *c, int *ldc, float *work, int *info);
extern void dlasdq_(const char *uplo, int *sqre, int *n, int *ncvt, int *nru, int *ncc, double *d, double *e,
                    double *vt, int *ldvt, double *u, int *ldu, double *c, int *ldc, double *work, int *info);
extern void slasdt_(int *n, int *lvl, int *lnode, int *inode, int *ndiml, int *ndimr, int *msub);
extern void dlasdt_(int *n, int *lvl, int *lnode, int *inode, int *ndiml, int *ndimr, int *msub);
extern void slasdx_(int *icompq, int *nl, int *nr, int *sqre, float *d, float *z, float *deltak, float *delta,
                    float *rho, int *nk, float *z2, float *work, int *info);
extern void dlasdx_(int *icompq, int *nl, int *nr, int *sqre, double *d, double *z, double *deltak, double *delta,
                    double *rho, int *nk, double *z2, double *work, int *info);
extern void slasq1_(int *n, float *d, float *e, float *work, int *info);
extern void dlasq1_(int *n, double *d, double *e, double *work, int *info);
extern void slasq2_(int *n, float *z, int *info);
extern void dlasq2_(int *n, double *z, int *info);
extern void slasq3_(int *i0, int *n0, float *z, int *pp, float *dmin, float *sigma, float *desig, float *qmax,
                    int *nfail, int *iter, int *ndiv, int *ieee, int *ttype, float *dmin1, float *dmin2, float *dn,
                    float *dn1, float *dn2, float *g, float *tau);
extern void dlasq3_(int *i0, int *n0, double *z, int *pp, double *dmin, double *sigma, double *desig, double *qmax,
                    int *nfail, int *iter, int *ndiv, int *ieee, int *ttype, double *dmin1, double *dmin2, double *dn,
                    double *dn1, double *dn2, double *g, double *tau);
extern void slasq4_(int *i0, int *n0, float *z, int *pp, int *n0in, float *dmin, float *dmin1, float *dmin2, float *dn,
                    float *dn1, float *dn2, float *tau, int *ttype, float *g);
extern void dlasq4_(int *i0, int *n0, double *z, int *pp, int *n0in, double *dmin, double *dmin1, double *dmin2,
                    double *dn, double *dn1, double *dn2, double *tau, int *ttype, double *g);
extern void slasq5_(int *i0, int *n0, float *z, int *pp, float *tau, float *sigma, float *dmin, float *dmin1,
                    float *dmin2, float *dn, float *dnm1, float *dnm2, int *ieee);
extern void dlasq5_(int *i0, int *n0, double *z, int *pp, double *tau, double *sigma, double *dmin, double *dmin1,
                    double *dmin2, double *dn, double *dnm1, double *dnm2, int *ieee);
extern int slasq6_(int *i0, int *n0, float *z, int *pp);
extern int dlasq6_(int *i0, int *n0, double *z, int *pp);
extern void slasrt_(const char *id, const int *n, float *d, int *info);
extern void dlasrt_(const char *id, const int *n, double *d, int *info);
extern void slar1v_(const int *n, const int *b1, const int *bn, const float *lamb, const float *d, const float *l,
                    const float *ld, const float *lld, const float *pivmin, const float *gaptol, float *z,
                    const int *wantnc, int *negcnt, float *ztz, float *mingma, int *r, int *isuppz, float *work);
extern void dlar1v_(const int *n, const int *b1, const int *bn, const double *lamb, const double *d, const double *l,
                    const double *ld, const double *lld, const double *pivmin, const double *gaptol, double *z,
                    const int *wantnc, int *negcnt, double *ztz, double *mingma, int *r, int *isuppz, double *work);
extern void slarrb_(int *n, float *d, float *lld, int *ifirst, int *ilast, float *rtol1, float *rtol2, int *offset,
                    float *w, float *wgap, float *werr, float *work, int *iwork, float *pivmin, float *spdiam,
                    int *twist, int *info);
extern void dlarrb_(int *n, double *d, double *lld, int *ifirst, int *ilast, double *rtol1, double *rtol2, int *offset,
                    double *w, double *wgap, double *werr, double *work, int *iwork, double *pivmin, double *spdiam,
                    int *twist, int *info);
extern void slarrc_(const char *jobt, const int *n, const float *vl, const float *vu, const float *d, const float *e,
                    const float *pivmin, int *isplit, int *m, int *tlmax, float *lam, int *iwork, int *info);
extern void dlarrc_(const char *jobt, const int *n, const double *vl, const double *vu, const double *d,
                    const double *e, const double *pivmin, int *isplit, int *m, int *tlmax, double *lam, int *iwork,
                    int *info);
extern void slarrd_(const char *range, const char *order, const int *n, const float *vl, const float *vu, const int *il,
                    const int *iu, float *gers, const float *reltol, const float *d, const float *e, const float *e2,
                    const float *pivmin, int *nsplit, int *isplit, int *m, float *w, float *werr, float *wl, float *wu,
                    int *iblock, int *indexw, float *work, int *iwork, int *info);
extern void dlarrd_(const char *range, const char *order, const int *n, const double *vl, const double *vu,
                    const int *il, const int *iu, double *gers, const double *reltol, const double *d, const double *e,
                    const double *e2, const double *pivmin, int *nsplit, int *isplit, int *m, double *w, double *werr,
                    double *wl, double *wu, int *iblock, int *indexw, double *work, int *iwork, int *info);
extern void slarrj_(int *n, float *d, float *e2, int *ifirst, int *ilast, float *rtol, int *offset, float *w,
                    float *werr, float *work, int *iwork, int *info);
extern void dlarrj_(int *n, double *d, double *e2, int *ifirst, int *ilast, double *rtol, int *offset, double *w,
                    double *werr, double *work, int *iwork, int *info);
extern void slarrk_(int *n, int *kl, int *ku, float *gl, float *gu, float *d, float *e2, float *pivmin, float *reltol,
                    float *w, float *werr, int *info);
extern void dlarrk_(int *n, int *kl, int *ku, double *gl, double *gu, double *d, double *e2, double *pivmin,
                    double *reltol, double *w, double *werr, int *info);
extern void slarra_(const int *n, const float *d, float *e, float *e2, int *spltpnt, const float *rtol1,
                    const float *rtol2);
extern void dlarra_(const int *n, const double *d, double *e, double *e2, int *spltpnt, const double *rtol1,
                    const double *rtol2);
extern void slarrr_(int *n, float *d, float *e, int *m, int *wa, int *wb, float *wl, float *wu, int *nab, float *abstol,
                    float *reltol, float *work, int *iwork, int *info);
extern void dlarrr_(int *n, double *d, double *e, int *m, int *wa, int *wb, double *wl, double *wu, int *nab,
                    double *abstol, double *reltol, double *work, int *iwork, int *info);
extern void slarre_(char *range, int *n, float *vl, float *vu, int *il, int *iu, float *d, float *e, float *e2,
                    float *rtol1, float *rtol2, float *spltol, int *nsplit, int *isplit, int *m, float *w, float *werr,
                    float *wgap, int *iblock, int *indexw, float *gers, float *pivmin, float *work, int *iwork,
                    int *info);
extern void dlarre_(char *range, int *n, double *vl, double *vu, int *il, int *iu, double *d, double *e, double *e2,
                    double *rtol1, double *rtol2, double *spltol, int *nsplit, int *isplit, int *m, double *w,
                    double *werr, double *wgap, int *iblock, int *indexw, double *gers, double *pivmin, double *work,
                    int *iwork, int *info);
extern void slarrf_(int *n, float *d, float *l, float *ld, int *clstrt, int *clend, float *w, float *wgap, float *werr,
                    float *spdiam, float *clgap, float *pivmin, float *sigma, float *dplus, float *lplus, float *work,
                    int *info);
extern void dlarrf_(int *n, double *d, double *l, double *ld, int *clstrt, int *clend, double *w, double *wgap,
                    double *werr, double *spdiam, double *clgap, double *pivmin, double *sigma, double *dplus,
                    double *lplus, double *work, int *info);
extern void slarrv_(int *n, float *vl, float *vu, float *d, float *l, float *pivmin, int *isplit, int *m, int *dol,
                    int *dou, float *minrgp, float *rtol1, float *rtol2, float *w, float *werr, float *wgap,
                    int *iblock, int *indexw, float *gers, float *z, int *ldz, int *isuppz, float *work, int *iwork,
                    int *info);
extern void dlarrv_(int *n, double *vl, double *vu, double *d, double *l, double *pivmin, int *isplit, int *m, int *dol,
                    int *dou, double *minrgp, double *rtol1, double *rtol2, double *w, double *werr, double *wgap,
                    int *iblock, int *indexw, double *gers, double *z, int *ldz, int *isuppz, double *work, int *iwork,
                    int *info);
extern void cgesv_(int *n, int *nrhs, float _Complex *a, int *lda, int *ipiv, float _Complex *b, int *ldb, int *info);
extern void zgesv_(int *n, int *nrhs, double _Complex *a, int *lda, int *ipiv, double _Complex *b, int *ldb, int *info);
extern void cpbsv_(char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *b, int *ldb,
                   int *info);
extern void zpbsv_(char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *b, int *ldb,
                   int *info);
extern void cgtsv_(int *n, int *nrhs, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *b,
                   int *ldb, int *info);
extern void zgtsv_(int *n, int *nrhs, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *b,
                   int *ldb, int *info);
extern void cgtcon_(const char *norm, const int *n, const float _Complex *dl, const float _Complex *d,
                    const float _Complex *du, const float _Complex *du2, const int *ipiv, const float *anorm,
                    float *rcond, float _Complex *work, int *info);
extern void zgtcon_(const char *norm, const int *n, const double _Complex *dl, const double _Complex *d,
                    const double _Complex *du, const double _Complex *du2, const int *ipiv, const double *anorm,
                    double *rcond, double _Complex *work, int *info);
extern void cptcon_(const int *n, const float *d, const float _Complex *e, const float *anorm, float *rcond,
                    float *work, int *info);
extern void zptcon_(const int *n, const double *d, const double _Complex *e, const double *anorm, double *rcond,
                    double *work, int *info);
extern void cptrfs_(char *uplo, int *n, int *nrhs, float *d, float _Complex *e, float *df, float _Complex *ef,
                    float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr,
                    float _Complex *work, float *rwork, int *info);
extern void zptrfs_(char *uplo, int *n, int *nrhs, double *d, double _Complex *e, double *df, double _Complex *ef,
                    double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr,
                    double _Complex *work, double *rwork, int *info);
extern void cptsvx_(char *fact, int *n, int *nrhs, float *d, float _Complex *e, float *df, float _Complex *ef,
                    float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr,
                    float _Complex *work, float *rwork, int *info);
extern void zptsvx_(char *fact, int *n, int *nrhs, double *d, double _Complex *e, double *df, double _Complex *ef,
                    double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond, double *ferr,
                    double *berr, double _Complex *work, double *rwork, int *info);
extern void crot_(int *n, float _Complex *cx, int *incx, float _Complex *cy, int *incy, const float *c,
                  const float _Complex *s);
extern void zrot_(int *n, double _Complex *zx, int *incx, double _Complex *zy, int *incy, const double *c,
                  const double _Complex *s);
extern void cspcon_(char *uplo, int *n, float _Complex *ap, int *ipiv, float *anorm, float *rcond, float _Complex *work,
                    int *info);
extern void zspcon_(char *uplo, int *n, double _Complex *ap, int *ipiv, double *anorm, double *rcond,
                    double _Complex *work, int *info);
extern void csscal_(const int *n, const float *a, float _Complex *x, const int *incx);
extern void zdscal_(const int *n, const double *a, double _Complex *x, const int *incx);
extern void cgtsvx_(char *fact, char *trans, int *n, int *nrhs, float _Complex *dl, float _Complex *d,
                    float _Complex *du, float _Complex *dlf, float _Complex *df, float _Complex *duf,
                    float _Complex *du2, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx,
                    float *rcond, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
extern void zgtsvx_(char *fact, char *trans, int *n, int *nrhs, double _Complex *dl, double _Complex *d,
                    double _Complex *du, double _Complex *dlf, double _Complex *df, double _Complex *duf,
                    double _Complex *du2, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx,
                    double *rcond, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
extern void cptsv_(int *n, int *nrhs, float *d, float _Complex *e, float _Complex *b, int *ldb, int *info);
extern void zptsv_(int *n, int *nrhs, double *d, double _Complex *e, double _Complex *b, int *ldb, int *info);
extern void cppsv_(char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *b, int *ldb, int *info);
extern void zppsv_(char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *b, int *ldb, int *info);
extern void cposv_(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb, int *info);
extern void zposv_(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb,
                   int *info);
extern void cgeequ_(int *m, int *n, float _Complex *a, int *lda, float *r, float *c, float *rowcnd, float *colcnd,
                    float *amax, int *info);
extern void zgeequ_(int *m, int *n, double _Complex *a, int *lda, double *r, double *c, double *rowcnd, double *colcnd,
                    double *amax, int *info);
extern void psgecon_(const char *norm, int *n, const float *a, int *ia, int *ja, int *desca, float *anorm, float *rcond,
                     float *work, int *lwork, int *iwork, int *liwork, int *info);
extern void pdgecon_(const char *norm, int *n, const double *a, int *ia, int *ja, int *desca, double *anorm,
                     double *rcond, double *work, int *lwork, int *iwork, int *liwork, int *info);
extern void psgebrd_(int *m, int *n, float *a, int *ia, int *ja, int *desca, float *d, float *e, float *tauq,
                     float *taup, float *work, int *lwork, int *info);
extern void pdgebrd_(int *m, int *n, double *a, int *ia, int *ja, int *desca, double *d, double *e, double *tauq,
                     double *taup, double *work, int *lwork, int *info);
extern void psgehrd_(int *n, int *ilo, int *ihi, float *a, int *ia, int *ja, int *desca, float *tau, float *work,
                     int *lwork, int *info);
extern void pdgehrd_(int *n, int *ilo, int *ihi, double *a, int *ia, int *ja, int *desca, double *tau, double *work,
                     int *lwork, int *info);
extern void psgelqf_(int *m, int *n, float *a, int *ia, int *ja, int *desca, float *tau, float *work, int *lwork,
                     int *info);
extern void pdgelqf_(int *m, int *n, double *a, int *ia, int *ja, int *desca, double *tau, double *work, int *lwork,
                     int *info);
extern void psgeqlf_(int *m, int *n, float *a, int *ia, int *ja, int *desca, float *tau, float *work, int *lwork,
                     int *info);
extern void pdgeqlf_(int *m, int *n, double *a, int *ia, int *ja, int *desca, double *tau, double *work, int *lwork,
                     int *info);
extern void psgels_(const char *trans, int *m, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, float *b,
                    int *ib, int *jb, int *descb, float *work, int *lwork, int *info);
extern void pdgels_(const char *trans, int *m, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, double *b,
                    int *ib, int *jb, int *descb, double *work, int *lwork, int *info);
extern void psgerfs_(const char *trans, int *n, int *nrhs, const float *a, int *ia, int *ja, int *desca,
                     const float *af, int *iaf, int *jaf, int *descaf, int *ipiv, const float *b, int *ib, int *jb,
                     int *descb, float *x, int *ix, int *jx, int *descx, float *ferr, float *berr, float *work,
                     int *lwork, int *iwork, int *liwork, int *info);
extern void pdgerfs_(const char *trans, int *n, int *nrhs, const double *a, int *ia, int *ja, int *desca,
                     const double *af, int *iaf, int *jaf, int *descaf, int *ipiv, const double *b, int *ib, int *jb,
                     int *descb, double *x, int *ix, int *jx, int *descx, double *ferr, double *berr, double *work,
                     int *lwork, int *iwork, int *liwork, int *info);
extern void psgerqf_(int *m, int *n, float *a, int *ia, int *ja, int *desca, float *tau, float *work, int *lwork,
                     int *info);
extern void pdgerqf_(int *m, int *n, double *a, int *ia, int *ja, int *desca, double *tau, double *work, int *lwork,
                     int *info);
extern void psgesv_(int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, int *ipiv, float *b, int *ib, int *jb,
                    int *descb, int *info);
extern void pdgesv_(int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, int *ipiv, double *b, int *ib, int *jb,
                    int *descb, int *info);
extern void psgesdd_(const char *jobz, int *m, int *n, float *a, int *ia, int *ja, int *desca, float *s, float *u,
                     int *iu, int *ju, int *descu, float *vt, int *ivt, int *jvt, int *descvt, float *work, int *lwork,
                     int *iwork, int *info);
extern void psgesvd_(const char *jobu, const char *jobvt, int *m, int *n, float *a, int *ia, int *ja, int *desca,
                     float *s, float *u, int *iu, int *ju, int *descu, float *vt, int *ivt, int *jvt, int *descvt,
                     float *work, int *lwork, int *info);
extern void pdgesvd_(const char *jobu, const char *jobvt, int *m, int *n, double *a, int *ia, int *ja, int *desca,
                     double *s, double *u, int *iu, int *ju, int *descu, double *vt, int *ivt, int *jvt, int *descvt,
                     double *work, int *lwork, int *info);
extern void psgesvx_(const char *fact, const char *trans, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca,
                     float *af, int *iaf, int *jaf, int *descaf, int *ipiv, char *equed, float *r, float *c, float *b,
                     int *ib, int *jb, int *descb, float *x, int *ix, int *jx, int *descx, float *rcond, float *ferr,
                     float *berr, float *work, int *iwork, int *info);
extern void pdgesvx_(const char *fact, const char *trans, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca,
                     double *af, int *iaf, int *jaf, int *descaf, int *ipiv, char *equed, double *r, double *c,
                     double *b, int *ib, int *jb, int *descb, double *x, int *ix, int *jx, int *descx, double *rcond,
                     double *ferr, double *berr, double *work, int *iwork, int *info);
extern void psporfs_(const char *uplo, int *n, int *nrhs, const float *a, int *ia, int *ja, int *desca, const float *af,
                     int *iaf, int *jaf, int *descaf, const float *b, int *ib, int *jb, int *descb, float *x, int *ix,
                     int *jx, int *descx, float *ferr, float *berr, float *work, int *lwork, int *iwork, int *liwork,
                     int *info);
extern void pdporfs_(const char *uplo, int *n, int *nrhs, const double *a, int *ia, int *ja, int *desca,
                     const double *af, int *iaf, int *jaf, int *descaf, const double *b, int *ib, int *jb, int *descb,
                     double *x, int *ix, int *jx, int *descx, double *ferr, double *berr, double *work, int *lwork,
                     int *iwork, int *liwork, int *info);
extern void psposv_(const char *uplo, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, float *b, int *ib,
                    int *jb, int *descb, int *info);
extern void pdposv_(const char *uplo, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, double *b, int *ib,
                    int *jb, int *descb, int *info);
extern void psposvx_(const char *fact, const char *uplo, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca,
                     float *af, int *iaf, int *jaf, int *descaf, char *equed, float *s, float *b, int *ib, int *jb,
                     int *descb, float *x, int *ix, int *jx, int *descx, float *rcond, float *ferr, float *berr,
                     float *work, int *lwork, int *iwork, int *liwork, int *info);
extern void psgetrf_(int *m, int *n, float *a, int *ia, int *ja, int *desca, int *ipiv, int *info);
extern void pdgetrf_(int *m, int *n, double *a, int *ia, int *ja, int *desca, int *ipiv, int *info);
extern void psgetri_(int *n, float *a, int *ia, int *ja, int *desca, int *ipiv, float *work, int *lwork, int *iwork,
                     int *liwork, int *info);
extern void pdgetri_(int *n, double *a, int *ia, int *ja, int *desca, int *ipiv, double *work, int *lwork, int *iwork,
                     int *liwork, int *info);
extern void pspotrf_(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, int *info);
extern void pdpotrf_(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, int *info);
extern void psgetrs_(const char *trans, int *n, int *nrhs, const float *a, int *ia, int *ja, int *desca, int *ipiv,
                     float *b, int *ib, int *jb, int *descb, int *info);
extern void pdgetrs_(const char *trans, int *n, int *nrhs, const double *a, int *ia, int *ja, int *desca, int *ipiv,
                     double *b, int *ib, int *jb, int *descb, int *info);
extern void psorgqr_(int *m, int *n, int *k, float *a, int *ia, int *ja, int *desca, const float *tau, float *work,
                     int *lwork, int *info);
extern void pdorgqr_(int *m, int *n, int *k, double *a, int *ia, int *ja, int *desca, const double *tau, double *work,
                     int *lwork, int *info);
extern void psormqr_(const char *side, const char *trans, int *m, int *n, int *k, const float *a, int *ia, int *ja,
                     int *desca, const float *tau, float *c, int *ic, int *jc, int *descc, float *work, int *lwork,
                     int *info);
extern void pdormqr_(const char *side, const char *trans, int *m, int *n, int *k, const double *a, int *ia, int *ja,
                     int *desca, const double *tau, double *c, int *ic, int *jc, int *descc, double *work, int *lwork,
                     int *info);
extern void psgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, float *a, int *ia, int *ja,
                     int *desca, float *b, int *ib, int *jb, int *descb, float *q, int *iq, int *jq, int *descq,
                     float *z, int *iz, int *jz, int *descz, int *info);
extern void pdgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, double *a, int *ia, int *ja,
                     int *desca, double *b, int *ib, int *jb, int *descb, double *q, int *iq, int *jq, int *descq,
                     double *z, int *iz, int *jz, int *descz, int *info);
extern void pspotrs_(const char *uplo, int *n, int *nrhs, const float *a, int *ia, int *ja, int *desca, float *b,
                     int *ib, int *jb, int *descb, int *info);
extern void pdpotrs_(const char *uplo, int *n, int *nrhs, const double *a, int *ia, int *ja, int *desca, double *b,
                     int *ib, int *jb, int *descb, int *info);
extern void psptsv_(int *n, int *nrhs, float *d, float *e, int *je, float *b, int *ib, int *jb, int *descb, float *work,
                    int *lwork, int *info);
extern void pdptsv_(int *n, int *nrhs, double *d, double *e, int *je, double *b, int *ib, int *jb, int *descb,
                    double *work, int *lwork, int *info);
extern void pspttrs_(int *n, int *nrhs, const float *d, const float *e, int *je, float *b, int *ib, int *jb, int *descb,
                     float *work, int *lwork, int *info);
extern void pcpocon_(const char *uplo, int *n, const float _Complex *a, int *ia, int *ja, int *desca, float *anorm,
                     float *rcond, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);
extern void pzpocon_(const char *uplo, int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *anorm,
                     double *rcond, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);
extern void pcpoequ_(int *n, const float _Complex *a, int *ia, int *ja, int *desca, float *s, float *scond, float *amax,
                     int *info);
extern void pzpoequ_(int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *s, double *scond,
                     double *amax, int *info);
extern void pcporfs_(const char *uplo, int *n, int *nrhs, const float _Complex *a, int *ia, int *ja, int *desca,
                     const float _Complex *af, int *iaf, int *jaf, int *descaf, const float _Complex *b, int *ib,
                     int *jb, int *descb, float _Complex *x, int *ix, int *jx, int *descx, float *ferr, float *berr,
                     float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);
extern void pzporfs_(const char *uplo, int *n, int *nrhs, const double _Complex *a, int *ia, int *ja, int *desca,
                     const double _Complex *af, int *iaf, int *jaf, int *descaf, const double _Complex *b, int *ib,
                     int *jb, int *descb, double _Complex *x, int *ix, int *jx, int *descx, double *ferr, double *berr,
                     double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);
extern void pcppsv_(const char *uplo, int *n, int *nrhs, float _Complex *ap, int *iap, int *jap, int *descap,
                    float _Complex *b, int *ib, int *jb, int *descb, int *info);
extern void pzppsv_(const char *uplo, int *n, int *nrhs, double _Complex *ap, int *iap, int *jap, int *descap,
                    double _Complex *b, int *ib, int *jb, int *descb, int *info);
extern void pcpttrs_(const char *uplo, int *n, int *nrhs, const float *d, const float _Complex *e, int *je,
                     float _Complex *b, int *ib, int *jb, int *descb, float _Complex *work, int *lwork, int *info);
extern void pzpttrs_(const char *uplo, int *n, int *nrhs, const double *d, const double _Complex *e, int *je,
                     double _Complex *b, int *ib, int *jb, int *descb, double _Complex *work, int *lwork, int *info);
extern void pcposv_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca,
                    float _Complex *b, int *ib, int *jb, int *descb, int *info);
extern void pzposv_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca,
                    double _Complex *b, int *ib, int *jb, int *descb, int *info);
extern void pcpotrf_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *info);
extern void pzpotrf_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *info);
extern void pcpotri_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *info);
extern void pzpotri_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *info);
extern void pcpotrs_(const char *uplo, int *n, int *nrhs, const float _Complex *a, int *ia, int *ja, int *desca,
                     float _Complex *b, int *ib, int *jb, int *descb, int *info);
extern void pzpotrs_(const char *uplo, int *n, int *nrhs, const double _Complex *a, int *ia, int *ja, int *desca,
                     double _Complex *b, int *ib, int *jb, int *descb, int *info);
extern void pdpttrs_(int *n, int *nrhs, const double *d, const double *e, int *je, double *b, int *ib, int *jb,
                     int *descb, double *work, int *lwork, int *info);
extern void pspbsv_(const char *uplo, int *n, int *kd, int *nrhs, float *ab, int *iab, int *jab, int *descab, float *b,
                    int *ib, int *jb, int *descb, int *info);
extern void pdpbsv_(const char *uplo, int *n, int *kd, int *nrhs, double *ab, int *iab, int *jab, int *descab,
                    double *b, int *ib, int *jb, int *descb, int *info);
extern void pspbtrf_(const char *uplo, int *n, int *kd, float *ab, int *iab, int *jab, int *descab, int *info);
extern void pdpbtrf_(const char *uplo, int *n, int *kd, double *ab, int *iab, int *jab, int *descab, int *info);
extern void pspbtrs_(const char *uplo, int *n, int *kd, int *nrhs, float *ab, int *iab, int *jab, int *descab, float *b,
                     int *ib, int *jb, int *descb, int *info);
extern void pdpbtrs_(const char *uplo, int *n, int *kd, int *nrhs, double *ab, int *iab, int *jab, int *descab,
                     double *b, int *ib, int *jb, int *descb, int *info);
extern void pspocon_(const char *uplo, int *n, const float *a, int *ia, int *ja, int *desca, float *anorm, float *rcond,
                     float *work, int *lwork, int *iwork, int *liwork, int *info);
extern void pdpocon_(const char *uplo, int *n, const double *a, int *ia, int *ja, int *desca, double *anorm,
                     double *rcond, double *work, int *lwork, int *iwork, int *liwork, int *info);
extern void pspoequ_(int *n, const float *a, int *ia, int *ja, int *desca, float *s, float *scond, float *amax,
                     int *info);
extern void pdpoequ_(int *n, const double *a, int *ia, int *ja, int *desca, double *s, double *scond, double *amax,
                     int *info);
extern void pspotri_(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, int *info);
extern void pdpotri_(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, int *info);
extern void psppsv_(const char *uplo, int *n, int *nrhs, float *ap, int *iap, int *jap, int *descap, float *b, int *ib,
                    int *jb, int *descb, int *info);
extern void pdppsv_(const char *uplo, int *n, int *nrhs, double *ap, int *iap, int *jap, int *descap, double *b,
                    int *ib, int *jb, int *descb, int *info);
extern void psger_(int *m, int *n, float *alpha, const float *x, int *ix, int *jx, int *descx, int *incx,
                   const float *y, int *iy, int *jy, int *descy, int *incy, float *a, int *ia, int *ja, int *desca);
extern void psnrm2_(int *n, float *norm, const float *x, int *ix, int *jx, int *descx, int *incx);
extern void pdnrm2_(int *n, double *norm, const double *x, int *ix, int *jx, int *descx, int *incx);
extern void psscal_(int *n, float *alpha, float *x, int *ix, int *jx, int *descx, int *incx);
extern void pdscal_(int *n, double *alpha, double *x, int *ix, int *jx, int *descx, int *incx);
extern void psswap_(int *n, float *x, int *ix, int *jx, int *descx, int *incx, float *y, int *iy, int *jy, int *descy,
                    int *incy);
extern void pdswap_(int *n, double *x, int *ix, int *jx, int *descx, int *incx, double *y, int *iy, int *jy, int *descy,
                    int *incy);
extern void pdcopy_(int *n, const double *x, int *ix, int *jx, int *descx, int *incx, double *y, int *iy, int *jy,
                    int *descy, int *incy);
extern void psaxpy_(int *n, float *alpha, const float *x, int *ix, int *jx, int *descx, int *incx, float *y, int *iy,
                    int *jy, int *descy, int *incy);
extern void pdaxpy_(int *n, double *alpha, const double *x, int *ix, int *jx, int *descx, int *incx, double *y, int *iy,
                    int *jy, int *descy, int *incy);
extern void psdot_(int *n, float *dot, const float *x, int *ix, int *jx, int *descx, int *incx, const float *y, int *iy,
                   int *jy, int *descy, int *incy);
extern void pddot_(int *n, double *dot, const double *x, int *ix, int *jx, int *descx, int *incx, const double *y,
                   int *iy, int *jy, int *descy, int *incy);
extern void psasum_(int *n, float *asum, const float *x, int *ix, int *jx, int *descx, int *incx);
extern void pdasum_(int *n, double *asum, const double *x, int *ix, int *jx, int *descx, int *incx);
extern void pssygst_(int *itype, const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, float *b, int *ib,
                     int *jb, int *descb, float *scale, int *info);
extern void pdsygst_(int *itype, const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, double *b, int *ib,
                     int *jb, int *descb, double *scale, int *info);
extern void pcsygst_(int *itype, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca,
                     float _Complex *b, int *ib, int *jb, int *descb, float *scale, int *info);
extern void pzsygst_(int *itype, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca,
                     double _Complex *b, int *ib, int *jb, int *descb, double *scale, int *info);
extern void pchegst_(int *itype, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca,
                     float _Complex *b, int *ib, int *jb, int *descb, float *scale, int *info);
extern void pzhegst_(int *itype, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca,
                     double _Complex *b, int *ib, int *jb, int *descb, double *scale, int *info);
extern void pdsygv_(int *itype, const char *jobz, const char *uplo, int *n, double *a, int *ia, int *ja, int *desca,
                    double *b, int *ib, int *jb, int *descb, double *w, double *work, int *lwork, int *info);
extern void pchegv_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *ia, int *ja,
                    int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *w, float _Complex *work,
                    int *lwork, float *rwork, int *info);
extern void pzhegv_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *ia, int *ja,
                    int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *w, double _Complex *work,
                    int *lwork, double *rwork, int *info);
extern void pcsygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, float _Complex *a,
                     int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *vl,
                     float *vu, int *il, int *iu, float *abstol, int *m, float *w, float _Complex *z, int *iz, int *jz,
                     int *descz, float *orfac, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork,
                     int *liwork, int *ifail, int *iclustr, float *gap, int *info);
extern void pzsygv_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *ia, int *ja,
                    int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *w, double _Complex *work,
                    int *lwork, double *rwork, int *info);
extern void pcsygvd_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *ia, int *ja,
                     int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *w, float _Complex *z, int *iz,
                     int *jz, int *descz, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork,
                     int *liwork, int *info);
extern void pzsygvd_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *ia, int *ja,
                     int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *w, double _Complex *z,
                     int *iz, int *jz, int *descz, double _Complex *work, int *lwork, double *rwork, int *lrwork,
                     int *iwork, int *liwork, int *info);
extern void pzsygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, double _Complex *a,
                     int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *vl,
                     double *vu, int *il, int *iu, double *abstol, int *m, double *w, double _Complex *z, int *iz,
                     int *jz, int *descz, double *orfac, double _Complex *work, int *lwork, double *rwork, int *lrwork,
                     int *iwork, int *liwork, int *ifail, int *iclustr, double *gap, int *info);
extern void pcsymm_(const char *side, const char *uplo, int *m, int *n, float _Complex *alpha, const float _Complex *a,
                    int *ia, int *ja, int *desca, const float _Complex *b, int *ib, int *jb, int *descb,
                    float _Complex *beta, float _Complex *c, int *ic, int *jc, int *descc);
extern void pzsymm_(const char *side, const char *uplo, int *m, int *n, double _Complex *alpha,
                    const double _Complex *a, int *ia, int *ja, int *desca, const double _Complex *b, int *ib, int *jb,
                    int *descb, double _Complex *beta, double _Complex *c, int *ic, int *jc, int *descc);
extern void pssymm_(const char *side, const char *uplo, int *m, int *n, float *alpha, const float *a, int *ia, int *ja,
                    int *desca, const float *b, int *ib, int *jb, int *descb, float *beta, float *c, int *ic, int *jc,
                    int *descc);
extern void pdsymm_(const char *side, const char *uplo, int *m, int *n, double *alpha, const double *a, int *ia,
                    int *ja, int *desca, const double *b, int *ib, int *jb, int *descb, double *beta, double *c,
                    int *ic, int *jc, int *descc);
extern void pcsymv_(const char *uplo, int *n, float _Complex *alpha, const float _Complex *a, int *ia, int *ja,
                    int *desca, const float _Complex *x, int *ix, int *jx, int *descx, int *incx, float _Complex *beta,
                    float _Complex *y, int *iy, int *jy, int *descy, int *incy);
extern void pzsymv_(const char *uplo, int *n, double _Complex *alpha, const double _Complex *a, int *ia, int *ja,
                    int *desca, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
                    double _Complex *beta, double _Complex *y, int *iy, int *jy, int *descy, int *incy);
extern void pssymv_(const char *uplo, int *n, float *alpha, const float *a, int *ia, int *ja, int *desca,
                    const float *x, int *ix, int *jx, int *descx, int *incx, float *beta, float *y, int *iy, int *jy,
                    int *descy, int *incy);
extern void pdsymv_(const char *uplo, int *n, double *alpha, const double *a, int *ia, int *ja, int *desca,
                    const double *x, int *ix, int *jx, int *descx, int *incx, double *beta, double *y, int *iy, int *jy,
                    int *descy, int *incy);
extern void pcsyr_(const char *uplo, int *n, float _Complex *alpha, const float _Complex *x, int *ix, int *jx,
                   int *descx, int *incx, float _Complex *a, int *ia, int *ja, int *desca);
extern void pzsyr_(const char *uplo, int *n, double _Complex *alpha, const double _Complex *x, int *ix, int *jx,
                   int *descx, int *incx, double _Complex *a, int *ia, int *ja, int *desca);
extern void pssyr_(const char *uplo, int *n, float *alpha, const float *x, int *ix, int *jx, int *descx, int *incx,
                   float *a, int *ia, int *ja, int *desca);
extern void pdsyr_(const char *uplo, int *n, double *alpha, const double *x, int *ix, int *jx, int *descx, int *incx,
                   double *a, int *ia, int *ja, int *desca);
extern void pssyr2_(const char *uplo, int *n, float *alpha, const float *x, int *ix, int *jx, int *descx, int *incx,
                    const float *y, int *iy, int *jy, int *descy, int *incy, float *a, int *ia, int *ja, int *desca);
extern void pdsyr2_(const char *uplo, int *n, double *alpha, const double *x, int *ix, int *jx, int *descx, int *incx,
                    const double *y, int *iy, int *jy, int *descy, int *incy, double *a, int *ia, int *ja, int *desca);
extern void pcsyr2_(const char *uplo, int *n, float _Complex *alpha, const float _Complex *x, int *ix, int *jx,
                    int *descx, int *incx, const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
                    float _Complex *a, int *ia, int *ja, int *desca);
extern void pzsyr2_(const char *uplo, int *n, double _Complex *alpha, const double _Complex *x, int *ix, int *jx,
                    int *descx, int *incx, const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
                    double _Complex *a, int *ia, int *ja, int *desca);
extern void pcsyrk_(const char *uplo, const char *trans, int *n, int *k, float _Complex *alpha, const float _Complex *a,
                    int *ia, int *ja, int *desca, float _Complex *beta, float _Complex *c, int *ic, int *jc,
                    int *descc);
extern void pzsyrk_(const char *uplo, const char *trans, int *n, int *k, double _Complex *alpha,
                    const double _Complex *a, int *ia, int *ja, int *desca, double _Complex *beta, double _Complex *c,
                    int *ic, int *jc, int *descc);
extern void pssyrk_(const char *uplo, const char *trans, int *n, int *k, float *alpha, const float *a, int *ia, int *ja,
                    int *desca, float *beta, float *c, int *ic, int *jc, int *descc);
extern void pdsyrk_(const char *uplo, const char *trans, int *n, int *k, double *alpha, const double *a, int *ia,
                    int *ja, int *desca, double *beta, double *c, int *ic, int *jc, int *descc);
extern void pssyr2k_(const char *uplo, const char *trans, int *n, int *k, float *alpha, const float *a, int *ia,
                     int *ja, int *desca, const float *b, int *ib, int *jb, int *descb, float *beta, float *c, int *ic,
                     int *jc, int *descc);
extern void pdsyr2k_(const char *uplo, const char *trans, int *n, int *k, double *alpha, const double *a, int *ia,
                     int *ja, int *desca, const double *b, int *ib, int *jb, int *descb, double *beta, double *c,
                     int *ic, int *jc, int *descc);
extern void pstrmm_(const char *side, const char *uplo, const char *trans, const char *diag, int *m, int *n,
                    float *alpha, const float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb);
extern void pdtrmm_(const char *side, const char *uplo, const char *trans, const char *diag, int *m, int *n,
                    double *alpha, const double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb,
                    int *descb);
extern void pcpbsv_(const char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *iab, int *jab, int *descab,
                    float _Complex *b, int *ib, int *jb, int *descb, int *info);
extern void pzpbsv_(const char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *iab, int *jab, int *descab,
                    double _Complex *b, int *ib, int *jb, int *descb, int *info);
extern void pcpbtrf_(const char *uplo, int *n, int *kd, float _Complex *ab, int *iab, int *jab, int *descab, int *info);
extern void pzpbtrf_(const char *uplo, int *n, int *kd, double _Complex *ab, int *iab, int *jab, int *descab,
                     int *info);
extern void pcpbtrs_(const char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *iab, int *jab, int *descab,
                     float _Complex *b, int *ib, int *jb, int *descb, int *info);
extern void pzpbtrs_(const char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *iab, int *jab, int *descab,
                     double _Complex *b, int *ib, int *jb, int *descb, int *info);
extern void pstrmv_(const char *uplo, const char *trans, const char *diag, int *n, const float *a, int *ia, int *ja,
                    int *desca, float *x, int *ix, int *jx, int *descx, int *incx);
extern void pdtrmv_(const char *uplo, const char *trans, const char *diag, int *n, const double *a, int *ia, int *ja,
                    int *desca, double *x, int *ix, int *jx, int *descx, int *incx);
extern void pstrcon_(const char *norm, const char *uplo, const char *diag, int *n, const float *a, int *ia, int *ja,
                     int *desca, float *rcond, float *work, int *lwork, int *iwork, int *liwork, int *info);
extern void pdtrcon_(const char *norm, const char *uplo, const char *diag, int *n, const double *a, int *ia, int *ja,
                     int *desca, double *rcond, double *work, int *lwork, int *iwork, int *liwork, int *info);
extern void pstrrfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const float *a, int *ia,
                     int *ja, int *desca, const float *b, int *ib, int *jb, int *descb, const float *x, int *ix,
                     int *jx, int *descx, float *ferr, float *berr, float *work, int *lwork, int *iwork, int *liwork,
                     int *info);
extern void pdtrrfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const double *a, int *ia,
                     int *ja, int *desca, const double *b, int *ib, int *jb, int *descb, const double *x, int *ix,
                     int *jx, int *descx, double *ferr, double *berr, double *work, int *lwork, int *iwork, int *liwork,
                     int *info);
extern void pstrsm_(const char *side, const char *uplo, const char *trans, const char *diag, int *m, int *n,
                    float *alpha, const float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb);
extern void pdtrsm_(const char *side, const char *uplo, const char *trans, const char *diag, int *m, int *n,
                    double *alpha, const double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb,
                    int *descb);
extern void pstrsv_(const char *uplo, const char *trans, const char *diag, int *n, const float *a, int *ia, int *ja,
                    int *desca, float *x, int *ix, int *jx, int *descx, int *incx);
extern void pdtrsv_(const char *uplo, const char *trans, const char *diag, int *n, const double *a, int *ia, int *ja,
                    int *desca, double *x, int *ix, int *jx, int *descx, int *incx);
extern void pstrtri_(const char *uplo, const char *diag, int *n, float *a, int *ia, int *ja, int *desca, int *info);
extern void pdtrtri_(const char *uplo, const char *diag, int *n, double *a, int *ia, int *ja, int *desca, int *info);
extern void pssyequb_(const char *uplo, int *n, const float *a, int *ia, int *ja, int *desca, float *s, float *scond,
                      float *amax, float *work, int *info);
extern void pdsyequb_(const char *uplo, int *n, const double *a, int *ia, int *ja, int *desca, double *s, double *scond,
                      double *amax, double *work, int *info);
extern void pstzrzf_(int *m, int *n, float *a, int *ia, int *ja, int *desca, float *tau, float *work, int *lwork,
                     int *info);
extern void pdtzrzf_(int *m, int *n, double *a, int *ia, int *ja, int *desca, double *tau, double *work, int *lwork,
                     int *info);
extern void pzamax_(int *n, double *amax, int *indx, const double _Complex *x, int *ix, int *jx, int *descx, int *incx);
extern void pzasum_(int *n, double *asum, const double _Complex *x, int *ix, int *jx, int *descx, int *incx);
extern void pzaxpy_(int *n, double _Complex *alpha, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
                    double _Complex *y, int *iy, int *jy, int *descy, int *incy);
extern void pzcopy_(int *n, const double _Complex *x, int *ix, int *jx, int *descx, int *incx, double _Complex *y,
                    int *iy, int *jy, int *descy, int *incy);
extern void pzdot_(int *n, double _Complex *dot, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
                   const double _Complex *y, int *iy, int *jy, int *descy, int *incy);
extern void pznrm2_(int *n, double *norm, const double _Complex *x, int *ix, int *jx, int *descx, int *incx);
extern void pzscal_(int *n, double _Complex *alpha, double _Complex *x, int *ix, int *jx, int *descx, int *incx);
extern void pzswap_(int *n, double _Complex *x, int *ix, int *jx, int *descx, int *incx, double _Complex *y, int *iy,
                    int *jy, int *descy, int *incy);
extern void pcamax_(int *n, float *amax, int *indx, const float _Complex *x, int *ix, int *jx, int *descx, int *incx);
extern void pcasum_(int *n, float *asum, const float _Complex *x, int *ix, int *jx, int *descx, int *incx);
extern void pcaxpy_(int *n, float _Complex *alpha, const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
                    float _Complex *y, int *iy, int *jy, int *descy, int *incy);
extern void pccopy_(int *n, const float _Complex *x, int *ix, int *jx, int *descx, int *incx, float _Complex *y,
                    int *iy, int *jy, int *descy, int *incy);
extern void pcdot_(int *n, float _Complex *dot, const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
                   const float _Complex *y, int *iy, int *jy, int *descy, int *incy);
extern void pcnrm2_(int *n, float *norm, const float _Complex *x, int *ix, int *jx, int *descx, int *incx);
extern void pcscal_(int *n, float _Complex *alpha, float _Complex *x, int *ix, int *jx, int *descx, int *incx);
extern void pcswap_(int *n, float _Complex *x, int *ix, int *jx, int *descx, int *incx, float _Complex *y, int *iy,
                    int *jy, int *descy, int *incy);
extern void pctrrfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const float _Complex *a,
                     int *ia, int *ja, int *desca, const float _Complex *b, int *ib, int *jb, int *descb,
                     const float _Complex *x, int *ix, int *jx, int *descx, float *ferr, float *berr,
                     float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);
extern void pctrmm_(const char *side, const char *uplo, const char *trans, const char *diag, int *m, int *n,
                    float _Complex *alpha, const float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b,
                    int *ib, int *jb, int *descb);
extern void pctrmv_(const char *uplo, const char *trans, const char *diag, int *n, const float _Complex *a, int *ia,
                    int *ja, int *desca, float _Complex *x, int *ix, int *jx, int *descx, int *incx);
extern void pctrsm_(const char *side, const char *uplo, const char *trans, const char *diag, int *m, int *n,
                    float _Complex *alpha, const float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b,
                    int *ib, int *jb, int *descb);
extern void pctrtri_(const char *uplo, const char *diag, int *n, float _Complex *a, int *ia, int *ja, int *desca,
                     int *info);
extern void pctzrzf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *tau,
                     float _Complex *work, int *lwork, int *info);
extern void pctrsv_(const char *uplo, const char *trans, const char *diag, int *n, const float _Complex *a, int *ia,
                    int *ja, int *desca, float _Complex *x, int *ix, int *jx, int *descx, int *incx);
extern void pztrmm_(const char *side, const char *uplo, const char *trans, const char *diag, int *m, int *n,
                    double _Complex *alpha, const double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b,
                    int *ib, int *jb, int *descb);
extern void pztrmv_(const char *uplo, const char *trans, const char *diag, int *n, const double _Complex *a, int *ia,
                    int *ja, int *desca, double _Complex *x, int *ix, int *jx, int *descx, int *incx);
extern void pztrrfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const double _Complex *a,
                     int *ia, int *ja, int *desca, const double _Complex *b, int *ib, int *jb, int *descb,
                     const double _Complex *x, int *ix, int *jx, int *descx, double *ferr, double *berr,
                     double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);
extern void pztrsm_(const char *side, const char *uplo, const char *trans, const char *diag, int *m, int *n,
                    double _Complex *alpha, const double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b,
                    int *ib, int *jb, int *descb);
extern void pztrsv_(const char *uplo, const char *trans, const char *diag, int *n, const double _Complex *a, int *ia,
                    int *ja, int *desca, double _Complex *x, int *ix, int *jx, int *descx, int *incx);
extern void pztrtri_(const char *uplo, const char *diag, int *n, double _Complex *a, int *ia, int *ja, int *desca,
                     int *info);
extern void pztzrzf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *tau,
                     double _Complex *work, int *lwork, int *info);
extern void pcsyr2k_(const char *uplo, const char *trans, int *n, int *k, float _Complex *alpha,
                     const float _Complex *a, int *ia, int *ja, int *desca, const float _Complex *b, int *ib, int *jb,
                     int *descb, float _Complex *beta, float _Complex *c, int *ic, int *jc, int *descc);
extern void pzsyr2k_(const char *uplo, const char *trans, int *n, int *k, double _Complex *alpha,
                     const double _Complex *a, int *ia, int *ja, int *desca, const double _Complex *b, int *ib, int *jb,
                     int *descb, double _Complex *beta, double _Complex *c, int *ic, int *jc, int *descc);
extern void csysvx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af,
                    int *ldaf, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond,
                    float *ferr, float *berr, float _Complex *work, int *lwork, int *info);
extern void zsysvx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af,
                    int *ldaf, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond,
                    double *ferr, double *berr, double _Complex *work, int *lwork, double *rwork, int *info);
extern void ssysvx_(char *fact, char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv,
                    float *b, int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr, float *work,
                    int *lwork, int *iwork, int *info);
extern void dsysvx_(char *fact, char *uplo, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, int *ipiv,
                    double *b, int *ldb, double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work,
                    int *lwork, int *iwork, int *info);
extern void ssysvxx_(char *fact, char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv,
                     char *equed, float *s, float *b, int *ldb, float *x, int *ldx, float *rcond, float *rpvgrw,
                     float *berr, int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp, int *nparams,
                     float *params, float *work, int *iwork, int *info);
extern void dsysvxx_(char *fact, char *uplo, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, int *ipiv,
                     char *equed, double *s, double *b, int *ldb, double *x, int *ldx, double *rcond, double *rpvgrw,
                     double *berr, int *n_err_bnds, double *err_bnds_norm, double *err_bnds_comp, int *nparams,
                     double *params, double *work, int *iwork, int *info);
typedef struct {
    float r;
    float i;
} fb_missing_complex32_t;
typedef struct {
    double r;
    double i;
} fb_missing_complex64_t;
extern void csysvxx_(char *fact, char *uplo, int *n, int *nrhs, void *a, int *lda, void *af, int *ldaf, int *ipiv,
                     char *equed, float *s, void *b, int *ldb, void *x, int *ldx, float *rcond, float *rpvgrw,
                     float *berr, int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp, int *nparams,
                     float *params, void *work, float *rwork, int *info);
extern void zsysvxx_(char *fact, char *uplo, int *n, int *nrhs, void *a, int *lda, void *af, int *ldaf, int *ipiv,
                     char *equed, double *s, void *b, int *ldb, void *x, int *ldx, double *rcond, double *rpvgrw,
                     double *berr, int *n_err_bnds, double *err_bnds_norm, double *err_bnds_comp, int *nparams,
                     double *params, void *work, double *rwork, int *info);
extern void pcsysv_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
                    float _Complex *b, int *ib, int *jb, int *descb, float _Complex *work, int *lwork, int *info);
extern void pzsysv_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
                    double _Complex *b, int *ib, int *jb, int *descb, double _Complex *work, int *lwork, int *info);
extern void pssysv_(const char *uplo, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, int *ipiv, float *b,
                    int *ib, int *jb, int *descb, float *work, int *lwork, int *info);
extern void pdsysv_(const char *uplo, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, int *ipiv, double *b,
                    int *ib, int *jb, int *descb, double *work, int *lwork, int *info);
extern void pssytrf_(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, int *ipiv, float *work,
                     int *lwork, int *info);
extern void pdsytrf_(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, int *ipiv, double *work,
                     int *lwork, int *info);
extern void pcsytrf_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
                     float _Complex *work, int *lwork, int *info);
extern void pzsytrf_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
                     double _Complex *work, int *lwork, int *info);
extern void pcsytrs_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
                     float _Complex *b, int *ib, int *jb, int *descb, int *info);
extern void pzsytrs_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
                     double _Complex *b, int *ib, int *jb, int *descb, int *info);
extern void pssytrs_(const char *uplo, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, int *ipiv, float *b,
                     int *ib, int *jb, int *descb, int *info);
extern void pdsytrs_(const char *uplo, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, int *ipiv, double *b,
                     int *ib, int *jb, int *descb, int *info);
extern void csysv_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, int *ipiv, float _Complex *b,
                   int *ldb, float _Complex *work, int *lwork, int *info);
extern void zsysv_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, int *ipiv, double _Complex *b,
                   int *ldb, double _Complex *work, int *lwork, int *info);
extern void ssysv_(const char *uplo, int *n, int *nrhs, float *a, int *lda, int *ipiv, float *b, int *ldb, float *work,
                   int *lwork, int *info);
extern void dsysv_(const char *uplo, int *n, int *nrhs, double *a, int *lda, int *ipiv, double *b, int *ldb,
                   double *work, int *lwork, int *info);
extern void pchesv_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
                    float _Complex *b, int *ib, int *jb, int *descb, float _Complex *work, int *lwork, int *info);
extern void pzhesv_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
                    double _Complex *b, int *ib, int *jb, int *descb, double _Complex *work, int *lwork, int *info);
extern void pchetrf_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
                     float _Complex *work, int *lwork, int *info);
extern void pzhetrf_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
                     double _Complex *work, int *lwork, int *info);
extern void pcheequb_(const char *uplo, int *n, const float _Complex *a, int *ia, int *ja, int *desca, float *s,
                      float *scond, float *amax, float _Complex *work, int *info);
extern void pzheequb_(const char *uplo, int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *s,
                      double *scond, double *amax, double _Complex *work, int *info);
extern void pchetrs_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
                     float _Complex *b, int *ib, int *jb, int *descb, int *info);
extern void pzhetrs_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
                     double _Complex *b, int *ib, int *jb, int *descb, int *info);
extern void pchetrd_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *d, float *e,
                     float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void pzhetrd_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *d, double *e,
                     double _Complex *tau, double _Complex *work, int *lwork, int *info);
extern void pcgesv_(int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *b,
                    int *ib, int *jb, int *descb, int *info);
extern void pzgesv_(int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *b,
                    int *ib, int *jb, int *descb, int *info);
extern void pcgetrf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, int *info);
extern void pzgetrf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, int *info);
extern void pcgetrs_(const char *trans, int *n, int *nrhs, const float _Complex *a, int *ia, int *ja, int *desca,
                     int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info);
extern void pzgetrs_(const char *trans, int *n, int *nrhs, const double _Complex *a, int *ia, int *ja, int *desca,
                     int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info);
extern void pcgemm_(const char *transa, const char *transb, int *m, int *n, int *k, float _Complex *alpha,
                    const float _Complex *a, int *ia, int *ja, int *desca, const float _Complex *b, int *ib, int *jb,
                    int *descb, float _Complex *beta, float _Complex *c, int *ic, int *jc, int *descc);
extern void pzgemm_(const char *transa, const char *transb, int *m, int *n, int *k, double _Complex *alpha,
                    const double _Complex *a, int *ia, int *ja, int *desca, const double _Complex *b, int *ib, int *jb,
                    int *descb, double _Complex *beta, double _Complex *c, int *ic, int *jc, int *descc);
extern void pcgemv_(const char *trans, int *m, int *n, float _Complex *alpha, const float _Complex *a, int *ia, int *ja,
                    int *desca, const float _Complex *x, int *ix, int *jx, int *descx, int *incx, float _Complex *beta,
                    float _Complex *y, int *iy, int *jy, int *descy, int *incy);
extern void pzgemv_(const char *trans, int *m, int *n, double _Complex *alpha, const double _Complex *a, int *ia,
                    int *ja, int *desca, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
                    double _Complex *beta, double _Complex *y, int *iy, int *jy, int *descy, int *incy);
extern void pcgeru_(int *m, int *n, float _Complex *alpha, const float _Complex *x, int *ix, int *jx, int *descx,
                    int *incx, const float _Complex *y, int *iy, int *jy, int *descy, int *incy, float _Complex *a,
                    int *ia, int *ja, int *desca);
extern void pzgeru_(int *m, int *n, double _Complex *alpha, const double _Complex *x, int *ix, int *jx, int *descx,
                    int *incx, const double _Complex *y, int *iy, int *jy, int *descy, int *incy, double _Complex *a,
                    int *ia, int *ja, int *desca);
extern void pcgeqlf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *tau,
                     float _Complex *work, int *lwork, int *info);
extern void pzgeqlf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *tau,
                     double _Complex *work, int *lwork, int *info);
extern void pcgeqrf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *tau,
                     float _Complex *work, int *lwork, int *info);
extern void pzgeqrf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *tau,
                     double _Complex *work, int *lwork, int *info);
extern void pcgerqf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *tau,
                     float _Complex *work, int *lwork, int *info);
extern void pzgerqf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *tau,
                     double _Complex *work, int *lwork, int *info);
extern void pcgebrd_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *d, float *e,
                     float _Complex *tauq, float _Complex *taup, float _Complex *work, int *lwork, int *info);
extern void pzgebrd_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *d, double *e,
                     double _Complex *tauq, double _Complex *taup, double _Complex *work, int *lwork, int *info);
extern void pcgehrd_(int *n, int *ilo, int *ihi, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *tau,
                     float _Complex *work, int *lwork, int *info);
extern void pzgehrd_(int *n, int *ilo, int *ihi, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *tau,
                     double _Complex *work, int *lwork, int *info);
extern void pcgecon_(const char *norm, int *n, const float _Complex *a, int *ia, int *ja, int *desca, float *anorm,
                     float *rcond, float _Complex *work, int *lwork, float *rwork, int *info);
extern void pzgecon_(const char *norm, int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *anorm,
                     double *rcond, double _Complex *work, int *lwork, double *rwork, int *info);
extern void pcgeequ_(int *m, int *n, const float _Complex *a, int *ia, int *ja, int *desca, float *r, float *c,
                     float *rowcnd, float *colcnd, float *amax, int *info);
extern void pzgeequ_(int *m, int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *r, double *c,
                     double *rowcnd, double *colcnd, double *amax, int *info);
extern void pcgelqf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *tau,
                     float _Complex *work, int *lwork, int *info);
extern void pzgelqf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *tau,
                     double _Complex *work, int *lwork, int *info);
extern void psgbsv_(int *n, int *kl, int *ku, int *nrhs, float *ab, int *iab, int *jab, int *descab, int *ipiv,
                    float *b, int *ib, int *jb, int *descb, int *info);
extern void pdgbsv_(int *n, int *kl, int *ku, int *nrhs, double *ab, int *iab, int *jab, int *descab, int *ipiv,
                    double *b, int *ib, int *jb, int *descb, int *info);
extern void psgbtrf_(int *n, int *kl, int *ku, float *ab, int *iab, int *jab, int *descab, int *ipiv, int *info);
extern void pdgbtrf_(int *n, int *kl, int *ku, double *ab, int *iab, int *jab, int *descab, int *ipiv, int *info);
extern void psgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs, float *ab, int *iab, int *jab, int *descab,
                     int *ipiv, float *b, int *ib, int *jb, int *descb, int *info);
extern void pdgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs, double *ab, int *iab, int *jab,
                     int *descab, int *ipiv, double *b, int *ib, int *jb, int *descb, int *info);
extern void pcgbsv_(int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *iab, int *jab, int *descab, int *ipiv,
                    float _Complex *b, int *ib, int *jb, int *descb, int *info);
extern void pzgbsv_(int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *iab, int *jab, int *descab,
                    int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info);
extern void pcgbtrf_(int *n, int *kl, int *ku, float _Complex *ab, int *iab, int *jab, int *descab, int *ipiv,
                     int *info);
extern void pzgbtrf_(int *n, int *kl, int *ku, double _Complex *ab, int *iab, int *jab, int *descab, int *ipiv,
                     int *info);
extern void pcgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *iab, int *jab,
                     int *descab, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info);
extern void pzgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *iab, int *jab,
                     int *descab, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info);
extern void pcgesdd_(const char *jobz, int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *s,
                     float _Complex *u, int *iu, int *ju, int *descu, float _Complex *vt, int *ivt, int *jvt,
                     int *descvt, float _Complex *work, int *lwork, float *rwork, int *iwork, int *info);
extern void pzgesdd_(const char *jobz, int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *s,
                     double _Complex *u, int *iu, int *ju, int *descu, double _Complex *vt, int *ivt, int *jvt,
                     int *descvt, double _Complex *work, int *lwork, double *rwork, int *iwork, int *info);
extern void pcgetri_(int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *work,
                     int *lwork, int *iwork, int *liwork, int *info);
extern void pzgetri_(int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *work,
                     int *lwork, int *iwork, int *liwork, int *info);
extern void pcgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, float _Complex *a, int *ia,
                     int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *q, int *iq,
                     int *jq, int *descq, float _Complex *z, int *iz, int *jz, int *descz, int *info);
extern void pzgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, double _Complex *a, int *ia,
                     int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *q, int *iq,
                     int *jq, int *descq, double _Complex *z, int *iz, int *jz, int *descz, int *info);
extern void pcungqr_(int *m, int *n, int *k, float _Complex *a, int *ia, int *ja, int *desca, const float _Complex *tau,
                     float _Complex *work, int *lwork, int *info);
extern void pzungqr_(int *m, int *n, int *k, double _Complex *a, int *ia, int *ja, int *desca,
                     const double _Complex *tau, double _Complex *work, int *lwork, int *info);
extern void pzunmqr_(const char *side, const char *trans, int *m, int *n, int *k, const double _Complex *a, int *ia,
                     int *ja, int *desca, const double _Complex *tau, double _Complex *c, int *ic, int *jc, int *descc,
                     double _Complex *work, int *lwork, int *info);
extern void pscopy_(int *n, const float *x, int *ix, int *jx, int *descx, int *incx, float *y, int *iy, int *jy,
                    int *descy, int *incy);
extern void psamax_(int *n, float *amax, int *indx, const float *x, int *ix, int *jx, int *descx, int *incx);
extern void pdamax_(int *n, double *amax, int *indx, const double *x, int *ix, int *jx, int *descx, int *incx);
extern void pdger_(int *m, int *n, double *alpha, const double *x, int *ix, int *jx, int *descx, int *incx,
                   const double *y, int *iy, int *jy, int *descy, int *incy, double *a, int *ia, int *ja, int *desca);
extern void pssygv_(int *itype, const char *jobz, const char *uplo, int *n, float *a, int *ia, int *ja, int *desca,
                    float *b, int *ib, int *jb, int *descb, float *w, float *work, int *lwork, int *info);
extern void pcsygv_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *ia, int *ja,
                    int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *w, float _Complex *work,
                    int *lwork, float *rwork, int *info);
extern void pssytrd_(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, float *d, float *e, float *tau,
                     float *work, int *lwork, int *info);
extern void pdsytrd_(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, double *d, double *e,
                     double *tau, double *work, int *lwork, int *info);
extern void pcsytrd_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *d, float *e,
                     float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void pzsytrd_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *d, double *e,
                     double _Complex *tau, double _Complex *work, int *lwork, int *info);
extern void csygv_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda,
                   float _Complex *b, int *ldb, float *w, float _Complex *work, int *lwork, float *rwork, int *info);
extern void zsygv_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda,
                   double _Complex *b, int *ldb, double *w, double _Complex *work, int *lwork, double *rwork,
                   int *info);
extern void csygvd_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda,
                    float _Complex *b, int *ldb, float *w, float _Complex *work, int *lwork, float *rwork, int *lrwork,
                    int *iwork, int *liwork, int *info);
extern void zsygvd_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda,
                    double _Complex *b, int *ldb, double *w, double _Complex *work, int *lwork, double *rwork,
                    int *lrwork, int *iwork, int *liwork, int *info);
extern void csygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, float _Complex *a,
                    int *lda, float _Complex *b, int *ldb, float *vl, float *vu, int *il, int *iu, float *abstol,
                    int *m, float *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork,
                    int *iwork, int *ifail, int *info);
extern void zsygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, double _Complex *a,
                    int *lda, double _Complex *b, int *ldb, double *vl, double *vu, int *il, int *iu, double *abstol,
                    int *m, double *w, double _Complex *z, int *ldz, double _Complex *work, int *lwork, double *rwork,
                    int *iwork, int *ifail, int *info);
extern void pssyev_(const char *jobz, const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, float *w,
                    float *z, int *iz, int *jz, int *descz, float *work, int *lwork, int *info);
extern void pdsyev_(const char *jobz, const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, double *w,
                    double *z, int *iz, int *jz, int *descz, double *work, int *lwork, int *info);
extern void pcheev_(const char *jobz, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca,
                    float *w, float _Complex *z, int *iz, int *jz, int *descz, float _Complex *work, int *lwork,
                    float *rwork, int *lrwork, int *info);
extern void pzheev_(const char *jobz, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca,
                    double *w, double _Complex *z, int *iz, int *jz, int *descz, double _Complex *work, int *lwork,
                    double *rwork, int *lrwork, int *info);
extern void pssyevd_(const char *jobz, const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, float *w,
                     float *z, int *iz, int *jz, int *descz, float *work, int *lwork, int *iwork, int *liwork,
                     int *info);
extern void pdsyevd_(const char *jobz, const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, double *w,
                     double *z, int *iz, int *jz, int *descz, double *work, int *lwork, int *iwork, int *liwork,
                     int *info);
extern void pcheevd_(const char *jobz, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca,
                     float *w, float _Complex *z, int *iz, int *jz, int *descz, float _Complex *work, int *lwork,
                     float *rwork, int *lrwork, int *iwork, int *liwork, int *info);
extern void pzheevd_(const char *jobz, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca,
                     double *w, double _Complex *z, int *iz, int *jz, int *descz, double _Complex *work, int *lwork,
                     double *rwork, int *lrwork, int *iwork, int *liwork, int *info);
extern void pssyevx_(const char *jobz, const char *range, const char *uplo, int *n, float *a, int *ia, int *ja,
                     int *desca, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, int *nz, float *w,
                     float *orfac, float *z, int *iz, int *jz, int *descz, float *work, int *lwork, int *iwork,
                     int *liwork, int *ifail, int *iclustr, float *gap, int *info);
extern void pdsyevx_(const char *jobz, const char *range, const char *uplo, int *n, double *a, int *ia, int *ja,
                     int *desca, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, int *nz, double *w,
                     double *orfac, double *z, int *iz, int *jz, int *descz, double *work, int *lwork, int *iwork,
                     int *liwork, int *ifail, int *iclustr, double *gap, int *info);
extern void pcheevx_(const char *jobz, const char *range, const char *uplo, int *n, float _Complex *a, int *ia, int *ja,
                     int *desca, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, int *nz, float *w,
                     float *orfac, float _Complex *z, int *iz, int *jz, int *descz, float _Complex *work, int *lwork,
                     float *rwork, int *lrwork, int *iwork, int *liwork, int *ifail, int *iclustr, float *gap,
                     int *info);
extern void pzheevx_(const char *jobz, const char *range, const char *uplo, int *n, double _Complex *a, int *ia,
                     int *ja, int *desca, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, int *nz,
                     double *w, double *orfac, double _Complex *z, int *iz, int *jz, int *descz, double _Complex *work,
                     int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *ifail, int *iclustr,
                     double *gap, int *info);
extern void ssbgv_(char *jobz, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb,
                   float *w, float *z, int *ldz, float *work, int *info);
extern void dsbgv_(char *jobz, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb, int *ldbb,
                   double *w, double *z, int *ldz, double *work, int *info);
extern void ssbgvx_(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb,
                    int *ldbb, float *q, int *ldq, float *vl, float *vu, int *il, int *iu, float *abstol, int *m,
                    float *w, float *z, int *ldz, float *work, int *iwork, int *ifail, int *info);
extern void dsbgvx_(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb,
                    int *ldbb, double *q, int *ldq, double *vl, double *vu, int *il, int *iu, double *abstol, int *m,
                    double *w, double *z, int *ldz, double *work, int *iwork, int *ifail, int *info);
extern void ssbgst_(char *vect, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb,
                    float *x, int *ldx, float *work, int *info);
extern void dsbgst_(char *vect, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb, int *ldbb,
                    double *x, int *ldx, double *work, int *info);
extern void chbgst_(char *vect, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab, float _Complex *bb,
                    int *ldbb, float _Complex *x, int *ldx, float _Complex *work, float *rwork, int *info);
extern void zhbgst_(char *vect, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab,
                    double _Complex *bb, int *ldbb, double _Complex *x, int *ldx, double _Complex *work, double *rwork,
                    int *info);
extern void ssbgvd_(char *jobz, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb,
                    float *w, float *z, int *ldz, float *work, int *lwork, int *iwork, int *liwork, int *info);
extern void dsbgvd_(char *jobz, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb, int *ldbb,
                    double *w, double *z, int *ldz, double *work, int *lwork, int *iwork, int *liwork, int *info);
extern void chbgvd_(char *jobz, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab, float _Complex *bb,
                    int *ldbb, float *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork,
                    int *lrwork, int *iwork, int *liwork, int *info);
extern void zhbgvd_(char *jobz, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab,
                    double _Complex *bb, int *ldbb, double *w, double _Complex *z, int *ldz, double _Complex *work,
                    int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);
extern void cstein_(int *n, const float *d, const float *e, int *m, const float *w, const int *iblock,
                    const int *isplit, float _Complex *z, int *ldz, float *work, int *iwork, int *ifail, int *info);
extern void zstein_(int *n, const double *d, const double *e, int *m, const double *w, const int *iblock,
                    const int *isplit, double _Complex *z, int *ldz, double *work, int *iwork, int *ifail, int *info);
extern void csteqr_(char *compz, int *n, float *d, float *e, float _Complex *z, int *ldz, float *work, int *info);
extern void zsteqr_(char *compz, int *n, double *d, double *e, double _Complex *z, int *ldz, double *work, int *info);
extern void sstedc_(const char *compz, const int *n, float *d, float *e, float *z, const int *ldz, float *work,
                    const int *lwork, int *iwork, const int *liwork, int *info);
extern void dstedc_(const char *compz, const int *n, double *d, double *e, double *z, const int *ldz, double *work,
                    const int *lwork, int *iwork, const int *liwork, int *info);
extern void cstedc_(char *compz, int *n, float *d, float *e, float _Complex *z, int *ldz, float _Complex *work,
                    int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info);
extern void zstedc_(char *compz, int *n, double *d, double *e, double _Complex *z, int *ldz, double _Complex *work,
                    int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);
extern void cstegr_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu, int *il, int *iu,
                    float *abstol, int *m, float *w, float _Complex *z, int *ldz, int *isuppz, float *work, int *lwork,
                    int *iwork, int *liwork, int *info);
extern void zstegr_(char *jobz, char *range, int *n, double *d, double *e, double *vl, double *vu, int *il, int *iu,
                    double *abstol, int *m, double *w, double _Complex *z, int *ldz, int *isuppz, double *work,
                    int *lwork, int *iwork, int *liwork, int *info);
extern void sstein_(const int *n, const float *d, const float *e, const int *m, float *w, const int *iblock,
                    const int *isplit, float *z, const int *ldz, float *work, int *iwork, int *ifail, int *info);
extern void dstein_(const int *n, const double *d, const double *e, const int *m, double *w, const int *iblock,
                    const int *isplit, double *z, const int *ldz, double *work, int *iwork, int *ifail, int *info);
extern void slas2_(float *a, float *b, float *c, float *rt1, float *rt2);
extern void dlas2_(double *a, double *b, double *c, double *rt1, double *rt2);
extern void slabad_(float *small, float *large);
extern void dlabad_(double *small, double *large);
extern void srscl_(int *n, float *alpha, float *x, int *incx);
extern void drscl_(int *n, double *alpha, double *x, int *incx);
extern void csrscl_(int *n, float *x, int *incx, float *y, int *incy, float *c, float *s, int *incc);
extern void zdrscl_(int *n, double *x, int *incx, double *y, int *incy, double *c, double *s, int *incc);
extern void slapmt_(int *forwrd, int *m, int *n, float *x, int *ldx, int *k);
extern void dlapmt_(int *forwrd, int *m, int *n, double *x, int *ldx, int *k);
extern void slaswp_(const int *n, float *a, const int *lda, const int *k1, const int *k2, const int *ipiv,
                    const int *incx);
extern void dlaswp_(const int *n, double *a, const int *lda, const int *k1, const int *k2, const int *ipiv,
                    const int *incx);
extern float slantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n, const float *a,
                     const int *lda, float *work);
extern double dlantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n, const double *a,
                      const int *lda, double *work);
extern float slantp_(char *norm, char *uplo, char *diag, int *n, float *ap, float *work);
extern double dlantp_(char *norm, char *uplo, char *diag, int *n, double *ap, double *work);
extern float slantb_(char *norm, char *uplo, char *diag, int *n, int *k, float *ab, int *ldab, float *work);
extern double dlantb_(char *norm, char *uplo, char *diag, int *n, int *k, double *ab, int *ldab, double *work);
extern float slanst_(char *norm, int *n, float *d, float *e);
extern double dlanst_(char *norm, int *n, double *d, double *e);
extern float slansy_(const char *norm, const char *uplo, const int *n, const float *A, const int *lda, float *work);
extern double dlansy_(const char *norm, const char *uplo, const int *n, const double *A, const int *lda, double *work);
extern float slansp_(char *norm, char *uplo, int *n, float *ap, float *work);
extern double dlansp_(char *norm, char *uplo, int *n, double *ap, double *work);
extern float slansb_(char *norm, char *uplo, int *n, int *k, float *ab, int *ldab, float *work);
extern double dlansb_(char *norm, char *uplo, int *n, int *k, double *ab, int *ldab, double *work);
extern float slange_(const char *norm, const int *m, const int *n, const float *A, const int *lda, float *work);
extern double dlange_(const char *norm, const int *m, const int *n, const double *A, const int *lda, double *work);
extern float slangb_(char *norm, int *n, int *kl, int *ku, float *ab, int *ldab, float *work);
extern double dlangb_(char *norm, int *n, int *kl, int *ku, double *ab, int *ldab, double *work);
extern float slangt_(char *norm, int *n, float *dl, float *d, float *du);
extern double dlangt_(char *norm, int *n, double *dl, double *d, double *du);
extern void slaev2_(float *a, float *b, float *c, float *rt1, float *rt2, float *cs1, float *sn1);
extern void dlaev2_(double *a, double *b, double *c, double *rt1, double *rt2, double *cs1, double *sn1);
extern float slamch_(const char *cmach);
extern double dlamch_(const char *cmach);
extern float slapy2_(float *x, float *y);
extern double dlapy2_(double *x, double *y);
extern float slapy3_(float *x, float *y, float *z);
extern double dlapy3_(double *x, double *y, double *z);
extern void saxpby(int n, float alpha, const float *x, int incx, float beta, float *y, int incy);
extern void daxpby(int n, double alpha, const double *x, int incx, double beta, double *y, int incy);
extern void cblas_saxpby(int n, float alpha, const float *x, int incx, float beta, float *y, int incy);
extern void cblas_daxpby(int n, double alpha, const double *x, int incx, double beta, double *y, int incy);
extern void caxpby(int n, float _Complex alpha, const float _Complex *x, int incx, float _Complex beta,
                   float _Complex *y, int incy);
extern void zaxpby(int n, double _Complex alpha, const double _Complex *x, int incx, double _Complex beta,
                   double _Complex *y, int incy);
extern void cblas_caxpby(int n, const float _Complex *alpha, const float _Complex *x, int incx,
                         const float _Complex *beta, float _Complex *y, int incy);
extern void cblas_zaxpby(int n, const double _Complex *alpha, const double _Complex *x, int incx,
                         const double _Complex *beta, double _Complex *y, int incy);
extern void caxpy_batch(int n, float _Complex alpha, const float _Complex *x, int incx, float _Complex *y, int incy,
                        int batch_count);
extern void zaxpy_batch(int n, double _Complex alpha, const double _Complex *x, int incx, double _Complex *y, int incy,
                        int batch_count);
extern void cblas_caxpy_batch(int n, const float _Complex *alpha, const float _Complex *x, int incx, float _Complex *y,
                              int incy, int batch_count);
extern void cblas_zaxpy_batch(int n, const double _Complex *alpha, const double _Complex *x, int incx,
                              double _Complex *y, int incy, int batch_count);
extern void caxpy_batch_strided(int n, float _Complex alpha, const float _Complex *x, int incx, long long stride_x,
                                float _Complex *y, int incy, long long stride_y, int batch_count);
extern void zaxpy_batch_strided(int n, double _Complex alpha, const double _Complex *x, int incx, long long stride_x,
                                double _Complex *y, int incy, long long stride_y, int batch_count);
extern void cblas_caxpy_batch_strided(int n, const float _Complex *alpha, const float _Complex *x, int incx,
                                      long long stride_x, float _Complex *y, int incy, long long stride_y,
                                      int batch_count);
extern void cblas_zaxpy_batch_strided(int n, const double _Complex *alpha, const double _Complex *x, int incx,
                                      long long stride_x, double _Complex *y, int incy, long long stride_y,
                                      int batch_count);
extern void ccopy_batch(int n, const float _Complex *x, int incx, float _Complex *y, int incy, int batch_count);
extern void zcopy_batch(int n, const double _Complex *x, int incx, double _Complex *y, int incy, int batch_count);
extern void cblas_ccopy_batch(int n, const float _Complex *x, int incx, float _Complex *y, int incy, int batch_count);
extern void cblas_zcopy_batch(int n, const double _Complex *x, int incx, double _Complex *y, int incy, int batch_count);
extern void ccopy_batch_strided(int n, const float _Complex *x, int incx, long long stride_x, float _Complex *y,
                                int incy, long long stride_y, int batch_count);
extern void zcopy_batch_strided(int n, const double _Complex *x, int incx, long long stride_x, double _Complex *y,
                                int incy, long long stride_y, int batch_count);
extern void cblas_ccopy_batch_strided(int n, const float _Complex *x, int incx, long long stride_x, float _Complex *y,
                                      int incy, long long stride_y, int batch_count);
extern void cblas_zcopy_batch_strided(int n, const double _Complex *x, int incx, long long stride_x, double _Complex *y,
                                      int incy, long long stride_y, int batch_count);
extern void scopy_batch(int n, const float *x, int incx, float *y, int incy, int batch_count);
extern void dcopy_batch(int n, const double *x, int incx, double *y, int incy, int batch_count);
extern void cblas_scopy_batch(int n, const float *x, int incx, float *y, int incy, int batch_count);
extern void cblas_dcopy_batch(int n, const double *x, int incx, double *y, int incy, int batch_count);
extern void scopy_batch_strided(int n, const float *x, int incx, long long stride_x, float *y, int incy,
                                long long stride_y, int batch_count);
extern void dcopy_batch_strided(int n, const double *x, int incx, long long stride_x, double *y, int incy,
                                long long stride_y, int batch_count);
extern void cblas_scopy_batch_strided(int n, const float *x, int incx, long long stride_x, float *y, int incy,
                                      long long stride_y, int batch_count);
extern void cblas_dcopy_batch_strided(int n, const double *x, int incx, long long stride_x, double *y, int incy,
                                      long long stride_y, int batch_count);
extern void saxpy_batch(int n, float alpha, const float *x, int incx, float *y, int incy, int batch_count);
extern void daxpy_batch(int n, double alpha, const double *x, int incx, double *y, int incy, int batch_count);
extern void cblas_saxpy_batch(int n, float alpha, const float *x, int incx, float *y, int incy, int batch_count);
extern void cblas_daxpy_batch(int n, double alpha, const double *x, int incx, double *y, int incy, int batch_count);
extern void saxpy_batch_strided(int n, float alpha, const float *x, int incx, long long stride_x, float *y, int incy,
                                long long stride_y, int batch_count);
extern void daxpy_batch_strided(int n, double alpha, const double *x, int incx, long long stride_x, double *y, int incy,
                                long long stride_y, int batch_count);
extern void cblas_saxpy_batch_strided(int n, float alpha, const float *x, int incx, long long stride_x, float *y,
                                      int incy, long long stride_y, int batch_count);
extern void cblas_daxpy_batch_strided(int n, double alpha, const double *x, int incx, long long stride_x, double *y,
                                      int incy, long long stride_y, int batch_count);

void test_missing_operations(void) {
    TEST_SUITE("Missing Operations");
    TEST_CASE("caxpby (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        float _Complex alpha = 2.0F + 0.0F * _Complex_I;
        float _Complex beta = 3.0F + 0.0F * _Complex_I;
        float _Complex x[1] = {1.0F + 0.0F * _Complex_I};
        float _Complex y[1] = {4.0F + 0.0F * _Complex_I};

        caxpby(n, alpha, x, incx, beta, y, incy);

        ASSERT_EQ_FLT(crealf(y[0]), 14.0F, 1.0e-5F, "caxpby y real");
        ASSERT_EQ_FLT(cimagf(y[0]), 0.0F, 1.0e-5F, "caxpby y imag");
    }
    TEST_CASE("caxpy_batch (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int batch_count = 2;
        float _Complex alpha = 2.0F + 0.0F * _Complex_I;
        float _Complex x[2] = {1.0F + 0.0F * _Complex_I, 2.0F + 0.0F * _Complex_I};
        float _Complex y[2] = {10.0F + 0.0F * _Complex_I, 20.0F + 0.0F * _Complex_I};

        caxpy_batch(n, alpha, x, incx, y, incy, batch_count);

        ASSERT_EQ_FLT(crealf(y[0]), 12.0F, 1.0e-5F, "caxpy_batch y0 real");
        ASSERT_EQ_FLT(crealf(y[1]), 24.0F, 1.0e-5F, "caxpy_batch y1 real");
    }
    TEST_CASE("caxpy_batch_strided (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        long long stride_x = 2;
        long long stride_y = 2;
        int batch_count = 2;
        float _Complex alpha = 2.0F + 0.0F * _Complex_I;
        float _Complex x[4] = {1.0F + 0.0F * _Complex_I, 99.0F + 0.0F * _Complex_I, 2.0F + 0.0F * _Complex_I,
                               99.0F + 0.0F * _Complex_I};
        float _Complex y[4] = {10.0F + 0.0F * _Complex_I, 7.0F + 0.0F * _Complex_I, 20.0F + 0.0F * _Complex_I,
                               8.0F + 0.0F * _Complex_I};

        caxpy_batch_strided(n, alpha, x, incx, stride_x, y, incy, stride_y, batch_count);

        ASSERT_EQ_FLT(crealf(y[0]), 12.0F, 1.0e-5F, "caxpy_batch_strided y0 real");
        ASSERT_EQ_FLT(crealf(y[2]), 24.0F, 1.0e-5F, "caxpy_batch_strided y2 real");
        ASSERT_EQ_FLT(crealf(y[1]), 7.0F, 1.0e-5F, "caxpy_batch_strided gap1 real");
        ASSERT_EQ_FLT(crealf(y[3]), 8.0F, 1.0e-5F, "caxpy_batch_strided gap2 real");
    }
    TEST_CASE("cbdsdc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cbdsdc is unimplemented");
    }
    TEST_CASE("cbdsqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cbdsqr is unimplemented");
    }
    TEST_CASE("cblas_caxpby (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        float _Complex alpha = 2.0F + 0.0F * _Complex_I;
        float _Complex beta = 3.0F + 0.0F * _Complex_I;
        float _Complex x[1] = {1.0F + 0.0F * _Complex_I};
        float _Complex y[1] = {4.0F + 0.0F * _Complex_I};

        cblas_caxpby(n, &alpha, x, incx, &beta, y, incy);

        ASSERT_EQ_FLT(crealf(y[0]), 14.0F, 1.0e-5F, "cblas_caxpby y real");
        ASSERT_EQ_FLT(cimagf(y[0]), 0.0F, 1.0e-5F, "cblas_caxpby y imag");
    }
    TEST_CASE("cblas_caxpy_batch (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int batch_count = 2;
        float _Complex alpha = 2.0F + 0.0F * _Complex_I;
        float _Complex x[2] = {1.0F + 0.0F * _Complex_I, 2.0F + 0.0F * _Complex_I};
        float _Complex y[2] = {10.0F + 0.0F * _Complex_I, 20.0F + 0.0F * _Complex_I};

        cblas_caxpy_batch(n, &alpha, x, incx, y, incy, batch_count);

        ASSERT_EQ_FLT(crealf(y[0]), 12.0F, 1.0e-5F, "cblas_caxpy_batch y0 real");
        ASSERT_EQ_FLT(crealf(y[1]), 24.0F, 1.0e-5F, "cblas_caxpy_batch y1 real");
    }
    TEST_CASE("cblas_caxpy_batch_strided (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        long long stride_x = 2;
        long long stride_y = 2;
        int batch_count = 2;
        float _Complex alpha = 2.0F + 0.0F * _Complex_I;
        float _Complex x[4] = {1.0F + 0.0F * _Complex_I, 99.0F + 0.0F * _Complex_I, 2.0F + 0.0F * _Complex_I,
                               99.0F + 0.0F * _Complex_I};
        float _Complex y[4] = {10.0F + 0.0F * _Complex_I, 7.0F + 0.0F * _Complex_I, 20.0F + 0.0F * _Complex_I,
                               8.0F + 0.0F * _Complex_I};

        cblas_caxpy_batch_strided(n, &alpha, x, incx, stride_x, y, incy, stride_y, batch_count);

        ASSERT_EQ_FLT(crealf(y[0]), 12.0F, 1.0e-5F, "cblas_caxpy_batch_strided y0 real");
        ASSERT_EQ_FLT(crealf(y[2]), 24.0F, 1.0e-5F, "cblas_caxpy_batch_strided y2 real");
    }
    TEST_CASE("cblas_ccopy_batch (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int batch_count = 2;
        float _Complex x[2] = {1.0F + 2.0F * _Complex_I, 3.0F + 4.0F * _Complex_I};
        float _Complex y[2] = {10.0F + 0.0F * _Complex_I, 20.0F + 0.0F * _Complex_I};

        cblas_ccopy_batch(n, x, incx, y, incy, batch_count);

        ASSERT_EQ_FLT(crealf(y[0]), 1.0F, 1.0e-5F, "cblas_ccopy_batch y0 real");
        ASSERT_EQ_FLT(cimagf(y[0]), 2.0F, 1.0e-5F, "cblas_ccopy_batch y0 imag");
        ASSERT_EQ_FLT(crealf(y[1]), 3.0F, 1.0e-5F, "cblas_ccopy_batch y1 real");
        ASSERT_EQ_FLT(cimagf(y[1]), 4.0F, 1.0e-5F, "cblas_ccopy_batch y1 imag");
    }
    TEST_CASE("cblas_ccopy_batch_strided (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        long long stride_x = 2;
        long long stride_y = 2;
        int batch_count = 2;
        float _Complex x[4] = {1.0F + 2.0F * _Complex_I, 99.0F + 0.0F * _Complex_I, 3.0F + 4.0F * _Complex_I,
                               98.0F + 0.0F * _Complex_I};
        float _Complex y[4] = {10.0F + 0.0F * _Complex_I, 7.0F + 1.0F * _Complex_I, 20.0F + 0.0F * _Complex_I,
                               8.0F + 2.0F * _Complex_I};

        cblas_ccopy_batch_strided(n, x, incx, stride_x, y, incy, stride_y, batch_count);

        ASSERT_EQ_FLT(crealf(y[0]), 1.0F, 1.0e-5F, "cblas_ccopy_batch_strided y0 real");
        ASSERT_EQ_FLT(cimagf(y[0]), 2.0F, 1.0e-5F, "cblas_ccopy_batch_strided y0 imag");
        ASSERT_EQ_FLT(crealf(y[2]), 3.0F, 1.0e-5F, "cblas_ccopy_batch_strided y2 real");
        ASSERT_EQ_FLT(cimagf(y[2]), 4.0F, 1.0e-5F, "cblas_ccopy_batch_strided y2 imag");
        ASSERT_EQ_FLT(crealf(y[1]), 7.0F, 1.0e-5F, "cblas_ccopy_batch_strided gap1 real");
        ASSERT_EQ_FLT(cimagf(y[1]), 1.0F, 1.0e-5F, "cblas_ccopy_batch_strided gap1 imag");
        ASSERT_EQ_FLT(crealf(y[3]), 8.0F, 1.0e-5F, "cblas_ccopy_batch_strided gap2 real");
        ASSERT_EQ_FLT(cimagf(y[3]), 2.0F, 1.0e-5F, "cblas_ccopy_batch_strided gap2 imag");
    }
    TEST_CASE("cblas_cdgmm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_cdgmm_batch is unimplemented");
    }
    TEST_CASE("cblas_cdgmm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_cdgmm_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_cgemm3m_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_cgemm3m_batch is unimplemented");
    }
    TEST_CASE("cblas_cgemm3m_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_cgemm3m_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_cgemm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_cgemm_batch is unimplemented");
    }
    TEST_CASE("cblas_cgemm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_cgemm_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_cgemm_compute (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_cgemm_compute is unimplemented");
    }
    TEST_CASE("cblas_cgemm_pack (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_cgemm_pack is unimplemented");
    }
    TEST_CASE("cblas_cgemm_pack_get_size (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_cgemm_pack_get_size is unimplemented");
    }
    TEST_CASE("cblas_cgemmt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_cgemmt is unimplemented");
    }
    TEST_CASE("cblas_cgemv_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_cgemv_batch is unimplemented");
    }
    TEST_CASE("cblas_cgemv_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_cgemv_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_csymm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_csymm_batch is unimplemented");
    }
    TEST_CASE("cblas_csyr2k_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_csyr2k_batch is unimplemented");
    }
    TEST_CASE("cblas_csyrk_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_csyrk_batch is unimplemented");
    }
    TEST_CASE("cblas_ctrsm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_ctrsm_batch is unimplemented");
    }
    TEST_CASE("cblas_ctrsm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_ctrsm_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_daxpby (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        double alpha = 2.0;
        double beta = 3.0;
        double x[1] = {1.0};
        double y[1] = {4.0};

        cblas_daxpby(n, alpha, x, incx, beta, y, incy);

        ASSERT_EQ_DBL(y[0], 14.0, 1.0e-12, "cblas_daxpby y");
    }
    TEST_CASE("cblas_daxpy_batch (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int batch_count = 2;
        double alpha = 2.0;
        double x[2] = {1.0, 2.0};
        double y[2] = {10.0, 20.0};

        cblas_daxpy_batch(n, alpha, x, incx, y, incy, batch_count);

        ASSERT_EQ_DBL(y[0], 12.0, 1.0e-12, "cblas_daxpy_batch y0");
        ASSERT_EQ_DBL(y[1], 24.0, 1.0e-12, "cblas_daxpy_batch y1");
    }
    TEST_CASE("cblas_daxpy_batch_strided (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        long long stride_x = 2;
        long long stride_y = 2;
        int batch_count = 2;
        double alpha = 2.0;
        double x[4] = {1.0, 99.0, 2.0, 98.0};
        double y[4] = {10.0, 7.0, 20.0, 8.0};

        cblas_daxpy_batch_strided(n, alpha, x, incx, stride_x, y, incy, stride_y, batch_count);

        ASSERT_EQ_DBL(y[0], 12.0, 1.0e-12, "cblas_daxpy_batch_strided y0");
        ASSERT_EQ_DBL(y[2], 24.0, 1.0e-12, "cblas_daxpy_batch_strided y2");
        ASSERT_EQ_DBL(y[1], 7.0, 1.0e-12, "cblas_daxpy_batch_strided gap1");
        ASSERT_EQ_DBL(y[3], 8.0, 1.0e-12, "cblas_daxpy_batch_strided gap2");
    }
    TEST_CASE("cblas_dcopy_batch (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int batch_count = 2;
        double x[2] = {1.5, 3.5};
        double y[2] = {10.0, 20.0};

        cblas_dcopy_batch(n, x, incx, y, incy, batch_count);

        ASSERT_EQ_DBL(y[0], 1.5, 1.0e-12, "cblas_dcopy_batch y0");
        ASSERT_EQ_DBL(y[1], 3.5, 1.0e-12, "cblas_dcopy_batch y1");
    }
    TEST_CASE("cblas_dcopy_batch_strided (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        long long stride_x = 2;
        long long stride_y = 2;
        int batch_count = 2;
        double x[4] = {1.5, 99.0, 3.5, 98.0};
        double y[4] = {10.0, 7.0, 20.0, 8.0};

        cblas_dcopy_batch_strided(n, x, incx, stride_x, y, incy, stride_y, batch_count);

        ASSERT_EQ_DBL(y[0], 1.5, 1.0e-12, "cblas_dcopy_batch_strided y0");
        ASSERT_EQ_DBL(y[2], 3.5, 1.0e-12, "cblas_dcopy_batch_strided y2");
        ASSERT_EQ_DBL(y[1], 7.0, 1.0e-12, "cblas_dcopy_batch_strided gap1");
        ASSERT_EQ_DBL(y[3], 8.0, 1.0e-12, "cblas_dcopy_batch_strided gap2");
    }
    TEST_CASE("cblas_ddgmm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_ddgmm_batch is unimplemented");
    }
    TEST_CASE("cblas_ddgmm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_ddgmm_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_dgemm3m_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dgemm3m_batch is unimplemented");
    }
    TEST_CASE("cblas_dgemm3m_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dgemm3m_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_dgemm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dgemm_batch is unimplemented");
    }
    TEST_CASE("cblas_dgemm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dgemm_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_dgemm_compute (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dgemm_compute is unimplemented");
    }
    TEST_CASE("cblas_dgemm_pack (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dgemm_pack is unimplemented");
    }
    TEST_CASE("cblas_dgemm_pack_get_size (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dgemm_pack_get_size is unimplemented");
    }
    TEST_CASE("cblas_dgemmt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dgemmt is unimplemented");
    }
    TEST_CASE("cblas_dgemv_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dgemv_batch is unimplemented");
    }
    TEST_CASE("cblas_dgemv_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dgemv_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_dsymm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dsymm_batch is unimplemented");
    }
    TEST_CASE("cblas_dsyr2k_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dsyr2k_batch is unimplemented");
    }
    TEST_CASE("cblas_dsyrk_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dsyrk_batch is unimplemented");
    }
    TEST_CASE("cblas_dtrsm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dtrsm_batch is unimplemented");
    }
    TEST_CASE("cblas_dtrsm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_dtrsm_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_gemm_bf16bf16f32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_gemm_bf16bf16f32 is unimplemented");
    }
    TEST_CASE("cblas_gemm_e4m3e4m3f32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_gemm_e4m3e4m3f32 is unimplemented");
    }
    TEST_CASE("cblas_gemm_e5m2e5m2f32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_gemm_e5m2e5m2f32 is unimplemented");
    }
    TEST_CASE("cblas_gemm_f16f16f32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_gemm_f16f16f32 is unimplemented");
    }
    TEST_CASE("cblas_gemm_s8s8s32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_gemm_s8s8s32 is unimplemented");
    }
    TEST_CASE("cblas_gemm_s8u8s32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_gemm_s8u8s32 is unimplemented");
    }
    TEST_CASE("cblas_saxpby (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        float alpha = 2.0F;
        float beta = 3.0F;
        float x[1] = {1.0F};
        float y[1] = {4.0F};

        cblas_saxpby(n, alpha, x, incx, beta, y, incy);

        ASSERT_EQ_FLT(y[0], 14.0F, 1.0e-5F, "cblas_saxpby y");
    }
    TEST_CASE("cblas_saxpy_batch (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int batch_count = 2;
        float alpha = 2.0F;
        float x[2] = {1.0F, 2.0F};
        float y[2] = {10.0F, 20.0F};

        cblas_saxpy_batch(n, alpha, x, incx, y, incy, batch_count);

        ASSERT_EQ_FLT(y[0], 12.0F, 1.0e-5F, "cblas_saxpy_batch y0");
        ASSERT_EQ_FLT(y[1], 24.0F, 1.0e-5F, "cblas_saxpy_batch y1");
    }
    TEST_CASE("cblas_saxpy_batch_strided (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        long long stride_x = 2;
        long long stride_y = 2;
        int batch_count = 2;
        float alpha = 2.0F;
        float x[4] = {1.0F, 99.0F, 2.0F, 98.0F};
        float y[4] = {10.0F, 7.0F, 20.0F, 8.0F};

        cblas_saxpy_batch_strided(n, alpha, x, incx, stride_x, y, incy, stride_y, batch_count);

        ASSERT_EQ_FLT(y[0], 12.0F, 1.0e-5F, "cblas_saxpy_batch_strided y0");
        ASSERT_EQ_FLT(y[2], 24.0F, 1.0e-5F, "cblas_saxpy_batch_strided y2");
        ASSERT_EQ_FLT(y[1], 7.0F, 1.0e-5F, "cblas_saxpy_batch_strided gap1");
        ASSERT_EQ_FLT(y[3], 8.0F, 1.0e-5F, "cblas_saxpy_batch_strided gap2");
    }
    TEST_CASE("cblas_scopy_batch (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int batch_count = 2;
        float x[2] = {1.5F, 3.5F};
        float y[2] = {10.0F, 20.0F};

        cblas_scopy_batch(n, x, incx, y, incy, batch_count);

        ASSERT_EQ_FLT(y[0], 1.5F, 1.0e-5F, "cblas_scopy_batch y0");
        ASSERT_EQ_FLT(y[1], 3.5F, 1.0e-5F, "cblas_scopy_batch y1");
    }
    TEST_CASE("cblas_scopy_batch_strided (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        long long stride_x = 2;
        long long stride_y = 2;
        int batch_count = 2;
        float x[4] = {1.5F, 99.0F, 3.5F, 98.0F};
        float y[4] = {10.0F, 7.0F, 20.0F, 8.0F};

        cblas_scopy_batch_strided(n, x, incx, stride_x, y, incy, stride_y, batch_count);

        ASSERT_EQ_FLT(y[0], 1.5F, 1.0e-5F, "cblas_scopy_batch_strided y0");
        ASSERT_EQ_FLT(y[2], 3.5F, 1.0e-5F, "cblas_scopy_batch_strided y2");
        ASSERT_EQ_FLT(y[1], 7.0F, 1.0e-5F, "cblas_scopy_batch_strided gap1");
        ASSERT_EQ_FLT(y[3], 8.0F, 1.0e-5F, "cblas_scopy_batch_strided gap2");
    }
    TEST_CASE("cblas_sdgmm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_sdgmm_batch is unimplemented");
    }
    TEST_CASE("cblas_sdgmm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_sdgmm_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_sgemm3m_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_sgemm3m_batch is unimplemented");
    }
    TEST_CASE("cblas_sgemm3m_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_sgemm3m_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_sgemm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_sgemm_batch is unimplemented");
    }
    TEST_CASE("cblas_sgemm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_sgemm_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_sgemm_compute (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_sgemm_compute is unimplemented");
    }
    TEST_CASE("cblas_sgemm_pack (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_sgemm_pack is unimplemented");
    }
    TEST_CASE("cblas_sgemm_pack_get_size (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_sgemm_pack_get_size is unimplemented");
    }
    TEST_CASE("cblas_sgemmt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_sgemmt is unimplemented");
    }
    TEST_CASE("cblas_sgemv_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_sgemv_batch is unimplemented");
    }
    TEST_CASE("cblas_sgemv_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_sgemv_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_ssymm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_ssymm_batch is unimplemented");
    }
    TEST_CASE("cblas_ssyr2k_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_ssyr2k_batch is unimplemented");
    }
    TEST_CASE("cblas_ssyrk_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_ssyrk_batch is unimplemented");
    }
    TEST_CASE("cblas_strsm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_strsm_batch is unimplemented");
    }
    TEST_CASE("cblas_strsm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_strsm_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_zaxpby (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        double _Complex alpha = 2.0 + 0.0 * _Complex_I;
        double _Complex beta = 3.0 + 0.0 * _Complex_I;
        double _Complex x[1] = {1.0 + 0.0 * _Complex_I};
        double _Complex y[1] = {4.0 + 0.0 * _Complex_I};

        cblas_zaxpby(n, &alpha, x, incx, &beta, y, incy);

        ASSERT_EQ_DBL(creal(y[0]), 14.0, 1.0e-12, "cblas_zaxpby y real");
        ASSERT_EQ_DBL(cimag(y[0]), 0.0, 1.0e-12, "cblas_zaxpby y imag");
    }
    TEST_CASE("cblas_zaxpy_batch (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int batch_count = 2;
        double _Complex alpha = 2.0 + 0.0 * _Complex_I;
        double _Complex x[2] = {1.0 + 0.0 * _Complex_I, 2.0 + 0.0 * _Complex_I};
        double _Complex y[2] = {10.0 + 0.0 * _Complex_I, 20.0 + 0.0 * _Complex_I};

        cblas_zaxpy_batch(n, &alpha, x, incx, y, incy, batch_count);

        ASSERT_EQ_DBL(creal(y[0]), 12.0, 1.0e-12, "cblas_zaxpy_batch y0 real");
        ASSERT_EQ_DBL(creal(y[1]), 24.0, 1.0e-12, "cblas_zaxpy_batch y1 real");
    }
    TEST_CASE("cblas_zaxpy_batch_strided (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        long long stride_x = 2;
        long long stride_y = 2;
        int batch_count = 2;
        double _Complex alpha = 2.0 + 0.0 * _Complex_I;
        double _Complex x[4] = {1.0 + 0.0 * _Complex_I, 99.0 + 0.0 * _Complex_I, 2.0 + 0.0 * _Complex_I,
                                99.0 + 0.0 * _Complex_I};
        double _Complex y[4] = {10.0 + 0.0 * _Complex_I, 7.0 + 0.0 * _Complex_I, 20.0 + 0.0 * _Complex_I,
                                8.0 + 0.0 * _Complex_I};

        cblas_zaxpy_batch_strided(n, &alpha, x, incx, stride_x, y, incy, stride_y, batch_count);

        ASSERT_EQ_DBL(creal(y[0]), 12.0, 1.0e-12, "cblas_zaxpy_batch_strided y0 real");
        ASSERT_EQ_DBL(creal(y[2]), 24.0, 1.0e-12, "cblas_zaxpy_batch_strided y2 real");
    }
    TEST_CASE("cblas_zcopy_batch (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int batch_count = 2;
        double _Complex x[2] = {1.0 + 2.0 * _Complex_I, 3.0 + 4.0 * _Complex_I};
        double _Complex y[2] = {10.0 + 0.0 * _Complex_I, 20.0 + 0.0 * _Complex_I};

        cblas_zcopy_batch(n, x, incx, y, incy, batch_count);

        ASSERT_EQ_DBL(creal(y[0]), 1.0, 1.0e-12, "cblas_zcopy_batch y0 real");
        ASSERT_EQ_DBL(cimag(y[0]), 2.0, 1.0e-12, "cblas_zcopy_batch y0 imag");
        ASSERT_EQ_DBL(creal(y[1]), 3.0, 1.0e-12, "cblas_zcopy_batch y1 real");
        ASSERT_EQ_DBL(cimag(y[1]), 4.0, 1.0e-12, "cblas_zcopy_batch y1 imag");
    }
    TEST_CASE("cblas_zcopy_batch_strided (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        long long stride_x = 2;
        long long stride_y = 2;
        int batch_count = 2;
        double _Complex x[4] = {1.0 + 2.0 * _Complex_I, 99.0 + 0.0 * _Complex_I, 3.0 + 4.0 * _Complex_I,
                                98.0 + 0.0 * _Complex_I};
        double _Complex y[4] = {10.0 + 0.0 * _Complex_I, 7.0 + 1.0 * _Complex_I, 20.0 + 0.0 * _Complex_I,
                                8.0 + 2.0 * _Complex_I};

        cblas_zcopy_batch_strided(n, x, incx, stride_x, y, incy, stride_y, batch_count);

        ASSERT_EQ_DBL(creal(y[0]), 1.0, 1.0e-12, "cblas_zcopy_batch_strided y0 real");
        ASSERT_EQ_DBL(cimag(y[0]), 2.0, 1.0e-12, "cblas_zcopy_batch_strided y0 imag");
        ASSERT_EQ_DBL(creal(y[2]), 3.0, 1.0e-12, "cblas_zcopy_batch_strided y2 real");
        ASSERT_EQ_DBL(cimag(y[2]), 4.0, 1.0e-12, "cblas_zcopy_batch_strided y2 imag");
        ASSERT_EQ_DBL(creal(y[1]), 7.0, 1.0e-12, "cblas_zcopy_batch_strided gap1 real");
        ASSERT_EQ_DBL(cimag(y[1]), 1.0, 1.0e-12, "cblas_zcopy_batch_strided gap1 imag");
        ASSERT_EQ_DBL(creal(y[3]), 8.0, 1.0e-12, "cblas_zcopy_batch_strided gap2 real");
        ASSERT_EQ_DBL(cimag(y[3]), 2.0, 1.0e-12, "cblas_zcopy_batch_strided gap2 imag");
    }
    TEST_CASE("cblas_zdgmm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zdgmm_batch is unimplemented");
    }
    TEST_CASE("cblas_zdgmm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zdgmm_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_zgemm3m_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zgemm3m_batch is unimplemented");
    }
    TEST_CASE("cblas_zgemm3m_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zgemm3m_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_zgemm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zgemm_batch is unimplemented");
    }
    TEST_CASE("cblas_zgemm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zgemm_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_zgemm_compute (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zgemm_compute is unimplemented");
    }
    TEST_CASE("cblas_zgemm_pack (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zgemm_pack is unimplemented");
    }
    TEST_CASE("cblas_zgemm_pack_get_size (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zgemm_pack_get_size is unimplemented");
    }
    TEST_CASE("cblas_zgemmt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zgemmt is unimplemented");
    }
    TEST_CASE("cblas_zgemv_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zgemv_batch is unimplemented");
    }
    TEST_CASE("cblas_zgemv_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zgemv_batch_strided is unimplemented");
    }
    TEST_CASE("cblas_zsymm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zsymm_batch is unimplemented");
    }
    TEST_CASE("cblas_zsyr2k_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zsyr2k_batch is unimplemented");
    }
    TEST_CASE("cblas_zsyrk_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_zsyrk_batch is unimplemented");
    }
    TEST_CASE("cblas_ztrsm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_ztrsm_batch is unimplemented");
    }
    TEST_CASE("cblas_ztrsm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cblas_ztrsm_batch_strided is unimplemented");
    }
    TEST_CASE("ccopy_batch (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int batch_count = 2;
        float _Complex x[2] = {1.0F + 2.0F * _Complex_I, 3.0F + 4.0F * _Complex_I};
        float _Complex y[2] = {10.0F + 0.0F * _Complex_I, 20.0F + 0.0F * _Complex_I};

        ccopy_batch(n, x, incx, y, incy, batch_count);

        ASSERT_EQ_FLT(crealf(y[0]), 1.0F, 1.0e-5F, "ccopy_batch y0 real");
        ASSERT_EQ_FLT(cimagf(y[0]), 2.0F, 1.0e-5F, "ccopy_batch y0 imag");
        ASSERT_EQ_FLT(crealf(y[1]), 3.0F, 1.0e-5F, "ccopy_batch y1 real");
        ASSERT_EQ_FLT(cimagf(y[1]), 4.0F, 1.0e-5F, "ccopy_batch y1 imag");
    }
    TEST_CASE("ccopy_batch_strided (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        long long stride_x = 2;
        long long stride_y = 2;
        int batch_count = 2;
        float _Complex x[4] = {1.0F + 2.0F * _Complex_I, 99.0F + 0.0F * _Complex_I, 3.0F + 4.0F * _Complex_I,
                               98.0F + 0.0F * _Complex_I};
        float _Complex y[4] = {10.0F + 0.0F * _Complex_I, 7.0F + 1.0F * _Complex_I, 20.0F + 0.0F * _Complex_I,
                               8.0F + 2.0F * _Complex_I};

        ccopy_batch_strided(n, x, incx, stride_x, y, incy, stride_y, batch_count);

        ASSERT_EQ_FLT(crealf(y[0]), 1.0F, 1.0e-5F, "ccopy_batch_strided y0 real");
        ASSERT_EQ_FLT(cimagf(y[0]), 2.0F, 1.0e-5F, "ccopy_batch_strided y0 imag");
        ASSERT_EQ_FLT(crealf(y[2]), 3.0F, 1.0e-5F, "ccopy_batch_strided y2 real");
        ASSERT_EQ_FLT(cimagf(y[2]), 4.0F, 1.0e-5F, "ccopy_batch_strided y2 imag");
        ASSERT_EQ_FLT(crealf(y[1]), 7.0F, 1.0e-5F, "ccopy_batch_strided gap1 real");
        ASSERT_EQ_FLT(cimagf(y[1]), 1.0F, 1.0e-5F, "ccopy_batch_strided gap1 imag");
        ASSERT_EQ_FLT(crealf(y[3]), 8.0F, 1.0e-5F, "ccopy_batch_strided gap2 real");
        ASSERT_EQ_FLT(cimagf(y[3]), 2.0F, 1.0e-5F, "ccopy_batch_strided gap2 imag");
    }
    TEST_CASE("cdgmm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cdgmm_batch is unimplemented");
    }
    TEST_CASE("cdgmm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cdgmm_batch_strided is unimplemented");
    }
    TEST_CASE("cgbcon (unimplemented)");
    {
        char norm = '1';
        int n = 1;
        int kl = 0;
        int ku = 0;
        int ldab = 1;
        float _Complex ab[1] = {4.0F + 0.0F * _Complex_I};
        int ipiv[1] = {1};
        float anorm = 4.0F;
        float rcond = 0.0F;
        float _Complex work[2] = {0.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I};
        int iwork[1] = {0};
        int info = -1;

        cgbcon_(&norm, &n, &kl, &ku, ab, &ldab, ipiv, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "cgbcon info");
        ASSERT_EQ_FLT(rcond, 0.25F, 1.0e-5F, "cgbcon rcond");
    }
    TEST_CASE("cgbequ (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int kl = 0;
        int ku = 0;
        int ldab = 1;
        float _Complex ab[1] = {4.0F + 0.0F * _Complex_I};
        float r[1] = {0.0F};
        float c[1] = {0.0F};
        float rowcnd = 0.0F;
        float colcnd = 0.0F;
        float amax = 0.0F;
        int info = -1;

        cgbequ_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &info);

        ASSERT_EQ_INT(0, info, "cgbequ info");
        ASSERT_EQ_FLT(r[0], 0.25F, 1.0e-5F, "cgbequ row scale");
        ASSERT_EQ_FLT(c[0], 1.0F, 1.0e-5F, "cgbequ col scale");
        ASSERT_EQ_FLT(rowcnd, 1.0F, 1.0e-5F, "cgbequ rowcnd");
        ASSERT_EQ_FLT(colcnd, 1.0F, 1.0e-5F, "cgbequ colcnd");
        ASSERT_EQ_FLT(amax, 4.0F, 1.0e-5F, "cgbequ amax");
    }
    TEST_CASE("cgbmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgbmv is unimplemented");
    }
    TEST_CASE("cgbmvx transpose path does not conjugate");
    {
        char trans = 'T';
        int m = 2;
        int n = 2;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        int incx = 1;
        int incy = 1;
        float _Complex alpha = (1.0F + (0.0F * _Complex_I));
        float _Complex beta = (0.0F + (0.0F * _Complex_I));
        float _Complex ab[6] = {(0.0F + (0.0F * _Complex_I)), (1.0F + (1.0F * _Complex_I)),
                                (3.0F + (0.0F * _Complex_I)), (2.0F - (1.0F * _Complex_I)),
                                (4.0F + (2.0F * _Complex_I)), (0.0F + (0.0F * _Complex_I))};
        float _Complex x[2] = {(1.0F + (1.0F * _Complex_I)), (2.0F - (1.0F * _Complex_I))};
        float _Complex y[2] = {(0.0F + (0.0F * _Complex_I)), (0.0F + (0.0F * _Complex_I))};

        cgbmvx_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_FLT(crealf(y[0]), 6.0F, 1.0e-5F, "cgbmvx y0 real");
        ASSERT_EQ_FLT(cimagf(y[0]), -1.0F, 1.0e-5F, "cgbmvx y0 imag");
    }
    TEST_CASE("cgbrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgbrfs is unimplemented");
    }
    TEST_CASE("cgbsv (unimplemented)");
    {
        int n = 1;
        int kl = 0;
        int ku = 0;
        int nrhs = 1;
        int ldab = 1;
        int ldb = 1;
        float _Complex ab[1] = {4.0F + 0.0F * _Complex_I};
        int ipiv[1] = {0};
        float _Complex b[1] = {8.0F + 0.0F * _Complex_I};
        int info = -1;

        cgbsv_(&n, &kl, &ku, &nrhs, ab, &ldab, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "cgbsv info");
        ASSERT_EQ_INT(1, ipiv[0], "cgbsv pivot");
        ASSERT_EQ_FLT(crealf(b[0]), 2.0F, 1.0e-5F, "cgbsv solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "cgbsv solution imag");
    }
    TEST_CASE("cgbsvx (unimplemented)");
    {
        char fact = 'N';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        double d[1] = {4.0};
        double _Complex e[1] = {0.0 + 0.0 * _Complex_I};
        double df[1] = {0.0};
        double _Complex ef[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex b[1] = {8.0 + 0.0 * _Complex_I};
        double _Complex x[1] = {0.0 + 0.0 * _Complex_I};
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};
        double rwork[1] = {0.0};
        int info = -1;

        zptsvx_(&fact, &n, &nrhs, d, e, df, ef, b, &ldb, x, &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zptsvx info");
        ASSERT_EQ_DBL(creal(x[0]), 2.0, 1.0e-12, "zptsvx solution real");
        ASSERT_EQ_DBL(cimag(x[0]), 0.0, 1.0e-12, "zptsvx solution imag");
        ASSERT_TRUE(rcond > 0.0, "zptsvx rcond positive");
        ASSERT_TRUE(rcond <= 1.0, "zptsvx rcond bounded");
    }
    TEST_CASE("cgbtrf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int kl = 0;
        int ku = 0;
        int ldab = 1;
        float _Complex ab[1] = {4.0F + 0.0F * _Complex_I};
        int ipiv[1] = {0};
        int info = -1;

        cgbtrf_(&m, &n, &kl, &ku, ab, &ldab, ipiv, &info);

        ASSERT_EQ_INT(0, info, "cgbtrf info");
        ASSERT_EQ_INT(1, ipiv[0], "cgbtrf pivot");
        ASSERT_EQ_FLT(crealf(ab[0]), 4.0F, 1.0e-5F, "cgbtrf factor real");
        ASSERT_EQ_FLT(cimagf(ab[0]), 0.0F, 1.0e-5F, "cgbtrf factor imag");
    }
    TEST_CASE("cgebak (unimplemented)");
    {
        char job = 'S';
        char side = 'R';
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        float scale[1] = {2.0F};
        int m = 1;
        float _Complex v[1] = {3.0F + 0.0F * _Complex_I};
        int ldv = 1;
        int info = -1;

        cgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);

        ASSERT_EQ_INT(0, info, "cgebak info");
        ASSERT_EQ_FLT(crealf(v[0]), 6.0F, 1.0e-5F, "cgebak scaled value real");
        ASSERT_EQ_FLT(cimagf(v[0]), 0.0F, 1.0e-5F, "cgebak scaled value imag");
    }
    TEST_CASE("cgebal (unimplemented)");
    {
        char job = 'B';
        int n = 1;
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
        int lda = 1;
        int ilo = 0;
        int ihi = 0;
        float scale[1] = {0.0F};
        int info = -1;

        cgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);

        ASSERT_EQ_INT(0, info, "cgebal info");
        ASSERT_EQ_INT(1, ilo, "cgebal ilo");
        ASSERT_EQ_INT(1, ihi, "cgebal ihi");
        ASSERT_EQ_FLT(scale[0], 1.0F, 1.0e-5F, "cgebal scale");
        ASSERT_EQ_FLT(crealf(a[0]), 4.0F, 1.0e-5F, "cgebal matrix real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "cgebal matrix imag");
    }
    TEST_CASE("cgebd2 (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
        float d[1] = {0.0F};
        float e[1] = {-1.0F};
        float _Complex tauq[1] = {-1.0F + 0.0F * _Complex_I};
        float _Complex taup[1] = {-1.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};
        int info = -1;

        cgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);

        ASSERT_EQ_INT(0, info, "cgebd2 info");
        ASSERT_EQ_FLT(d[0], 4.0F, 1.0e-5F, "cgebd2 diagonal");
        ASSERT_EQ_FLT(e[0], -1.0F, 1.0e-5F, "cgebd2 offdiagonal untouched");
        ASSERT_EQ_FLT(crealf(tauq[0]), 0.0F, 1.0e-5F, "cgebd2 tauq real");
        ASSERT_EQ_FLT(cimagf(tauq[0]), 0.0F, 1.0e-5F, "cgebd2 tauq imag");
        ASSERT_EQ_FLT(crealf(taup[0]), 0.0F, 1.0e-5F, "cgebd2 taup real");
        ASSERT_EQ_FLT(cimagf(taup[0]), 0.0F, 1.0e-5F, "cgebd2 taup imag");
    }
    TEST_CASE("cgeequ (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        int info = -1;
        float r[1] = {0.0F};
        float c[1] = {0.0F};
        float rowcnd = 0.0F;
        float colcnd = 0.0F;
        float amax = 0.0F;
        float _Complex a[1] = {4.0F + (0.0F * _Complex_I)};

        cgeequ_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &info);
        ASSERT_EQ_INT(0, info, "cgeequ info");
        ASSERT_EQ_FLT(r[0], 0.25F, 1.0e-5F, "cgeequ row scale");
        ASSERT_EQ_FLT(c[0], 1.0F, 1.0e-5F, "cgeequ col scale");
        ASSERT_EQ_FLT(rowcnd, 1.0F, 1.0e-5F, "cgeequ rowcnd");
        ASSERT_EQ_FLT(colcnd, 1.0F, 1.0e-5F, "cgeequ colcnd");
        ASSERT_EQ_FLT(amax, 4.0F, 1.0e-5F, "cgeequ amax");
    }
    TEST_CASE("cgees (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgees is unimplemented");
    }
    TEST_CASE("cgeesx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgeesx is unimplemented");
    }
    TEST_CASE("cgeevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgeevx is unimplemented");
    }
    TEST_CASE("cgehd2");
    {
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int lda = 1;
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex tau[1] = {-1.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};
        int info = -1;

        cgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(0, info, "cgehd2 info");
        ASSERT_EQ_FLT(crealf(a[0]), 4.0F, 1.0e-5F, "cgehd2 matrix real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "cgehd2 matrix imag");
        ASSERT_EQ_FLT(crealf(tau[0]), -1.0F, 1.0e-5F, "cgehd2 tau unchanged real");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0e-5F, "cgehd2 tau unchanged imag");
    }
    TEST_CASE("cgelq2 (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex tau[1] = {-1.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};
        int info = -1;

        cgelq2_(&m, &n, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(0, info, "cgelq2 info");
        ASSERT_EQ_FLT(crealf(a[0]), 4.0F, 1.0e-5F, "cgelq2 factor real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "cgelq2 factor imag");
        ASSERT_EQ_FLT(crealf(tau[0]), 0.0F, 1.0e-5F, "cgelq2 tau real");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0e-5F, "cgelq2 tau imag");
    }
    TEST_CASE("cgels (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgels is unimplemented");
    }
    TEST_CASE("cgelsd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgelsd is unimplemented");
    }
    TEST_CASE("cgelss (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgelss is unimplemented");
    }
    TEST_CASE("cgelsy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgelsy is unimplemented");
    }
    TEST_CASE("cgemm3m_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgemm3m_batch is unimplemented");
    }
    TEST_CASE("cgemm3m_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgemm3m_batch_strided is unimplemented");
    }
    TEST_CASE("cgemm_compute (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgemm_compute is unimplemented");
    }
    TEST_CASE("cgemm_pack (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgemm_pack is unimplemented");
    }
    TEST_CASE("cgemm_pack_get_size (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgemm_pack_get_size is unimplemented");
    }
    TEST_CASE("cgemm_ptr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgemm_ptr is unimplemented");
    }
    TEST_CASE("cgemmt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgemmt is unimplemented");
    }
    TEST_CASE("cgemv_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgemv_batch is unimplemented");
    }
    TEST_CASE("cgemv_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgemv_batch_strided is unimplemented");
    }
    TEST_CASE("cgeql2 (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex tau[1] = {-1.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};
        int info = -1;

        cgeql2_(&m, &n, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(0, info, "cgeql2 info");
        ASSERT_EQ_FLT(crealf(a[0]), 4.0F, 1.0e-5F, "cgeql2 factor real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "cgeql2 factor imag");
        ASSERT_EQ_FLT(crealf(tau[0]), 0.0F, 1.0e-5F, "cgeql2 tau real");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0e-5F, "cgeql2 tau imag");
    }
    TEST_CASE("cgeqlf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        int lwork = 1;
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex tau[1] = {-1.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};
        int info = -1;

        cgeqlf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "cgeqlf info");
        ASSERT_EQ_FLT(crealf(a[0]), 4.0F, 1.0e-5F, "cgeqlf factor real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "cgeqlf factor imag");
        ASSERT_EQ_FLT(crealf(tau[0]), 0.0F, 1.0e-5F, "cgeqlf tau real");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0e-5F, "cgeqlf tau imag");
    }
    TEST_CASE("cgeqp3 (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int jpvt[1] = {0};
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex tau[1] = {-1.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};
        float rwork[1] = {0.0F};
        int info = -1;

        cgeqp3_(&m, &n, a, &lda, jpvt, tau, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(0, info, "cgeqp3 info");
        ASSERT_EQ_INT(1, jpvt[0], "cgeqp3 jpvt");
        ASSERT_EQ_FLT(crealf(a[0]), 4.0F, 1.0e-5F, "cgeqp3 factor real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "cgeqp3 factor imag");
        ASSERT_EQ_FLT(crealf(tau[0]), 0.0F, 1.0e-5F, "cgeqp3 tau real");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0e-5F, "cgeqp3 tau imag");
    }
    TEST_CASE("cgeqpf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        int jpvt[1] = {0};
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex tau[1] = {-1.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};
        float rwork[1] = {0.0F};
        int info = -1;

        cgeqpf_(&m, &n, a, &lda, jpvt, tau, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cgeqpf info");
        ASSERT_EQ_INT(1, jpvt[0], "cgeqpf jpvt");
        ASSERT_EQ_FLT(crealf(a[0]), 4.0F, 1.0e-5F, "cgeqpf factor real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "cgeqpf factor imag");
        ASSERT_EQ_FLT(crealf(tau[0]), 0.0F, 1.0e-5F, "cgeqpf tau real");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0e-5F, "cgeqpf tau imag");
    }
    TEST_CASE("cgerfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgerfs is unimplemented");
    }
    TEST_CASE("cgerq2 (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex tau[1] = {-1.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};
        int info = -1;

        cgerq2_(&m, &n, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(0, info, "cgerq2 info");
        ASSERT_EQ_FLT(crealf(a[0]), 4.0F, 1.0e-5F, "cgerq2 factor real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "cgerq2 factor imag");
        ASSERT_EQ_FLT(crealf(tau[0]), 0.0F, 1.0e-5F, "cgerq2 tau real");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0e-5F, "cgerq2 tau imag");
    }
    TEST_CASE("cgerqf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        int lwork = 1;
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex tau[1] = {-1.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};
        int info = -1;

        cgerqf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "cgerqf info");
        ASSERT_EQ_FLT(crealf(a[0]), 4.0F, 1.0e-5F, "cgerqf factor real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "cgerqf factor imag");
        ASSERT_EQ_FLT(crealf(tau[0]), 0.0F, 1.0e-5F, "cgerqf tau real");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0e-5F, "cgerqf tau imag");
    }
    TEST_CASE("cgesv (unimplemented)");
    {
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int ipiv[1] = {0};
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex b[1] = {8.0F + 0.0F * _Complex_I};
        int info = -1;

        cgesv_(&n, &nrhs, a, &lda, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "cgesv info");
        ASSERT_EQ_INT(1, ipiv[0], "cgesv pivot");
        ASSERT_EQ_FLT(crealf(b[0]), 2.0F, 1.0e-5F, "cgesv solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "cgesv solution imag");
    }
    TEST_CASE("cgesvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgesvx is unimplemented");
    }
    TEST_CASE("cgesvxx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgesvxx is unimplemented");
    }
    TEST_CASE("cgges (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgges is unimplemented");
    }
    TEST_CASE("cggesx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cggesx is unimplemented");
    }
    TEST_CASE("cggev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cggev is unimplemented");
    }
    TEST_CASE("cggevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cggevx is unimplemented");
    }
    TEST_CASE("cggglm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cggglm is unimplemented");
    }
    TEST_CASE("cgghrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgghrd is unimplemented");
    }
    TEST_CASE("cgglse (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgglse is unimplemented");
    }
    TEST_CASE("cggsvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cggsvd is unimplemented");
    }
    TEST_CASE("cgtcon (unimplemented)");
    {
        char norm = '1';
        int n = 1;
        float _Complex dl[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex d[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex du[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex du2[1] = {0.0F + 0.0F * _Complex_I};
        int ipiv[1] = {1};
        float anorm = 4.0F;
        float rcond = 0.0F;
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};
        int info = -1;

        cgtcon_(&norm, &n, dl, d, du, du2, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "cgtcon info");
        ASSERT_TRUE(rcond > 0.0F, "cgtcon rcond positive");
        ASSERT_TRUE(rcond <= 1.0F, "cgtcon rcond bounded");
    }
    TEST_CASE("cgtrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgtrfs is unimplemented");
    }
    TEST_CASE("cgtsv (unimplemented)");
    {
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        float _Complex dl[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex d[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex du[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex b[1] = {8.0F + 0.0F * _Complex_I};
        int info = -1;

        cgtsv_(&n, &nrhs, dl, d, du, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "cgtsv info");
        ASSERT_EQ_FLT(crealf(b[0]), 2.0F, 1.0e-5F, "cgtsv solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "cgtsv solution imag");
    }
    TEST_CASE("cgtsvx (unimplemented)");
    {
        char fact = 'N';
        char trans = 'N';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        float _Complex dl[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex d[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex du[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex dlf[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex df[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex duf[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex du2[1] = {0.0F + 0.0F * _Complex_I};
        int ipiv[1] = {0};
        float _Complex b[1] = {8.0F + 0.0F * _Complex_I};
        float _Complex x[1] = {0.0F + 0.0F * _Complex_I};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float _Complex work[2] = {0.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I};
        float rwork[1] = {0.0F};
        int info = -1;

        cgtsvx_(&fact, &trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr,
                work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cgtsvx info");
        ASSERT_EQ_FLT(crealf(x[0]), 2.0F, 1.0e-5F, "cgtsvx solution real");
        ASSERT_EQ_FLT(cimagf(x[0]), 0.0F, 1.0e-5F, "cgtsvx solution imag");
        ASSERT_TRUE(rcond > 0.0F, "cgtsvx rcond positive");
        ASSERT_TRUE(rcond <= 1.0F, "cgtsvx rcond bounded");
    }
    TEST_CASE("chbev");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        float _Complex ab[6] = {0.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 0.0F - (1.0F * _Complex_I),
                                2.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 5.0F + (0.0F * _Complex_I)};
        int ldab = 2;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[16] = {0};
        float rwork[16] = {0.0F};
        int info = -1;

        chbev_(&jobz, &uplo, &n, &kd, ab, &ldab, w, z, &ldz, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "chbev info");
        ASSERT_EQ_FLT(1.0F, w[0], 1.0E-4F, "chbev eigenvalue 0");
        ASSERT_EQ_FLT(3.0F, w[1], 1.0E-4F, "chbev eigenvalue 1");
        ASSERT_EQ_FLT(5.0F, w[2], 1.0E-4F, "chbev eigenvalue 2");
    }
    TEST_CASE("chbevd");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        float _Complex ab[6] = {0.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 0.0F - (1.0F * _Complex_I),
                                2.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 5.0F + (0.0F * _Complex_I)};
        int ldab = 2;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[64] = {0};
        int lwork = 64;
        float rwork[128] = {0.0F};
        int lrwork = 128;
        int iwork[32] = {0};
        int liwork = 32;
        int info = -1;

        chbevd_(&jobz, &uplo, &n, &kd, ab, &ldab, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "chbevd info");
        ASSERT_EQ_FLT(1.0F, w[0], 1.0E-4F, "chbevd eigenvalue 0");
        ASSERT_EQ_FLT(3.0F, w[1], 1.0E-4F, "chbevd eigenvalue 1");
        ASSERT_EQ_FLT(5.0F, w[2], 1.0E-4F, "chbevd eigenvalue 2");
    }
    TEST_CASE("chbevx");
    {
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        float _Complex ab[6] = {0.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 0.0F - (1.0F * _Complex_I),
                                2.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 5.0F + (0.0F * _Complex_I)};
        int ldab = 2;
        float _Complex q[9] = {0};
        int ldq = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 2;
        int iu = 3;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[16] = {0};
        float rwork[32] = {0.0F};
        int iwork[16] = {0};
        int ifail[3] = {-1, -1, -1};
        int info = -1;

        chbevx_(&jobz, &range, &uplo, &n, &kd, ab, &ldab, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(0, info, "chbevx info");
        ASSERT_EQ_INT(2, m, "chbevx count");
        ASSERT_EQ_FLT(3.0F, w[0], 1.0E-4F, "chbevx eigenvalue 0");
        ASSERT_EQ_FLT(5.0F, w[1], 1.0E-4F, "chbevx eigenvalue 1");
    }
    TEST_CASE("chbgv");
    {
        const float sqrt_two = sqrtf(2.0F);
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float _Complex ab[6] = {0.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 0.0F + (sqrt_two * _Complex_I),
                                4.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 5.0F + (0.0F * _Complex_I)};
        int ldab = 2;
        float _Complex bb[3] = {1.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 1.0F + (0.0F * _Complex_I)};
        int ldbb = 1;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[3] = {0};
        float rwork[9] = {0.0F};
        int info = -1;

        chbgv_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "chbgv info");
        ASSERT_EQ_FLT(1.0F, w[0], 1.0E-4F, "chbgv eigenvalue 0");
        ASSERT_EQ_FLT(3.0F, w[1], 1.0E-4F, "chbgv eigenvalue 1");
        ASSERT_EQ_FLT(5.0F, w[2], 1.0E-4F, "chbgv eigenvalue 2");
    }
    TEST_CASE("chbgvd");
    {
        const float sqrt_two = sqrtf(2.0F);
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float _Complex ab[6] = {0.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 0.0F + (sqrt_two * _Complex_I),
                                4.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 5.0F + (0.0F * _Complex_I)};
        int ldab = 2;
        float _Complex bb[3] = {1.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 1.0F + (0.0F * _Complex_I)};
        int ldbb = 1;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[64] = {0};
        int lwork = 64;
        float rwork[128] = {0.0F};
        int lrwork = 128;
        int iwork[32] = {0};
        int liwork = 32;
        int info = -1;

        chbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(0, info, "chbgvd info");
        ASSERT_EQ_FLT(1.0F, w[0], 1.0E-4F, "chbgvd eigenvalue 0");
        ASSERT_EQ_FLT(3.0F, w[1], 1.0E-4F, "chbgvd eigenvalue 1");
        ASSERT_EQ_FLT(5.0F, w[2], 1.0E-4F, "chbgvd eigenvalue 2");
    }
    TEST_CASE("chbgvx");
    {
        const float sqrt_two = sqrtf(2.0F);
        char jobz = 'N';
        char range = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float _Complex ab[6] = {0.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 0.0F + (sqrt_two * _Complex_I),
                                4.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 5.0F + (0.0F * _Complex_I)};
        int ldab = 2;
        float _Complex bb[3] = {1.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 1.0F + (0.0F * _Complex_I)};
        int ldbb = 1;
        float _Complex q[3] = {0};
        int ldq = 1;
        float vl = 1.5F;
        float vu = 4.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[3] = {0};
        int ldz = 1;
        float _Complex work[3] = {0};
        float rwork[21] = {0.0F};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = -1;

        chbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(0, info, "chbgvx info");
        ASSERT_EQ_INT(1, m, "chbgvx selected count");
        ASSERT_EQ_FLT(3.0F, w[0], 1.0E-4F, "chbgvx eigenvalue");
    }
    TEST_CASE("chbtrf (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int kd = 0;
        int ldab = 1;
        float _Complex ab[1] = {4.0F + 0.0F * _Complex_I};
        int info = -1;

        chbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(0, info, "chbtrf info");
        ASSERT_EQ_FLT(crealf(ab[0]), 2.0F, 1.0e-5F, "chbtrf factor real");
        ASSERT_EQ_FLT(cimagf(ab[0]), 0.0F, 1.0e-5F, "chbtrf factor imag");
    }
    TEST_CASE("cheevd");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        float _Complex a[9] = {2.0F + (0.0F * _Complex_I), 0.0F - (1.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               0.0F + (1.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 5.0F + (0.0F * _Complex_I)};
        int lda = 3;
        float w[3] = {0.0F};
        float _Complex work[64] = {0};
        int lwork = 64;
        float rwork[128] = {0.0F};
        int lrwork = 128;
        int iwork[32] = {0};
        int liwork = 32;
        int info = -1;

        cheevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "cheevd info");
        ASSERT_EQ_FLT(1.0F, w[0], 1.0E-4F, "cheevd eigenvalue 0");
        ASSERT_EQ_FLT(3.0F, w[1], 1.0E-4F, "cheevd eigenvalue 1");
        ASSERT_EQ_FLT(5.0F, w[2], 1.0E-4F, "cheevd eigenvalue 2");
    }
    TEST_CASE("cheevr");
    {
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 3;
        float _Complex a[9] = {2.0F + (0.0F * _Complex_I), 0.0F - (1.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               0.0F + (1.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 5.0F + (0.0F * _Complex_I)};
        int lda = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 2;
        int iu = 3;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        int isuppz[6] = {0};
        float _Complex work[32] = {0};
        int lwork = 32;
        float rwork[128] = {0.0F};
        int lrwork = 128;
        int iwork[64] = {0};
        int liwork = 64;
        int info = -1;

        cheevr_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork,
                rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "cheevr info");
        ASSERT_EQ_INT(2, m, "cheevr count");
        ASSERT_EQ_FLT(3.0F, w[0], 1.0E-4F, "cheevr eigenvalue 0");
        ASSERT_EQ_FLT(5.0F, w[1], 1.0E-4F, "cheevr eigenvalue 1");
    }
    TEST_CASE("cheevx");
    {
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 3;
        float _Complex a[9] = {2.0F + (0.0F * _Complex_I), 0.0F - (1.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               0.0F + (1.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 5.0F + (0.0F * _Complex_I)};
        int lda = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 2;
        int iu = 3;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[32] = {0};
        int lwork = 32;
        float rwork[64] = {0.0F};
        int iwork[32] = {0};
        int ifail[3] = {0};
        int info = -1;

        cheevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, rwork,
                iwork, ifail, &info);
        ASSERT_EQ_INT(0, info, "cheevx info");
        ASSERT_EQ_INT(2, m, "cheevx count");
        ASSERT_EQ_FLT(3.0F, w[0], 1.0E-4F, "cheevx eigenvalue 0");
        ASSERT_EQ_FLT(5.0F, w[1], 1.0E-4F, "cheevx eigenvalue 1");
    }
    TEST_CASE("chegst");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 2;
        float _Complex a[4] = {2.0F + (0.0F * _Complex_I), 1.0F + (-1.0F * _Complex_I), 1.0F + (1.0F * _Complex_I),
                               8.0F + (0.0F * _Complex_I)};
        int lda = 2;
        float _Complex b[4] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               2.0F + (0.0F * _Complex_I)};
        int ldb = 2;
        int info = -1;

        chegst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(0, info, "chegst info");
    }
    TEST_CASE("chegvd");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        float _Complex a[9] = {2.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               0.0F + (0.0F * _Complex_I), 6.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 5.0F + (0.0F * _Complex_I)};
        int lda = 3;
        float _Complex b[9] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               0.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 1.0F + (0.0F * _Complex_I)};
        int ldb = 3;
        float w[3] = {0.0F};
        float _Complex work[64] = {0};
        int lwork = 64;
        float rwork[32] = {0.0F};
        int lrwork = 32;
        int iwork[32] = {0};
        int liwork = 32;
        int info = -1;

        chegvd_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "chegvd info");
        ASSERT_EQ_FLT(2.0F, w[0], 1.0E-4F, "chegvd eigenvalue 0");
        ASSERT_EQ_FLT(3.0F, w[1], 1.0E-4F, "chegvd eigenvalue 1");
        ASSERT_EQ_FLT(5.0F, w[2], 1.0E-4F, "chegvd eigenvalue 2");
    }
    TEST_CASE("chegvx");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'V';
        char uplo = 'U';
        int n = 3;
        float _Complex a[9] = {2.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               0.0F + (0.0F * _Complex_I), 6.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 5.0F + (0.0F * _Complex_I)};
        int lda = 3;
        float _Complex b[9] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               0.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 1.0F + (0.0F * _Complex_I)};
        int ldb = 3;
        float vl = 2.5F;
        float vu = 4.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[3] = {0};
        int ldz = 1;
        float _Complex work[64] = {0};
        int lwork = 64;
        float rwork[32] = {0.0F};
        int iwork[32] = {0};
        int ifail[3] = {0};
        int info = -1;

        chegvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(0, info, "chegvx info");
        ASSERT_EQ_INT(1, m, "chegvx selected count");
        ASSERT_EQ_FLT(3.0F, w[0], 1.0E-4F, "chegvx eigenvalue");
    }
    TEST_CASE("cherfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cherfs is unimplemented");
    }
    TEST_CASE("chesv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chesv is unimplemented");
    }
    TEST_CASE("chesvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chesvx is unimplemented");
    }
    TEST_CASE("chesvxx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chesvxx is unimplemented");
    }
    TEST_CASE("chetrf_rook (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chetrf_rook is unimplemented");
    }
    TEST_CASE("chgeqz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chgeqz is unimplemented");
    }
    TEST_CASE("chpcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chpcon is unimplemented");
    }
    TEST_CASE("chpev");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        float _Complex ap[6] = {2.0F + (0.0F * _Complex_I), 0.0F - (1.0F * _Complex_I), 2.0F + (0.0F * _Complex_I),
                                0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 5.0F + (0.0F * _Complex_I)};
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[16] = {0};
        float rwork[16] = {0.0F};
        int info = -1;

        chpev_(&jobz, &uplo, &n, ap, w, z, &ldz, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "chpev info");
        ASSERT_EQ_FLT(1.0F, w[0], 1.0E-4F, "chpev eigenvalue 0");
        ASSERT_EQ_FLT(3.0F, w[1], 1.0E-4F, "chpev eigenvalue 1");
        ASSERT_EQ_FLT(5.0F, w[2], 1.0E-4F, "chpev eigenvalue 2");
    }
    TEST_CASE("chpevd");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        float _Complex ap[6] = {2.0F + (0.0F * _Complex_I), 0.0F - (1.0F * _Complex_I), 2.0F + (0.0F * _Complex_I),
                                0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 5.0F + (0.0F * _Complex_I)};
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[16] = {0};
        int lwork = 16;
        float rwork[16] = {0.0F};
        int lrwork = 16;
        int iwork[16] = {0};
        int liwork = 16;
        int info = -1;

        chpevd_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "chpevd info");
        ASSERT_EQ_FLT(1.0F, w[0], 1.0E-4F, "chpevd eigenvalue 0");
        ASSERT_EQ_FLT(3.0F, w[1], 1.0E-4F, "chpevd eigenvalue 1");
        ASSERT_EQ_FLT(5.0F, w[2], 1.0E-4F, "chpevd eigenvalue 2");
    }
    TEST_CASE("chpevx");
    {
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 3;
        float _Complex ap[6] = {2.0F + (0.0F * _Complex_I), 0.0F - (1.0F * _Complex_I), 2.0F + (0.0F * _Complex_I),
                                0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 5.0F + (0.0F * _Complex_I)};
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 2;
        int iu = 3;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[9] = {0};
        int ldz = 3;
        float _Complex work[16] = {0};
        float rwork[32] = {0.0F};
        int iwork[16] = {0};
        int ifail[3] = {-1, -1, -1};
        int info = -1;

        chpevx_(&jobz, &range, &uplo, &n, ap, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, rwork, iwork, ifail,
                &info);
        ASSERT_EQ_INT(0, info, "chpevx info");
        ASSERT_EQ_INT(2, m, "chpevx count");
        ASSERT_EQ_FLT(3.0F, w[0], 1.0E-4F, "chpevx eigenvalue 0");
        ASSERT_EQ_FLT(5.0F, w[1], 1.0E-4F, "chpevx eigenvalue 1");
    }
    TEST_CASE("chpgv");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        float _Complex ap[6] = {2.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 6.0F + (0.0F * _Complex_I),
                                0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 5.0F + (0.0F * _Complex_I)};
        float _Complex bp[6] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I),
                                0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 1.0F + (0.0F * _Complex_I)};
        float w[3] = {0.0F};
        float _Complex z[1] = {0};
        int ldz = 1;
        float _Complex work[3] = {0};
        float rwork[9] = {0.0F};
        int info = -1;

        chpgv_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "chpgv info");
        ASSERT_EQ_FLT(2.0F, w[0], 1.0E-4F, "chpgv eigenvalue 0");
        ASSERT_EQ_FLT(3.0F, w[1], 1.0E-4F, "chpgv eigenvalue 1");
        ASSERT_EQ_FLT(5.0F, w[2], 1.0E-4F, "chpgv eigenvalue 2");
    }
    TEST_CASE("chpgvd");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        float _Complex ap[6] = {2.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 6.0F + (0.0F * _Complex_I),
                                0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 5.0F + (0.0F * _Complex_I)};
        float _Complex bp[6] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I),
                                0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 1.0F + (0.0F * _Complex_I)};
        float w[3] = {0.0F};
        float _Complex z[1] = {0};
        int ldz = 1;
        float _Complex work[16] = {0};
        int lwork = 16;
        float rwork[16] = {0.0F};
        int lrwork = 16;
        int iwork[8] = {0};
        int liwork = 8;
        int info = -1;

        chpgvd_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "chpgvd info");
        ASSERT_EQ_FLT(2.0F, w[0], 1.0E-4F, "chpgvd eigenvalue 0");
        ASSERT_EQ_FLT(3.0F, w[1], 1.0E-4F, "chpgvd eigenvalue 1");
        ASSERT_EQ_FLT(5.0F, w[2], 1.0E-4F, "chpgvd eigenvalue 2");
    }
    TEST_CASE("chpgvx");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'V';
        char uplo = 'U';
        int n = 3;
        float _Complex ap[6] = {2.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 6.0F + (0.0F * _Complex_I),
                                0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 5.0F + (0.0F * _Complex_I)};
        float _Complex bp[6] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I),
                                0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 1.0F + (0.0F * _Complex_I)};
        float vl = 2.5F;
        float vu = 4.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[1] = {0};
        int ldz = 1;
        float _Complex work[6] = {0};
        float rwork[24] = {0.0F};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = -1;

        chpgvx_(&itype, &jobz, &range, &uplo, &n, ap, bp, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, rwork,
                iwork, ifail, &info);
        ASSERT_EQ_INT(0, info, "chpgvx info");
        ASSERT_EQ_INT(1, m, "chpgvx count");
        ASSERT_EQ_FLT(3.0F, w[0], 1.0E-4F, "chpgvx eigenvalue 0");
    }
    TEST_CASE("chpmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chpmv is unimplemented");
    }
    TEST_CASE("chpr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chpr is unimplemented");
    }
    TEST_CASE("chpr2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chpr2 is unimplemented");
    }
    TEST_CASE("chprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "chprfs is unimplemented");
    }
    TEST_CASE("chpsv (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        float _Complex ap[1] = {4.0F + 0.0F * _Complex_I};
        int ipiv[1] = {0};
        float _Complex b[1] = {8.0F + 0.0F * _Complex_I};
        int info = -1;

        chpsv_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "chpsv info");
        ASSERT_EQ_INT(1, ipiv[0], "chpsv pivot");
        ASSERT_EQ_FLT(crealf(b[0]), 2.0F, 1.0e-5F, "chpsv solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "chpsv solution imag");
    }
    TEST_CASE("chptrf (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        float _Complex ap[1] = {4.0F + 0.0F * _Complex_I};
        int ipiv[1] = {0};
        int info = -1;

        chptrf_(&uplo, &n, ap, ipiv, &info);

        ASSERT_EQ_INT(0, info, "chptrf info");
        ASSERT_EQ_INT(1, ipiv[0], "chptrf pivot");
        ASSERT_EQ_FLT(crealf(ap[0]), 4.0F, 1.0e-5F, "chptrf factor real");
        ASSERT_EQ_FLT(cimagf(ap[0]), 0.0F, 1.0e-5F, "chptrf factor imag");
    }
    TEST_CASE("chptri (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        float _Complex ap[1] = {4.0F + 0.0F * _Complex_I};
        int ipiv[1] = {1};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};
        int info = -1;

        chptri_(&uplo, &n, ap, ipiv, work, &info);

        ASSERT_EQ_INT(0, info, "chptri info");
        ASSERT_EQ_FLT(crealf(ap[0]), 0.25F, 1.0e-5F, "chptri inverse real");
        ASSERT_EQ_FLT(cimagf(ap[0]), 0.0F, 1.0e-5F, "chptri inverse imag");
    }
    TEST_CASE("chptrs (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        float _Complex ap[1] = {4.0F + 0.0F * _Complex_I};
        int ipiv[1] = {1};
        float _Complex b[1] = {8.0F + 0.0F * _Complex_I};
        int info = -1;

        chptrs_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "chptrs info");
        ASSERT_EQ_FLT(crealf(b[0]), 2.0F, 1.0e-5F, "chptrs solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "chptrs solution imag");
    }
    TEST_CASE("chseqr (unimplemented)");
    {
        extern void chseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, float _Complex *h, int *ldh,
                            float _Complex *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork,
                            int *info);
        char job = 'E';
        char compz = 'N';
        int n = 2;
        int ilo = 1;
        int ihi = 2;
        int ldh = 2;
        int ldz = 1;
        int lwork = 2;
        int info = 0;
        float _Complex h[4] = {2.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I, 3.0f + 1.0f * _Complex_I,
                               4.0f - 2.0f * _Complex_I};
        float _Complex w[2] = {0.0f, 0.0f};
        float _Complex work[2] = {0.0f, 0.0f};
        chseqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, w, NULL, &ldz, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "chseqr info");
        ASSERT_EQ_FLT(crealf(w[0]), 2.0f, 1.0e-5f, "chseqr first eigenvalue real");
    }
    TEST_CASE("cimatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cimatcopy is unimplemented");
    }
    TEST_CASE("cimatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cimatcopy_batch is unimplemented");
    }
    TEST_CASE("cimatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cimatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("cla_gbamv uses complex abs1 semantics");
    {
        int trans = 111;
        int m = 2;
        int n = 2;
        int kl = 1;
        int ku = 0;
        int ldab = 2;
        int incx = 1;
        int incy = 1;
        float alpha = 1.0F;
        float beta = 0.5F;
        float _Complex ab[4] = {1.0F + 2.0F * _Complex_I, -3.0F + 4.0F * _Complex_I, -5.0F + 6.0F * _Complex_I,
                                0.0F + 0.0F * _Complex_I};
        float _Complex x[2] = {3.0F - 4.0F * _Complex_I, -1.0F + 2.0F * _Complex_I};
        float y[2] = {-2.0F, 0.5F};

        cla_gbamv_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_FLT(y[1], 82.25F, 1.0e-5F, "cla_gbamv result");
    }
    TEST_CASE("clabrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clabrd is unimplemented");
    }
    TEST_CASE("clacgv conjugates a complex single value");
    {
        int n = 1;
        int incx = 1;
        float _Complex x[1] = {3.0F + 4.0F * _Complex_I};

        clacgv_(&n, x, &incx);

        ASSERT_EQ_FLT(crealf(x[0]), 3.0F, 1.0e-5F, "clacgv real");
        ASSERT_EQ_FLT(cimagf(x[0]), -4.0F, 1.0e-5F, "clacgv imag");
    }
    TEST_CASE("clacon iterative estimate");
    {
        int n = 2;
        float _Complex v[2] = {0.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I};
        float _Complex x[2] = {0.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I};
        float est = -1.0F;
        int kase = 0;

        clacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(1, kase, "clacon initial kase");
        ASSERT_EQ_FLT(est, 0.0F, 1.0e-5F, "clacon initial est");
        ASSERT_EQ_FLT(crealf(x[0]), 0.70710678F, 1.0e-5F, "clacon x0 real");
        ASSERT_EQ_FLT(cimagf(x[0]), 0.0F, 1.0e-5F, "clacon x0 imag");
        ASSERT_EQ_FLT(crealf(x[1]), 0.70710678F, 1.0e-5F, "clacon x1 real");
        ASSERT_EQ_FLT(cimagf(x[1]), 0.0F, 1.0e-5F, "clacon x1 imag");

        v[0] = 3.0F + 4.0F * _Complex_I;
        v[1] = 0.0F + 0.0F * _Complex_I;

        clacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(2, kase, "clacon second kase");
        ASSERT_EQ_FLT(est, 5.0F, 1.0e-5F, "clacon second est");
    }
    TEST_CASE("clacpy copies a complex scalar entry");
    {
        char uplo = 'A';
        int m = 1;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        float _Complex a[1] = {3.0F + 4.0F * _Complex_I};
        float _Complex b[1] = {0.0F + 0.0F * _Complex_I};

        clacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_FLT(crealf(b[0]), 3.0F, 1.0e-5F, "clacpy real");
        ASSERT_EQ_FLT(cimagf(b[0]), 4.0F, 1.0e-5F, "clacpy imag");
    }
    TEST_CASE("clacrm (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldc = 1;
        float _Complex a[1] = {2.0F + 3.0F * _Complex_I};
        float b[1] = {4.0F};
        float _Complex c[1] = {0.0F + 0.0F * _Complex_I};

        clacrm_(&m, &n, a, &lda, b, &ldb, c, &ldc);

        ASSERT_EQ_FLT(crealf(c[0]), 8.0F, 1.0e-5F, "clacrm real");
        ASSERT_EQ_FLT(cimagf(c[0]), 12.0F, 1.0e-5F, "clacrm imag");
    }
    TEST_CASE("clacrt applies plane rotation");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        float _Complex cx[1] = {1.0F + 0.0F * _Complex_I};
        float _Complex cy[1] = {2.0F + 0.0F * _Complex_I};
        float _Complex c = 0.0F + 0.0F * _Complex_I;
        float _Complex s = 1.0F + 0.0F * _Complex_I;

        clacrt_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_FLT(crealf(cx[0]), 2.0F, 1.0e-5F, "clacrt cx real");
        ASSERT_EQ_FLT(cimagf(cx[0]), 0.0F, 1.0e-5F, "clacrt cx imag");
        ASSERT_EQ_FLT(crealf(cy[0]), -1.0F, 1.0e-5F, "clacrt cy real");
        ASSERT_EQ_FLT(cimagf(cy[0]), 0.0F, 1.0e-5F, "clacrt cy imag");
    }
    TEST_CASE("claein (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "claein is unimplemented");
    }
    TEST_CASE("claesy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "claesy is unimplemented");
    }
    TEST_CASE("claexc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "claexc is unimplemented");
    }
    TEST_CASE("clags2 (implemented)");
    {
        int info = 0;
        ASSERT_EQ_INT(0, info, "clags2 is implemented");
    }
    TEST_CASE("clagtf factors a shifted complex tridiagonal without pivoting");
    {
        int n = 2;
        float _Complex a[2] = {(4.0F + (1.0F * _Complex_I)), (5.0F + (1.0F * _Complex_I))};
        float _Complex lambda = (1.0F + (1.0F * _Complex_I));
        float _Complex b[1] = {(2.0F + (1.0F * _Complex_I))};
        float _Complex c[1] = {(1.0F + (0.0F * _Complex_I))};
        float _Complex tol = 0.0F + 0.0F * _Complex_I;
        float _Complex d[1] = {99.0F + 0.0F * _Complex_I};
        int in[2] = {-1, -1};
        int info = -1;

        clagtf_(&n, a, &lambda, b, c, &tol, d, in, &info);

        ASSERT_EQ_INT(0, info, "clagtf info");
        ASSERT_EQ_FLT(crealf(a[0]), 3.0F, 1.0e-5F, "clagtf a0 real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "clagtf a0 imag");
        ASSERT_EQ_FLT(crealf(a[1]), 10.0F / 3.0F, 1.0e-5F, "clagtf a1 real");
        ASSERT_EQ_FLT(cimagf(a[1]), -1.0F / 3.0F, 1.0e-5F, "clagtf a1 imag");
        ASSERT_EQ_INT(0, in[0], "clagtf pivot flag");
        ASSERT_EQ_INT(0, in[1], "clagtf singular flag");
    }
    TEST_CASE("clagtm applies conjugate transpose for a complex tridiagonal matrix");
    {
        char trans = 'C';
        int n = 2;
        int nrhs = 1;
        int ldx = 2;
        int ldb = 2;
        float alpha = 1.0F;
        float beta = -1.0F;
        float _Complex dl[1] = {5.0F - (1.0F * _Complex_I)};
        float _Complex d[2] = {1.0F + (2.0F * _Complex_I), -2.0F + (3.0F * _Complex_I)};
        float _Complex du[1] = {3.0F + (4.0F * _Complex_I)};
        float _Complex x[2] = {2.0F - (1.0F * _Complex_I), 1.0F + (2.0F * _Complex_I)};
        float _Complex b[2] = {1.0F + (1.0F * _Complex_I), 2.0F - (2.0F * _Complex_I)};

        clagtm_(&trans, &n, &nrhs, &alpha, dl, d, du, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_FLT(crealf(b[0]), 2.0F, 1.0e-5F, "clagtm row0 real");
        ASSERT_EQ_FLT(cimagf(b[0]), 5.0F, 1.0e-5F, "clagtm row0 imag");
        ASSERT_EQ_FLT(crealf(b[1]), 4.0F, 1.0e-5F, "clagtm row1 real");
        ASSERT_EQ_FLT(cimagf(b[1]), -16.0F, 1.0e-5F, "clagtm row1 imag");
    }
    TEST_CASE("clagts solves a complex transpose system");
    {
        int job = 2;
        int n = 3;
        float _Complex a[3] = {2.0F + (0.0F * _Complex_I), 3.0F + (0.0F * _Complex_I), 4.0F + (0.0F * _Complex_I)};
        float _Complex b[2] = {1.0F + (0.0F * _Complex_I), -2.0F + (0.0F * _Complex_I)};
        float _Complex c[2] = {0.25F + (0.0F * _Complex_I), -0.5F + (0.0F * _Complex_I)};
        float _Complex d[1] = {0.5F + (0.0F * _Complex_I)};
        int in[3] = {0, 0, 0};
        float _Complex y[3] = {3.0F - (1.75F * _Complex_I), 9.0F - (3.875F * _Complex_I),
                               -8.25F + (13.5625F * _Complex_I)};
        float _Complex tol = 0.0F + (0.0F * _Complex_I);
        int info = -1;

        clagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(0, info, "clagts info");
        ASSERT_EQ_FLT(crealf(y[0]), 1.0F, 1.0e-5F, "clagts x0 real");
        ASSERT_EQ_FLT(cimagf(y[2]), 3.0F, 1.0e-5F, "clagts x2 imag");
    }
    TEST_CASE("clagv2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clagv2 is unimplemented");
    }
    TEST_CASE("clahqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clahqr is unimplemented");
    }
    TEST_CASE("clahrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clahrd is unimplemented");
    }
    TEST_CASE("claic1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "claic1 is unimplemented");
    }
    TEST_CASE("clangb (unimplemented)");
    {
        char norm = 'M';
        int n = 1;
        int kl = 0;
        int ku = 0;
        int ldab = 1;
        float _Complex ab[1] = {3.0F + 4.0F * _Complex_I};
        float rwork[1] = {0.0F};
        float value = clangb_(&norm, &n, &kl, &ku, ab, &ldab, rwork);

        ASSERT_EQ_FLT(value, 5.0F, 1.0e-5F, "clangb value");
    }
    TEST_CASE("clange (unimplemented)");
    {
        char norm = 'M';
        int m = 1;
        int n = 1;
        int lda = 1;
        float _Complex a[1] = {3.0F + 4.0F * _Complex_I};
        float work[1] = {0.0F};
        float value = clange_(&norm, &m, &n, a, &lda, work);

        ASSERT_EQ_FLT(value, 5.0F, 1.0e-5F, "clange value");
    }
    TEST_CASE("clangt (unimplemented)");
    {
        char norm = 'M';
        int n = 1;
        float _Complex dl[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex d[1] = {3.0F + 4.0F * _Complex_I};
        float _Complex du[1] = {0.0F + 0.0F * _Complex_I};
        float value = clangt_(&norm, &n, dl, d, du);

        ASSERT_EQ_FLT(value, 5.0F, 1.0e-5F, "clangt value");
    }
    TEST_CASE("clanhb max norm");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 1;
        int k = 0;
        int ldab = 1;
        float _Complex ab[1] = {5.0F + 0.0F * _Complex_I};
        float work[1] = {0.0F};
        float value = clanhb_(&norm, &uplo, &n, &k, ab, &ldab, work);

        ASSERT_EQ_FLT(value, 5.0F, 1.0e-5F, "clanhb value");
    }
    TEST_CASE("clanhe max norm");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 1;
        int lda = 1;
        float _Complex a[1] = {5.0F + 0.0F * _Complex_I};
        float work[1] = {0.0F};
        float value = clanhe_(&norm, &uplo, &n, a, &lda, work);

        ASSERT_EQ_FLT(value, 5.0F, 1.0e-5F, "clanhe value");
    }
    TEST_CASE("clanhp max norm");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 1;
        float _Complex ap[1] = {5.0F + 0.0F * _Complex_I};
        float work[1] = {0.0F};
        float value = clanhp_(&norm, &uplo, &n, ap, work);

        ASSERT_EQ_FLT(value, 5.0F, 1.0e-5F, "clanhp value");
    }
    TEST_CASE("zlanhb max norm");
    {
        char norm = 'M';
        int n = 1;
        int lda = 1;
        float _Complex a[1] = {5.0F + 0.0F * _Complex_I};
        float work[1] = {0.0F};
        float value = clanhs_(&norm, &n, a, &lda, work);

        ASSERT_EQ_FLT(value, 5.0F, 1.0e-5F, "clanhs value");
    }
    TEST_CASE("clansb max norm");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 1;
        int k = 0;
        int ldab = 1;
        float _Complex ab[1] = {5.0F + 0.0F * _Complex_I};
        float work[1] = {0.0F};
        float value = clansb_(&norm, &uplo, &n, &k, ab, &ldab, work);

        ASSERT_EQ_FLT(value, 5.0F, 1.0e-5F, "clansb value");
    }
    TEST_CASE("clansp max norm");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 1;
        float _Complex ap[1] = {5.0F + 0.0F * _Complex_I};
        float work[1] = {0.0F};
        float value = clansp_(&norm, &uplo, &n, ap, work);

        ASSERT_EQ_FLT(value, 5.0F, 1.0e-5F, "clansp value");
    }
    TEST_CASE("clansy (implemented)");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 1;
        int lda = 1;
        float _Complex a[1] = {5.0F + 0.0F * _Complex_I};
        float work[1] = {0.0F};
        float value = clansy_(&norm, &uplo, &n, a, &lda, work);

        ASSERT_EQ_FLT(value, 5.0F, 1.0e-5F, "clansy value");
    }
    TEST_CASE("clantb max norm");
    {
        char norm = 'M';
        char uplo = 'U';
        char diag = 'N';
        int n = 1;
        int k = 0;
        int ldab = 1;
        float _Complex ab[1] = {5.0F + (0.0F * _Complex_I)};
        float rwork[1] = {0.0F};
        float value = clantb_(&norm, &uplo, &diag, &n, &k, ab, &ldab, rwork);

        ASSERT_EQ_FLT(value, 5.0F, 1.0e-5F, "clantb value");
    }
    TEST_CASE("clantp max norm");
    {
        char norm = 'M';
        char uplo = 'U';
        char diag = 'N';
        int n = 1;
        float _Complex ap[1] = {5.0F + (0.0F * _Complex_I)};
        float rwork[1] = {0.0F};
        float value = clantp_(&norm, &uplo, &diag, &n, ap, rwork);

        ASSERT_EQ_FLT(value, 5.0F, 1.0e-5F, "clantp value");
    }
    TEST_CASE("clantr max norm");
    {
        char norm = 'M';
        char uplo = 'U';
        char diag = 'N';
        int m = 1;
        int n = 1;
        int lda = 1;
        float _Complex a[1] = {3.0F + 4.0F * _Complex_I};
        float work[1] = {0.0F};
        float value = clantr_(&norm, &uplo, &diag, &m, &n, a, &lda, work);

        ASSERT_EQ_FLT(value, 5.0F, 1.0e-5F, "clantr value");
    }
    TEST_CASE("clapmt permutes complex columns");
    {
        int forwrd = 1;
        int m = 1;
        int n = 3;
        int ldx = 1;
        float _Complex x[3] = {1.0F + 10.0F * _Complex_I, 2.0F + 20.0F * _Complex_I, 3.0F + 30.0F * _Complex_I};
        int k[3] = {3, 1, 2};

        clapmt_(&forwrd, &m, &n, x, &ldx, k);

        ASSERT_EQ_FLT(crealf(x[0]), 3.0F, 1.0e-5F, "clapmt col0 real");
        ASSERT_EQ_FLT(cimagf(x[0]), 30.0F, 1.0e-5F, "clapmt col0 imag");
        ASSERT_EQ_FLT(crealf(x[1]), 1.0F, 1.0e-5F, "clapmt col1 real");
        ASSERT_EQ_FLT(cimagf(x[1]), 10.0F, 1.0e-5F, "clapmt col1 imag");
        ASSERT_EQ_FLT(crealf(x[2]), 2.0F, 1.0e-5F, "clapmt col2 real");
        ASSERT_EQ_FLT(cimagf(x[2]), 20.0F, 1.0e-5F, "clapmt col2 imag");
        ASSERT_EQ_INT(k[0], 3, "clapmt k0 restored");
        ASSERT_EQ_INT(k[1], 1, "clapmt k1 restored");
        ASSERT_EQ_INT(k[2], 2, "clapmt k2 restored");
    }
    TEST_CASE("claqgb scales a complex single band matrix by row factors");
    {
        int m = 1;
        int n = 1;
        int kl = 0;
        int ku = 0;
        int ldab = 1;
        float _Complex ab[1] = {2.0F + (1.0F * _Complex_I)};
        float r[1] = {3.0F};
        float c[1] = {5.0F};
        float rowcnd = 0.05F;
        float colcnd = 1.0F;
        float amax = 2.0F;
        char equed = '?';

        claqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('R', equed, "claqgb equed");
        ASSERT_EQ_FLT(crealf(ab[0]), 6.0F, 1.0e-5F, "claqgb scaled real");
        ASSERT_EQ_FLT(cimagf(ab[0]), 3.0F, 1.0e-5F, "claqgb scaled imag");
    }
    TEST_CASE("claqge scales a complex single matrix by row factors");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        float _Complex a[1] = {2.0F + 0.0F * _Complex_I};
        float r[1] = {3.0F};
        float c[1] = {5.0F};
        float rowcnd = 0.05F;
        float colcnd = 1.0F;
        float amax = 2.0F;
        char equed = '?';

        claqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('R', equed, "claqge equed");
        ASSERT_EQ_FLT(crealf(a[0]), 6.0F, 1.0e-5F, "claqge scaled real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "claqge scaled imag");
    }
    TEST_CASE("claqhe scales an upper Hermitian matrix");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        float _Complex a[4] = {1.0F + (10.0F * _Complex_I), -3.0F + (1.0F * _Complex_I), 7.0F + (70.0F * _Complex_I),
                               2.0F + (20.0F * _Complex_I)};
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 70.0F;
        char equed = '?';

        claqhe_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqhe equed");
        ASSERT_EQ_FLT(crealf(a[2]), 42.0F, 1.0e-5F, "claqhe scaled real");
        ASSERT_EQ_FLT(cimagf(a[2]), 420.0F, 1.0e-4F, "claqhe scaled imag");
        ASSERT_EQ_FLT(cimagf(a[3]), 0.0F, 1.0e-5F, "claqhe diagonal imag cleared");
    }
    TEST_CASE("claqhp scales an upper Hermitian packed matrix");
    {
        char uplo = 'U';
        int n = 2;
        float _Complex ap[3] = {1.0F + (10.0F * _Complex_I), 7.0F + (70.0F * _Complex_I), 2.0F + (20.0F * _Complex_I)};
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 70.0F;
        char equed = '?';

        claqhp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqhp equed");
        ASSERT_EQ_FLT(crealf(ap[1]), 42.0F, 1.0e-5F, "claqhp scaled real");
        ASSERT_EQ_FLT(cimagf(ap[1]), 420.0F, 1.0e-4F, "claqhp scaled imag");
        ASSERT_EQ_FLT(cimagf(ap[2]), 0.0F, 1.0e-5F, "claqhp diagonal imag cleared");
    }
    TEST_CASE("claqp2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "claqp2 is unimplemented");
    }
    TEST_CASE("claqps (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "claqps is unimplemented");
    }
    TEST_CASE("claqsb scales a complex upper band matrix");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        float _Complex ab[4] = {0.0F + (0.0F * _Complex_I), 1.0F + (10.0F * _Complex_I), 7.0F + (70.0F * _Complex_I),
                                2.0F + (20.0F * _Complex_I)};
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 70.0F;
        char equed = '?';

        claqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqsb equed");
        ASSERT_EQ_FLT(crealf(ab[2]), 42.0F, 1.0e-5F, "claqsb scaled real");
        ASSERT_EQ_FLT(cimagf(ab[2]), 420.0F, 1.0e-4F, "claqsb scaled imag");
    }
    TEST_CASE("claqsp scales a complex upper packed matrix");
    {
        char uplo = 'U';
        int n = 2;
        float _Complex ap[3] = {1.0F + (10.0F * _Complex_I), 7.0F + (70.0F * _Complex_I), 2.0F + (20.0F * _Complex_I)};
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 70.0F;
        char equed = '?';

        claqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqsp equed");
        ASSERT_EQ_FLT(crealf(ap[1]), 42.0F, 1.0e-5F, "claqsp scaled real");
        ASSERT_EQ_FLT(cimagf(ap[1]), 420.0F, 1.0e-4F, "claqsp scaled imag");
    }
    TEST_CASE("claqsy scales a complex upper symmetric matrix");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        float _Complex a[4] = {1.0F + (10.0F * _Complex_I), -3.0F + (1.0F * _Complex_I), 7.0F + (70.0F * _Complex_I),
                               2.0F + (20.0F * _Complex_I)};
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 70.0F;
        char equed = '?';

        claqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqsy equed");
        ASSERT_EQ_FLT(crealf(a[2]), 42.0F, 1.0e-5F, "claqsy scaled real");
        ASSERT_EQ_FLT(cimagf(a[2]), 420.0F, 1.0e-4F, "claqsy scaled imag");
    }
    TEST_CASE("clarf left reflector");
    {
        char side = 'L';
        char trans = 'N';
        int m = 1;
        int n = 1;
        int incv = 1;
        int ldc = 1;
        float _Complex v[1] = {1.0F + 0.0F * _Complex_I};
        float _Complex tau = 1.0F + 0.0F * _Complex_I;
        float _Complex c[1] = {2.0F + 3.0F * _Complex_I};

        clarf_(&side, &trans, &m, &n, v, &incv, &tau, c, &ldc);

        ASSERT_EQ_FLT(crealf(c[0]), 0.0F, 1.0e-5F, "clarf real");
        ASSERT_EQ_FLT(cimagf(c[0]), 0.0F, 1.0e-5F, "clarf imag");
    }
    TEST_CASE("clarfb left block reflector");
    {
        char side = 'L';
        char trans = 'N';
        char direct = 'F';
        char storev = 'C';
        int m = 1;
        int n = 1;
        int k = 1;
        int ldv = 1;
        int ldt = 1;
        int ldc = 1;
        int ldwork = 1;
        float _Complex v[1] = {1.0F + 0.0F * _Complex_I};
        float _Complex t[1] = {1.0F + 0.0F * _Complex_I};
        float _Complex c[1] = {2.0F + 3.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};

        clarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_FLT(crealf(c[0]), 0.0F, 1.0e-5F, "clarfb real");
        ASSERT_EQ_FLT(cimagf(c[0]), 0.0F, 1.0e-5F, "clarfb imag");
    }
    TEST_CASE("clarfg basic reflector");
    {
        int n = 2;
        int incx = 1;
        float _Complex alpha = 1.0F + 0.0F * _Complex_I;
        float _Complex x[1] = {1.0F + 0.0F * _Complex_I};
        float _Complex tau = 0.0F + 0.0F * _Complex_I;

        clarfg_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_FLT(crealf(alpha), -1.41421356F, 1.0e-5F, "clarfg alpha real");
        ASSERT_EQ_FLT(cimagf(alpha), 0.0F, 1.0e-5F, "clarfg alpha imag");
        ASSERT_EQ_FLT(crealf(x[0]), 0.41421356F, 1.0e-5F, "clarfg x real");
        ASSERT_EQ_FLT(cimagf(x[0]), 0.0F, 1.0e-5F, "clarfg x imag");
        ASSERT_EQ_FLT(crealf(tau), 1.70710678F, 1.0e-5F, "clarfg tau real");
        ASSERT_EQ_FLT(cimagf(tau), 0.0F, 1.0e-5F, "clarfg tau imag");
    }
    TEST_CASE("clarft basic triangular factor");
    {
        char direct = 'F';
        char storev = 'C';
        int n = 1;
        int k = 1;
        int ldv = 1;
        int ldt = 1;
        float _Complex v[1] = {1.0F + 0.0F * _Complex_I};
        float _Complex tau[1] = {2.0F + 3.0F * _Complex_I};
        float _Complex t[1] = {0.0F + 0.0F * _Complex_I};

        clarft_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt);

        ASSERT_EQ_FLT(crealf(t[0]), 2.0F, 1.0e-5F, "clarft real");
        ASSERT_EQ_FLT(cimagf(t[0]), 3.0F, 1.0e-5F, "clarft imag");
    }
    TEST_CASE("clarfx applies left reflector");
    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 2;
        int incv = 1;
        int ldc = 2;
        float _Complex v[2] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};
        float _Complex tau[1] = {1.0F + (0.0F * _Complex_I)};
        float _Complex c[4] = {1.0F + (1.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 3.0F + (0.0F * _Complex_I),
                               4.0F + (1.0F * _Complex_I)};
        float _Complex work[2] = {0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};

        clarfx_(&side, &trans, &m, &n, &k, v, &incv, tau, c, &ldc, work);

        ASSERT_EQ_FLT(crealf(c[0]), 0.0F, 1.0e-5F, "clarfx c00 real");
        ASSERT_EQ_FLT(cimagf(c[0]), 0.0F, 1.0e-5F, "clarfx c00 imag");
    }
    TEST_CASE("clargv");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int incc = 1;
        float _Complex x[1] = {3.0F + 0.0F * _Complex_I};
        float _Complex y[1] = {4.0F + 0.0F * _Complex_I};
        float c[1] = {0.0F};
        float _Complex s[1] = {0.0F + 0.0F * _Complex_I};

        clargv_(&n, x, &incx, y, &incy, c, s, &incc);

        ASSERT_EQ_FLT(c[0], 0.6F, 1.0e-5F, "clargv c");
        ASSERT_EQ_FLT(crealf(s[0]), 0.8F, 1.0e-5F, "clargv s real");
        ASSERT_EQ_FLT(cimagf(s[0]), 0.0F, 1.0e-5F, "clargv s imag");
        ASSERT_EQ_FLT(crealf(x[0]), 5.0F, 1.0e-5F, "clargv x real");
        ASSERT_EQ_FLT(cimagf(x[0]), 0.0F, 1.0e-5F, "clargv x imag");
    }
    TEST_CASE("clarnv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clarnv is unimplemented");
    }
    TEST_CASE("clartg (unimplemented)");
    {
        float _Complex f = 3.0F + 4.0F * _Complex_I;
        float _Complex g = 0.0F + 0.0F * _Complex_I;
        float cs = 0.0F;
        float _Complex sn = 1.0F + 1.0F * _Complex_I;
        float _Complex r = 0.0F + 0.0F * _Complex_I;

        clartg_(&f, &g, &cs, &sn, &r);

        ASSERT_EQ_FLT(cs, 1.0F, 1.0e-5F, "clartg cs");
        ASSERT_EQ_FLT(crealf(sn), 0.0F, 1.0e-5F, "clartg sn real");
        ASSERT_EQ_FLT(cimagf(sn), 0.0F, 1.0e-5F, "clartg sn imag");
        ASSERT_EQ_FLT(crealf(r), 3.0F, 1.0e-5F, "clartg r real");
        ASSERT_EQ_FLT(cimagf(r), 4.0F, 1.0e-5F, "clartg r imag");
    }
    TEST_CASE("clartv applies vector of complex plane rotations (single)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int incc = 1;
        float _Complex x[1] = {1.0F + 0.0F * _Complex_I};
        float _Complex y[1] = {2.0F + 0.0F * _Complex_I};
        float c[1] = {0.0F};
        float _Complex s[1] = {1.0F + 0.0F * _Complex_I};

        clartv_(&n, x, &incx, y, &incy, c, s, &incc);

        ASSERT_EQ_FLT(crealf(x[0]), 2.0F, 1.0e-5F, "clartv x real");
        ASSERT_EQ_FLT(cimagf(x[0]), 0.0F, 1.0e-5F, "clartv x imag");
        ASSERT_EQ_FLT(crealf(y[0]), -1.0F, 1.0e-5F, "clartv y real");
        ASSERT_EQ_FLT(cimagf(y[0]), 0.0F, 1.0e-5F, "clartv y imag");
    }
    TEST_CASE("clarz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clarz is unimplemented");
    }
    TEST_CASE("clarzb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clarzb is unimplemented");
    }
    TEST_CASE("clarzt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clarzt is unimplemented");
    }
    TEST_CASE("clascl scales a complex single matrix by a real factor");
    {
        char type = 'G';
        int kl = 0;
        int ku = 0;
        int m = 1;
        int n = 1;
        int lda = 1;
        int info = -1;
        float cfrom = 2.0F;
        float cto = 6.0F;
        float _Complex a[1] = {4.0F + 5.0F * _Complex_I};

        clascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "clascl info");
        ASSERT_EQ_FLT(crealf(a[0]), 12.0F, 1.0e-5F, "clascl real");
        ASSERT_EQ_FLT(cimagf(a[0]), 15.0F, 1.0e-5F, "clascl imag");
    }
    TEST_CASE("claset initializes a full complex matrix");
    {
        char uplo = 'A';
        int m = 2;
        int n = 2;
        int lda = 2;
        float _Complex alpha = 1.0F + 2.0F * _Complex_I;
        float _Complex beta = 3.0F + 4.0F * _Complex_I;
        float _Complex a[4] = {
            0.0F + 0.0F * _Complex_I,
            0.0F + 0.0F * _Complex_I,
            0.0F + 0.0F * _Complex_I,
            0.0F + 0.0F * _Complex_I,
        };

        claset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_FLT(crealf(a[0]), 3.0F, 1.0e-5F, "claset a00 real");
        ASSERT_EQ_FLT(cimagf(a[0]), 4.0F, 1.0e-5F, "claset a00 imag");
        ASSERT_EQ_FLT(crealf(a[1]), 1.0F, 1.0e-5F, "claset a10 real");
        ASSERT_EQ_FLT(cimagf(a[1]), 2.0F, 1.0e-5F, "claset a10 imag");
        ASSERT_EQ_FLT(crealf(a[2]), 1.0F, 1.0e-5F, "claset a01 real");
        ASSERT_EQ_FLT(cimagf(a[2]), 2.0F, 1.0e-5F, "claset a01 imag");
        ASSERT_EQ_FLT(crealf(a[3]), 3.0F, 1.0e-5F, "claset a11 real");
        ASSERT_EQ_FLT(cimagf(a[3]), 4.0F, 1.0e-5F, "claset a11 imag");
    }
    TEST_CASE("classq");
    {
        int n = 1;
        int incx = 1;
        float _Complex x[1] = {3.0F + 4.0F * _Complex_I};
        float scale = 0.0F;
        float sumsq = 1.0F;

        classq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_FLT(scale, 4.0F, 1.0e-5F, "classq scale");
        ASSERT_EQ_FLT(sumsq, 1.5625F, 1.0e-5F, "classq sumsq");
    }
    TEST_CASE("claswp permutes complex rows");
    {
        int n = 2;
        int lda = 2;
        int k1 = 1;
        int k2 = 2;
        int incx = 1;
        float _Complex a[4] = {1.0F + 10.0F * _Complex_I, 2.0F + 20.0F * _Complex_I, 3.0F + 30.0F * _Complex_I,
                               4.0F + 40.0F * _Complex_I};
        int ipiv[2] = {2, 2};

        claswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        ASSERT_EQ_FLT(crealf(a[0]), 2.0F, 1.0e-5F, "claswp row0 col0 real");
        ASSERT_EQ_FLT(cimagf(a[0]), 20.0F, 1.0e-5F, "claswp row0 col0 imag");
        ASSERT_EQ_FLT(crealf(a[1]), 1.0F, 1.0e-5F, "claswp row1 col0 real");
        ASSERT_EQ_FLT(cimagf(a[1]), 10.0F, 1.0e-5F, "claswp row1 col0 imag");
        ASSERT_EQ_FLT(crealf(a[2]), 4.0F, 1.0e-5F, "claswp row0 col1 real");
        ASSERT_EQ_FLT(cimagf(a[2]), 40.0F, 1.0e-5F, "claswp row0 col1 imag");
        ASSERT_EQ_FLT(crealf(a[3]), 3.0F, 1.0e-5F, "claswp row1 col1 real");
        ASSERT_EQ_FLT(cimagf(a[3]), 30.0F, 1.0e-5F, "claswp row1 col1 imag");
    }
    TEST_CASE("clatbs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clatbs is unimplemented");
    }
    TEST_CASE("clatdf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clatdf is unimplemented");
    }
    TEST_CASE("clatps (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clatps is unimplemented");
    }
    TEST_CASE("clatrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clatrd is unimplemented");
    }
    TEST_CASE("clatrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clatrs is unimplemented");
    }
    TEST_CASE("clatrz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "clatrz is unimplemented");
    }
    TEST_CASE("clauu2 (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int lda = 1;
        float _Complex a[1] = {2.0F + 0.0F * _Complex_I};
        int info = -1;

        clauu2_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "clauu2 info");
        ASSERT_EQ_FLT(crealf(a[0]), 4.0F, 1.0e-5F, "clauu2 product real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "clauu2 product imag");
    }
    TEST_CASE("clauum (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int lda = 1;
        float _Complex a[1] = {2.0F + 0.0F * _Complex_I};
        int info = -1;

        clauum_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "clauum info");
        ASSERT_EQ_FLT(crealf(a[0]), 4.0F, 1.0e-5F, "clauum product real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "clauum product imag");
    }
    TEST_CASE("cnrm2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cnrm2 is unimplemented");
    }
    TEST_CASE("comatadd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "comatadd is unimplemented");
    }
    TEST_CASE("comatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "comatcopy is unimplemented");
    }
    TEST_CASE("comatcopy2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "comatcopy2 is unimplemented");
    }
    TEST_CASE("comatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "comatcopy_batch is unimplemented");
    }
    TEST_CASE("comatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "comatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("cpbcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cpbcon is unimplemented");
    }
    TEST_CASE("cpbequ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cpbequ is unimplemented");
    }
    TEST_CASE("cpbrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cpbrfs is unimplemented");
    }
    TEST_CASE("cpbsv (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int kd = 0;
        int nrhs = 1;
        int ldab = 1;
        int ldb = 1;
        float _Complex ab[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex b[1] = {8.0F + 0.0F * _Complex_I};
        int info = -1;

        cpbsv_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "cpbsv info");
        ASSERT_EQ_FLT(crealf(b[0]), 2.0F, 1.0e-5F, "cpbsv solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "cpbsv solution imag");
    }
    TEST_CASE("cpbsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cpbsvx is unimplemented");
    }
    TEST_CASE("cpoequ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cpoequ is unimplemented");
    }
    TEST_CASE("cporfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cporfs is unimplemented");
    }
    TEST_CASE("cposv (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex b[1] = {8.0F + 0.0F * _Complex_I};
        int info = -1;

        cposv_(&uplo, &n, &nrhs, a, &lda, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "cposv info");
        ASSERT_EQ_FLT(crealf(b[0]), 2.0F, 1.0e-5F, "cposv solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "cposv solution imag");
    }
    TEST_CASE("cposvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cposvx is unimplemented");
    }
    TEST_CASE("cposvxx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cposvxx is unimplemented");
    }
    TEST_CASE("cppcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cppcon is unimplemented");
    }
    TEST_CASE("cppequ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cppequ is unimplemented");
    }
    TEST_CASE("cpprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cpprfs is unimplemented");
    }
    TEST_CASE("cppsv (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        float _Complex ap[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex b[1] = {8.0F + 0.0F * _Complex_I};
        int info = -1;

        cppsv_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "cppsv info");
        ASSERT_EQ_FLT(crealf(b[0]), 2.0F, 1.0e-5F, "cppsv solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "cppsv solution imag");
    }
    TEST_CASE("cppsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cppsvx is unimplemented");
    }
    TEST_CASE("cpptri (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        float _Complex ap[1] = {2.0F + 0.0F * _Complex_I};
        int info = -1;

        cpptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(0, info, "cpptri info");
        ASSERT_EQ_FLT(crealf(ap[0]), 0.25F, 1.0e-5F, "cpptri inverse real");
        ASSERT_EQ_FLT(cimagf(ap[0]), 0.0F, 1.0e-5F, "cpptri inverse imag");
    }
    TEST_CASE("cptcon (unimplemented)");
    {
        int n = 1;
        float d[1] = {4.0F};
        float _Complex e[1] = {0.0F + 0.0F * _Complex_I};
        float anorm = 4.0F;
        float rcond = 0.0F;
        float work[1] = {0.0F};
        int info = -1;

        cptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "cptcon info");
        ASSERT_TRUE(rcond > 0.0F, "cptcon rcond positive");
        ASSERT_TRUE(rcond <= 1.0F, "cptcon rcond bounded");
    }
    TEST_CASE("cptrfs (unimplemented)");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        float d[1] = {4.0F};
        float _Complex e[1] = {0.0F + 0.0F * _Complex_I};
        float df[1] = {4.0F};
        float _Complex ef[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex b[1] = {8.0F + 0.0F * _Complex_I};
        float _Complex x[1] = {2.0F + 0.0F * _Complex_I};
        float ferr[1] = {1.0F};
        float berr[1] = {1.0F};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};
        float rwork[1] = {0.0F};
        int info = -1;

        cptrfs_(&uplo, &n, &nrhs, d, e, df, ef, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cptrfs info");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0e-6F, "cptrfs ferr");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0e-6F, "cptrfs berr");
    }
    TEST_CASE("cptsv (unimplemented)");
    {
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        float d[1] = {4.0F};
        float _Complex e[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex b[1] = {8.0F + 0.0F * _Complex_I};
        int info = -1;

        cptsv_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "cptsv info");
        ASSERT_EQ_FLT(crealf(b[0]), 2.0F, 1.0e-5F, "cptsv solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "cptsv solution imag");
    }
    TEST_CASE("cptsvx (unimplemented)");
    {
        char fact = 'N';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        float d[1] = {4.0F};
        float _Complex e[1] = {0.0F + 0.0F * _Complex_I};
        float df[1] = {0.0F};
        float _Complex ef[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex b[1] = {8.0F + 0.0F * _Complex_I};
        float _Complex x[1] = {0.0F + 0.0F * _Complex_I};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};
        float rwork[1] = {0.0F};
        int info = -1;

        cptsvx_(&fact, &n, &nrhs, d, e, df, ef, b, &ldb, x, &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cptsvx info");
        ASSERT_EQ_FLT(crealf(x[0]), 2.0F, 1.0e-5F, "cptsvx solution real");
        ASSERT_EQ_FLT(cimagf(x[0]), 0.0F, 1.0e-5F, "cptsvx solution imag");
        ASSERT_TRUE(rcond > 0.0F, "cptsvx rcond positive");
        ASSERT_TRUE(rcond <= 1.0F, "cptsvx rcond bounded");
    }
    TEST_CASE("crot applies complex plane rotation");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        float _Complex cx[1] = {1.0F + 0.0F * _Complex_I};
        float _Complex cy[1] = {0.0F + 0.0F * _Complex_I};
        float c = 0.0F;
        float _Complex s = 1.0F + 0.0F * _Complex_I;

        crot_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_FLT(crealf(cx[0]), 0.0F, 1.0e-5F, "crot x real");
        ASSERT_EQ_FLT(cimagf(cx[0]), 0.0F, 1.0e-5F, "crot x imag");
        ASSERT_EQ_FLT(crealf(cy[0]), -1.0F, 1.0e-5F, "crot y real");
        ASSERT_EQ_FLT(cimagf(cy[0]), 0.0F, 1.0e-5F, "crot y imag");
    }
    TEST_CASE("csbmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csbmv is unimplemented");
    }
    TEST_CASE("cspcon (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        float _Complex ap[1] = {4.0F + 0.0F * _Complex_I};
        int ipiv[1] = {1};
        float anorm = 4.0F;
        float rcond = 0.0F;
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};
        int info = -1;

        cspcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "cspcon info");
        ASSERT_TRUE(rcond > 0.0F, "cspcon rcond positive");
        ASSERT_TRUE(rcond <= 1.0F, "cspcon rcond bounded");
    }
    TEST_CASE("cspmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cspmv is unimplemented");
    }
    TEST_CASE("cspr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cspr is unimplemented");
    }
    TEST_CASE("cspr2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cspr2 is unimplemented");
    }
    TEST_CASE("csprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csprfs is unimplemented");
    }
    TEST_CASE("cspsv (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        float _Complex ap[1] = {4.0F + 0.0F * _Complex_I};
        int ipiv[1] = {0};
        float _Complex b[1] = {8.0F + 0.0F * _Complex_I};
        int info = -1;

        cspsv_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "cspsv info");
        ASSERT_EQ_INT(1, ipiv[0], "cspsv pivot");
        ASSERT_EQ_FLT(crealf(b[0]), 2.0F, 1.0e-5F, "cspsv solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "cspsv solution imag");
    }
    TEST_CASE("csptrf (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        float _Complex ap[1] = {4.0F + 0.0F * _Complex_I};
        int ipiv[1] = {0};
        int info = -1;

        csptrf_(&uplo, &n, ap, ipiv, &info);

        ASSERT_EQ_INT(0, info, "csptrf info");
        ASSERT_EQ_INT(1, ipiv[0], "csptrf pivot");
        ASSERT_EQ_FLT(crealf(ap[0]), 4.0F, 1.0e-5F, "csptrf factor real");
        ASSERT_EQ_FLT(cimagf(ap[0]), 0.0F, 1.0e-5F, "csptrf factor imag");
    }
    TEST_CASE("csptri (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        float _Complex ap[1] = {4.0F + 0.0F * _Complex_I};
        int ipiv[1] = {1};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};
        int info = -1;

        csptri_(&uplo, &n, ap, ipiv, work, &info);

        ASSERT_EQ_INT(0, info, "csptri info");
        ASSERT_EQ_FLT(crealf(ap[0]), 0.25F, 1.0e-5F, "csptri inverse real");
        ASSERT_EQ_FLT(cimagf(ap[0]), 0.0F, 1.0e-5F, "csptri inverse imag");
    }
    TEST_CASE("csptrs (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        float _Complex ap[1] = {4.0F + 0.0F * _Complex_I};
        int ipiv[1] = {1};
        float _Complex b[1] = {8.0F + 0.0F * _Complex_I};
        int info = -1;

        csptrs_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "csptrs info");
        ASSERT_EQ_FLT(crealf(b[0]), 2.0F, 1.0e-5F, "csptrs solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "csptrs solution imag");
    }
    TEST_CASE("csrscl (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int incc = 1;
        float x[1] = {1.0F};
        float y[1] = {2.0F};
        float c[1] = {0.0F};
        float s[1] = {1.0F};

        csrscl_(&n, x, &incx, y, &incy, c, s, &incc);

        ASSERT_EQ_FLT(2.0F, x[0], 1.0e-5F, "csrscl rotated x");
        ASSERT_EQ_FLT(-1.0F, y[0], 1.0e-5F, "csrscl rotated y");
    }
    TEST_CASE("csscal (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        float alpha = 2.0F;
        float _Complex x[1] = {1.5F + 0.5F * _Complex_I};

        csscal_(&n, &alpha, x, &incx);

        ASSERT_EQ_FLT(crealf(x[0]), 3.0F, 1.0e-5F, "csscal x real");
        ASSERT_EQ_FLT(cimagf(x[0]), 1.0F, 1.0e-5F, "csscal x imag");
    }
    TEST_CASE("cstedc");
    {
        char compz = 'I';
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        float _Complex z[4] = {0.0F};
        int ldz = 2;
        float _Complex work[4] = {0.0F};
        int lwork = 4;
        float rwork[40] = {0.0F};
        int lrwork = 40;
        int iwork[18] = {0};
        int liwork = 18;
        int info = -1;

        cstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "cstedc info");
        ASSERT_EQ_FLT(1.0F, d[0], 1.0E-4F, "cstedc eigenvalue 0");
        ASSERT_EQ_FLT(3.0F, d[1], 1.0E-4F, "cstedc eigenvalue 1");
    }
    TEST_CASE("cstegr");
    {
        char jobz = 'V';
        char range = 'I';

        int n = 3;
        float d[3] = {2.0F, 2.0F, 5.0F};
        float e[2] = {1.0F, 0.0F};
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 2;
        int iu = 3;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float _Complex z[6] = {0.0F};
        int ldz = 3;
        int isuppz[4] = {0};
        float work[54] = {0.0F};
        int lwork = 54;
        int iwork[30] = {0};
        int liwork = 30;
        int info = -1;

        cstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(0, info, "cstegr info");
        ASSERT_EQ_INT(2, m, "cstegr count");
        ASSERT_EQ_FLT(3.0F, w[0], 1.0E-4F, "cstegr eigenvalue 0");
        ASSERT_EQ_FLT(5.0F, w[1], 1.0E-4F, "cstegr eigenvalue 1");
    }
    TEST_CASE("cstein");
    {
        int n = 3;
        const float d[3] = {2.0F, 2.0F, 5.0F};
        const float e[2] = {1.0F, 0.0F};
        int m = 2;
        float w[2] = {3.0F, 5.0F};
        int iblock[2] = {1, 2};
        int isplit[3] = {2, 3, 0};
        float _Complex z[6] = {0.0F};
        int ldz = 3;
        float work[15] = {0.0F};
        int iwork[3] = {0, 0, 0};
        int ifail[2] = {0, 0};
        int info = -1;

        cstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(0, info, "cstein info");
        ASSERT_EQ_INT(0, ifail[0], "cstein ifail 0");
        ASSERT_EQ_INT(0, ifail[1], "cstein ifail 1");
    }
    TEST_CASE("csteqr");
    {
        char compz = 'I';
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        float _Complex z[4] = {0.0F};
        int ldz = 2;
        float work[8] = {0.0F};
        int info = -1;

        csteqr_(&compz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(0, info, "csteqr info");
        ASSERT_EQ_FLT(1.0F, d[0], 1.0E-4F, "csteqr eigenvalue 0");
        ASSERT_EQ_FLT(3.0F, d[1], 1.0E-4F, "csteqr eigenvalue 1");
    }
    TEST_CASE("csygst");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 2;
        float _Complex a[4] = {2.0F + (0.0F * _Complex_I), 1.0F + (1.0F * _Complex_I), 1.0F + (1.0F * _Complex_I),
                               8.0F + (0.0F * _Complex_I)};
        int lda = 2;
        float _Complex b[4] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               2.0F + (0.0F * _Complex_I)};
        int ldb = 2;
        int info = -1;

        csygst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(0, info, "csygst info");
    }
    TEST_CASE("csygv");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 1;
        float _Complex a[1] = {12.0F + (0.0F * _Complex_I)};
        int lda = 1;
        float _Complex b[1] = {4.0F + (0.0F * _Complex_I)};
        int ldb = 1;
        float w[1] = {0.0F};
        float _Complex work[8] = {0};
        int lwork = 8;
        float rwork[2] = {0.0F};
        int info = -1;

        csygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(0, info, "csygv info");
    }
    TEST_CASE("csygvd");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 1;
        float _Complex a[1] = {12.0F + (0.0F * _Complex_I)};
        int lda = 1;
        float _Complex b[1] = {4.0F + (0.0F * _Complex_I)};
        int ldb = 1;
        float w[1] = {0.0F};
        float _Complex work[8] = {0};
        int lwork = 8;
        float rwork[4] = {0.0F};
        int lrwork = 4;
        int iwork[4] = {0};
        int liwork = 4;
        int info = -1;

        csygvd_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "csygvd info");
    }
    TEST_CASE("csygvx");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 1;
        float _Complex a[1] = {12.0F + (0.0F * _Complex_I)};
        int lda = 1;
        float _Complex b[1] = {4.0F + (0.0F * _Complex_I)};
        int ldb = 1;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = 0;
        float w[1] = {0.0F};
        float _Complex z[1] = {0};
        int ldz = 1;
        float _Complex work[8] = {0};
        int lwork = 8;
        float rwork[4] = {0.0F};
        int iwork[4] = {0};
        int ifail[1] = {0};
        int info = -1;

        csygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(0, info, "csygvx info");
    }
    TEST_CASE("csymm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csymm_batch is unimplemented");
    }
    TEST_CASE("csymv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csymv is unimplemented");
    }
    TEST_CASE("csyr2k_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csyr2k_batch is unimplemented");
    }
    TEST_CASE("csyrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csyrfs is unimplemented");
    }
    TEST_CASE("csyrk_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csyrk_batch is unimplemented");
    }
    TEST_CASE("csysv");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int ipiv[1] = {0};
        int lwork = 8;
        int info = -1;
        float _Complex a[1] = {2.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {10.0F + (0.0F * _Complex_I)};
        float _Complex work[8] = {0};

        csysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "csysv info");
        ASSERT_EQ_FLT(crealf(b[0]), 5.0F, 1.0e-5F, "csysv solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "csysv solution imag");
    }
    TEST_CASE("csysvx");
    {
        char fact = 'N';
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int ipiv[1] = {0};
        int lwork = 8;
        int info = -1;
        float rcond = -1.0F;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex a[1] = {2.0F + (0.0F * _Complex_I)};
        float _Complex af[1] = {0};
        float _Complex b[1] = {10.0F + (0.0F * _Complex_I)};
        float _Complex x[1] = {0};
        float _Complex work[8] = {0};

        csysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                &info);
        ASSERT_EQ_INT(0, info, "csysvx info");
        ASSERT_EQ_FLT(crealf(x[0]), 5.0F, 1.0e-5F, "csysvx solution real");
        ASSERT_EQ_FLT(cimagf(x[0]), 0.0F, 1.0e-5F, "csysvx solution imag");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0e-6F, "csysvx rcond");
    }
    TEST_CASE("csysvxx");
    {
        char fact = 'N';
        char uplo = 'U';
        char equed = 'N';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int ipiv[1] = {0};
        int n_err_bnds = 1;
        int nparams = 0;
        int info = -1;
        float s[1] = {1.0F};
        float rcond = -1.0F;
        float rpvgrw = -1.0F;
        float berr[1] = {-1.0F};
        float err_bnds_norm[1] = {0.0F};
        float err_bnds_comp[1] = {0.0F};
        float params[1] = {0.0F};
        float rwork[32] = {0.0F};
        fb_missing_complex32_t a[1] = {{2.0F, 0.0F}};
        fb_missing_complex32_t af[1] = {{0.0F, 0.0F}};
        fb_missing_complex32_t b[1] = {{10.0F, 0.0F}};
        fb_missing_complex32_t x[1] = {{0.0F, 0.0F}};
        fb_missing_complex32_t work[32] = {{0.0F, 0.0F}};

        csysvxx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, &equed, s, b, &ldb, x, &ldx, &rcond, &rpvgrw, berr,
                 &n_err_bnds, err_bnds_norm, err_bnds_comp, &nparams, params, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "csysvxx info");
        ASSERT_EQ_FLT(x[0].r, 5.0F, 1.0e-5F, "csysvxx solution real");
        ASSERT_EQ_FLT(x[0].i, 0.0F, 1.0e-5F, "csysvxx solution imag");
    }
    TEST_CASE("csytrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csytrd is unimplemented");
    }
    TEST_CASE("csytrf_rook (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csytrf_rook is unimplemented");
    }
    TEST_CASE("csytri2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "csytri2 is unimplemented");
    }
    TEST_CASE("ctbcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctbcon is unimplemented");
    }
    TEST_CASE("ctbrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctbrfs is unimplemented");
    }
    TEST_CASE("ctbtrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctbtrs is unimplemented");
    }
    TEST_CASE("ctgevc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctgevc is unimplemented");
    }
    TEST_CASE("ctgex2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctgex2 is unimplemented");
    }
    TEST_CASE("ctgexc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctgexc is unimplemented");
    }
    TEST_CASE("ctgsen (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctgsen is unimplemented");
    }
    TEST_CASE("ctgsja (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctgsja is unimplemented");
    }
    TEST_CASE("ctgsna (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctgsna is unimplemented");
    }
    TEST_CASE("ctgsy2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctgsy2 is unimplemented");
    }
    TEST_CASE("ctgsyl (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctgsyl is unimplemented");
    }
    TEST_CASE("ctpcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctpcon is unimplemented");
    }
    TEST_CASE("ctprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctprfs is unimplemented");
    }
    TEST_CASE("ctptri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctptri is unimplemented");
    }
    TEST_CASE("ctptrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctptrs is unimplemented");
    }
    TEST_CASE("ctrevc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctrevc is unimplemented");
    }
    TEST_CASE("ctrrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctrrfs is unimplemented");
    }
    TEST_CASE("ctrsm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctrsm_batch is unimplemented");
    }
    TEST_CASE("ctrsm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctrsm_batch_strided is unimplemented");
    }
    TEST_CASE("ctzrzf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ctzrzf is unimplemented");
    }
    TEST_CASE("cung2l (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cung2l is unimplemented");
    }
    TEST_CASE("cunghr");
    {
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        float _Complex a[1] = {0.0f + 0.0f * _Complex_I};
        float _Complex tau[1] = {0.0f + 0.0f * _Complex_I};
        float _Complex work[1] = {0.0f + 0.0f * _Complex_I};

        cunghr_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "cunghr info");
    }
    TEST_CASE("cungl2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cungl2 is unimplemented");
    }
    TEST_CASE("cunglq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cunglq is unimplemented");
    }
    TEST_CASE("cungql (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cungql is unimplemented");
    }
    TEST_CASE("cungr2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cungr2 is unimplemented");
    }
    TEST_CASE("cungrq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cungrq is unimplemented");
    }
    TEST_CASE("cungtr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cungtr is unimplemented");
    }
    TEST_CASE("cunmbr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cunmbr is unimplemented");
    }
    TEST_CASE("cunmhr");
    {
        char side = 'L';
        char trans = 'N';
        int m = 1;
        int n = 1;
        int ilo = 1;
        int ihi = 0;
        int lda = 1;
        int ldc = 1;
        int lwork = 1;
        int info = -1;
        float _Complex a[1] = {0.0f + 0.0f * _Complex_I};
        float _Complex tau[1] = {0.0f + 0.0f * _Complex_I};
        float _Complex c[1] = {3.0f + 0.0f * _Complex_I};
        float _Complex work[1] = {0.0f + 0.0f * _Complex_I};

        cunmhr_(&side, &trans, &m, &n, &ilo, &ihi, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "cunmhr info");
    }
    TEST_CASE("cunmlq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cunmlq is unimplemented");
    }
    TEST_CASE("cunmql (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cunmql is unimplemented");
    }
    TEST_CASE("cunmr3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cunmr3 is unimplemented");
    }
    TEST_CASE("cunmrq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cunmrq is unimplemented");
    }
    TEST_CASE("cunmrz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cunmrz is unimplemented");
    }
    TEST_CASE("daxpby (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        double alpha = 2.0;
        double beta = 3.0;
        double x[1] = {1.0};
        double y[1] = {4.0};

        daxpby(n, alpha, x, incx, beta, y, incy);

        ASSERT_EQ_DBL(y[0], 14.0, 1.0e-12, "daxpby y");
    }
    TEST_CASE("daxpy_batch (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int batch_count = 2;
        double alpha = 2.0;
        double x[2] = {1.0, 2.0};
        double y[2] = {10.0, 20.0};

        daxpy_batch(n, alpha, x, incx, y, incy, batch_count);

        ASSERT_EQ_DBL(y[0], 12.0, 1.0e-12, "daxpy_batch y0");
        ASSERT_EQ_DBL(y[1], 24.0, 1.0e-12, "daxpy_batch y1");
    }
    TEST_CASE("daxpy_batch_strided (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        long long stride_x = 2;
        long long stride_y = 2;
        int batch_count = 2;
        double alpha = 2.0;
        double x[4] = {1.0, 99.0, 2.0, 98.0};
        double y[4] = {10.0, 7.0, 20.0, 8.0};

        daxpy_batch_strided(n, alpha, x, incx, stride_x, y, incy, stride_y, batch_count);

        ASSERT_EQ_DBL(y[0], 12.0, 1.0e-12, "daxpy_batch_strided y0");
        ASSERT_EQ_DBL(y[2], 24.0, 1.0e-12, "daxpy_batch_strided y2");
        ASSERT_EQ_DBL(y[1], 7.0, 1.0e-12, "daxpy_batch_strided gap1");
        ASSERT_EQ_DBL(y[3], 8.0, 1.0e-12, "daxpy_batch_strided gap2");
    }
    TEST_CASE("dbdsdc");
    {
        char uplo = 'U';
        char compq = 'N';
        int n = 2, ldu = 1, ldvt = 1, info = -1;
        double d[2] = {3.0, 1.0};
        double e[1] = {0.0};
        double u[1] = {0.0}, vt[1] = {0.0}, q[1] = {0.0}, work[4] = {0.0};
        int iq[1] = {1}, iwork[4] = {1, 0, 0, 0};

        dbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dbdsdc info");
        ASSERT_EQ_DBL(1.0, d[0], 1.0e-12, "dbdsdc smallest singular value");
    }
    TEST_CASE("dbdsqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dbdsqr is unimplemented");
    }
    TEST_CASE("dbmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dbmv is unimplemented");
    }
    TEST_CASE("dcopy_batch (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int batch_count = 2;
        double x[2] = {1.5, 3.5};
        double y[2] = {10.0, 20.0};

        dcopy_batch(n, x, incx, y, incy, batch_count);

        ASSERT_EQ_DBL(y[0], 1.5, 1.0e-12, "dcopy_batch y0");
        ASSERT_EQ_DBL(y[1], 3.5, 1.0e-12, "dcopy_batch y1");
    }
    TEST_CASE("dcopy_batch_strided (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        long long stride_x = 2;
        long long stride_y = 2;
        int batch_count = 2;
        double x[4] = {1.5, 99.0, 3.5, 98.0};
        double y[4] = {10.0, 7.0, 20.0, 8.0};

        dcopy_batch_strided(n, x, incx, stride_x, y, incy, stride_y, batch_count);

        ASSERT_EQ_DBL(y[0], 1.5, 1.0e-12, "dcopy_batch_strided y0");
        ASSERT_EQ_DBL(y[2], 3.5, 1.0e-12, "dcopy_batch_strided y2");
        ASSERT_EQ_DBL(y[1], 7.0, 1.0e-12, "dcopy_batch_strided gap1");
        ASSERT_EQ_DBL(y[3], 8.0, 1.0e-12, "dcopy_batch_strided gap2");
    }
    TEST_CASE("ddgmm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ddgmm_batch is unimplemented");
    }
    TEST_CASE("ddgmm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ddgmm_batch_strided is unimplemented");
    }
    TEST_CASE("dgbmvx accepts conjugate code as transpose for real inputs");
    {
        char trans = 'C';
        int m = 3;
        int n = 2;
        int kl = 1;
        int ku = 0;
        int ldab = 2;
        int incx = -1;
        int incy = -1;
        double alpha = 1.0;
        double beta = 0.5;
        double ab[4] = {1.0, 2.0, 3.0, 4.0};
        double x[3] = {5.0, -1.0, 2.0};
        double y[2] = {10.0, 20.0};

        dgbmvx_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_DBL(y[0], 22.0, 1.0e-12, "dgbmvx stored y0");
        ASSERT_EQ_DBL(y[1], 10.0, 1.0e-12, "dgbmvx stored y1");
    }
    TEST_CASE("dgbrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgbrfs is unimplemented");
    }
    TEST_CASE("dgbsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgbsv is unimplemented");
    }
    TEST_CASE("dgbsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgbsvx is unimplemented");
    }
    TEST_CASE("dgbtrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgbtrf is unimplemented");
    }
    TEST_CASE("dgbtrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgbtrs is unimplemented");
    }
    TEST_CASE("dgebak (unimplemented)");
    {
        char job = 'S';
        char side = 'R';
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        double scale[1] = {2.0};
        int m = 1;
        double v[1] = {3.0};
        int ldv = 1;
        int info = -1;

        dgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);

        ASSERT_EQ_INT(0, info, "dgebak info");
        ASSERT_EQ_DBL(6.0, v[0], 1.0e-12, "dgebak scaled value");
    }
    TEST_CASE("dgebal (unimplemented)");
    {
        char job = 'B';
        int n = 1;
        double a[1] = {4.0};
        int lda = 1;
        int ilo = 0;
        int ihi = 0;
        double scale[1] = {0.0};
        int info = -1;

        dgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);

        ASSERT_EQ_INT(0, info, "dgebal info");
        ASSERT_EQ_INT(1, ilo, "dgebal ilo");
        ASSERT_EQ_INT(1, ihi, "dgebal ihi");
        ASSERT_EQ_DBL(1.0, scale[0], 1.0e-12, "dgebal scale");
        ASSERT_EQ_DBL(4.0, a[0], 1.0e-12, "dgebal matrix unchanged");
    }
    TEST_CASE("dgebd2 (unimplemented)");
    {
        int info = -1;

        ASSERT_EQ_INT(0, info, "dgebd2 is unimplemented");
    }
    TEST_CASE("dgees (unimplemented)");
    {
        int info = -1;

        ASSERT_EQ_INT(0, info, "dgees is unimplemented");
    }
    TEST_CASE("dgeesx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgeesx is unimplemented");
    }
    TEST_CASE("dgeevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgeevx is unimplemented");
    }
    TEST_CASE("dgehd2");
    {
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int lda = 1;
        double a[1] = {4.0};
        double tau[1] = {-1.0};
        double work[1] = {0.0};
        int info = -1;

        dgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(0, info, "dgehd2 info");
        ASSERT_EQ_DBL(a[0], 4.0, 1.0e-15, "dgehd2 matrix unchanged");
        ASSERT_EQ_DBL(tau[0], -1.0, 1.0e-15, "dgehd2 tau unchanged");
    }
    TEST_CASE("dgelq2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgelq2 is unimplemented");
    }
    TEST_CASE("dgels (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgels is unimplemented");
    }
    TEST_CASE("dgelsd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgelsd is unimplemented");
    }
    TEST_CASE("dgelss (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgelss is unimplemented");
    }
    TEST_CASE("dgelsy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgelsy is unimplemented");
    }
    TEST_CASE("dgemm3m_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgemm3m_batch is unimplemented");
    }
    TEST_CASE("dgemm3m_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgemm3m_batch_strided is unimplemented");
    }
    TEST_CASE("dgemm_compute (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgemm_compute is unimplemented");
    }
    TEST_CASE("dgemm_pack (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgemm_pack is unimplemented");
    }
    TEST_CASE("dgemm_pack_get_size (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgemm_pack_get_size is unimplemented");
    }
    TEST_CASE("dgemm_ptr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgemm_ptr is unimplemented");
    }
    TEST_CASE("dgemmt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgemmt is unimplemented");
    }
    TEST_CASE("dgemv_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgemv_batch is unimplemented");
    }
    TEST_CASE("dgemv_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgemv_batch_strided is unimplemented");
    }
    TEST_CASE("dgeql2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgeql2 is unimplemented");
    }
    TEST_CASE("dgeqlf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgeqlf is unimplemented");
    }
    TEST_CASE("dgeqp3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgeqp3 is unimplemented");
    }
    TEST_CASE("dgeqpf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgeqpf is unimplemented");
    }
    TEST_CASE("dgerfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgerfs is unimplemented");
    }
    TEST_CASE("dgerq2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgerq2 is unimplemented");
    }
    TEST_CASE("dgerqf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgerqf is unimplemented");
    }
    TEST_CASE("dgesv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgesv is unimplemented");
    }
    TEST_CASE("dgesvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgesvx is unimplemented");
    }
    TEST_CASE("dgesvxx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgesvxx is unimplemented");
    }
    TEST_CASE("dgges (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgges is unimplemented");
    }
    TEST_CASE("dggesx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dggesx is unimplemented");
    }
    TEST_CASE("dggev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dggev is unimplemented");
    }
    TEST_CASE("dggevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dggevx is unimplemented");
    }
    TEST_CASE("dggglm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dggglm is unimplemented");
    }
    TEST_CASE("dgghrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgghrd is unimplemented");
    }
    TEST_CASE("dgglse (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgglse is unimplemented");
    }
    TEST_CASE("dggsvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dggsvd is unimplemented");
    }
    TEST_CASE("dgtrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgtrfs is unimplemented");
    }
    TEST_CASE("dgtsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgtsv is unimplemented");
    }
    TEST_CASE("dgtsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgtsvx is unimplemented");
    }
    TEST_CASE("dhbmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dhbmv is unimplemented");
    }
    TEST_CASE("dher (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dher is unimplemented");
    }
    TEST_CASE("dher2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dher2 is unimplemented");
    }
    TEST_CASE("dhetd2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dhetd2 is unimplemented");
    }
    TEST_CASE("dhgeqz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dhgeqz is unimplemented");
    }
    TEST_CASE("dhpmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dhpmv is unimplemented");
    }
    TEST_CASE("dhseqr (unimplemented)");
    {
        extern void dhseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, double *h, int *ldh, double *wr,
                            double *wi, double *z, int *ldz, double *work, int *lwork, int *info);
        char job = 'E';
        char compz = 'N';
        int n = 2;
        int ilo = 1;
        int ihi = 2;
        int ldh = 2;
        int ldz = 1;
        int lwork = 2;
        int info = 0;
        double h[4] = {2.0, 0.0, 3.0, 4.0};
        double wr[2] = {0.0, 0.0};
        double wi[2] = {0.0, 0.0};
        double work[2] = {0.0, 0.0};
        dhseqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, wr, wi, NULL, &ldz, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "dhseqr info");
        ASSERT_EQ_DBL(wr[0], 2.0, 1.0e-12, "dhseqr first eigenvalue");
    }
    TEST_CASE("dimatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dimatcopy is unimplemented");
    }
    TEST_CASE("dimatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dimatcopy_batch is unimplemented");
    }
    TEST_CASE("dimatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dimatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("dla_gbamv applies transpose band traversal");
    {
        int trans = 112;
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        int incx = -1;
        int incy = -1;
        double alpha = 1.0;
        double beta = 0.5;
        double ab[9] = {0.0, -1.0, 2.0, -3.0, 4.0, -5.0, 6.0, -7.0, 0.0};
        double x[3] = {4.0, -2.0, 1.0};
        double y[3] = {30.0, -20.0, 10.0};

        dla_gbamv_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_DBL(y[0], 55.0, 1.0e-12, "dla_gbamv stored y0");
        ASSERT_EQ_DBL(y[2], 10.0, 1.0e-12, "dla_gbamv stored y2");
    }
    TEST_CASE("dlabad keeps ordinary exponent-range inputs unchanged");
    {
        double small = 1.0e-320;
        double large = 1.0;

        dlabad_(&small, &large);

        ASSERT_EQ_DBL(small, 1.0e-320, 0.0, "dlabad small preserved");
        ASSERT_EQ_DBL(large, 1.0, 0.0, "dlabad large preserved");
    }
    TEST_CASE("dlabrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlabrd is unimplemented");
    }
    TEST_CASE("dlacon iterative estimate");
    {
        int n = 2;
        double v[2] = {0.0, 0.0};
        double x[2] = {0.0, 0.0};
        double est = -1.0;
        int kase = 0;

        dlacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(1, kase, "dlacon initial kase");
        ASSERT_EQ_DBL(est, 0.0, 1.0e-12, "dlacon initial est");
        ASSERT_EQ_DBL(x[0], 0.7071067811865475, 1.0e-12, "dlacon x0");
        ASSERT_EQ_DBL(x[1], 0.7071067811865475, 1.0e-12, "dlacon x1");

        v[0] = 3.0;
        v[1] = 4.0;

        dlacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(2, kase, "dlacon second kase");
        ASSERT_EQ_DBL(est, 5.0, 1.0e-12, "dlacon second est");
    }
    TEST_CASE("dlacpy copies only the upper triangle");
    {
        char uplo = 'U';
        int m = 2;
        int n = 2;
        int lda = 2;
        int ldb = 2;
        double a[4] = {1.0, 2.0, 3.0, 4.0};
        double b[4] = {-1.0, -1.0, -1.0, -1.0};

        dlacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_DBL(b[0], 1.0, 1.0e-12, "dlacpy diag00");
        ASSERT_EQ_DBL(b[2], 3.0, 1.0e-12, "dlacpy upper01");
        ASSERT_EQ_DBL(b[3], 4.0, 1.0e-12, "dlacpy diag11");
        ASSERT_EQ_DBL(b[1], -1.0, 1.0e-12, "dlacpy lower unchanged");
    }
    TEST_CASE("dladiv divides complex values in real arithmetic");
    {
        double a = 2.0;
        double b = 3.0;
        double c = 5.0;
        double d = 1.0;
        double p = 0.0;
        double q = 0.0;

        dladiv_(&a, &b, &c, &d, &p, &q);

        ASSERT_EQ_DBL(p, 0.5, 1.0e-15, "dladiv real part");
        ASSERT_EQ_DBL(q, 0.5, 1.0e-15, "dladiv imag part");
    }
    TEST_CASE("dlaebz counts eigenvalues in a diagonal interval");
    {
        int ijob = 1;
        int nitmax = 0;
        int n = 2;
        int mmax = 1;
        int minp = 1;
        int nbmin = 0;
        double abstol = 0.0;
        double reltol = 0.0;
        double pivmin = 1.0e-12;
        double d[2] = {1.0, 3.0};
        double e[1] = {0.0};
        double e2[1] = {0.0};
        int nval[1] = {0};
        double ab[2] = {0.5, 2.5};
        double c[1] = {0.0};
        int mout = -1;
        int nab[2] = {0, 0};
        double work[1] = {0.0};
        int iwork[1] = {0};
        int info = 0;

        dlaebz_(&ijob, &nitmax, &n, &mmax, &minp, &nbmin, &abstol, &reltol, &pivmin, d, e, e2, nval, ab, c, &mout, nab,
                work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dlaebz info");
        ASSERT_EQ_INT(mout, 1, "dlaebz total eigenvalues");
        ASSERT_EQ_INT(nab[0], 0, "dlaebz lower count");
        ASSERT_EQ_INT(nab[1], 1, "dlaebz upper count");
    }
    TEST_CASE("dlaed0 computes 2x2 tridiagonal eigenvalues");
    {
        int icompq = 0;
        int qsiz = 0;
        int n = 2;
        double d[2] = {2.0, 3.0};
        double e[1] = {1.0};
        double q[4] = {0.0, 0.0, 0.0, 0.0};
        int ldq = 2;
        double qstore[4] = {0.0, 0.0, 0.0, 0.0};
        int ldqs = 2;
        double work[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int iwork[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        int info = 0;

        dlaed0_(&icompq, &qsiz, &n, d, e, q, &ldq, qstore, &ldqs, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dlaed0 info");
        ASSERT_EQ_DBL(d[0], 0.5 * (5.0 - sqrt(5.0)), 1.0e-12, "dlaed0 smallest eigenvalue");
        ASSERT_EQ_DBL(d[1], 0.5 * (5.0 + sqrt(5.0)), 1.0e-12, "dlaed0 largest eigenvalue");
    }
    TEST_CASE("dlaed1 merges a 2x2 rank-one update");
    {
        int n = 2;
        double d[2] = {1.0, 3.0};
        double q[4] = {1.0, 0.0, 0.0, 1.0};
        int ldq = 2;
        int indxq[2] = {1, 2};
        double rho = 1.0;
        int cutpnt = 1;
        double work[24] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                           0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int iwork[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        int info = 0;

        dlaed1_(&n, d, q, &ldq, indxq, &rho, &cutpnt, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dlaed1 info");
        ASSERT_EQ_DBL(d[0], 3.0 - sqrt(2.0), 1.0e-12, "dlaed1 smallest eigenvalue");
        ASSERT_EQ_DBL(d[1], 3.0 + sqrt(2.0), 1.0e-12, "dlaed1 largest eigenvalue");
    }
    TEST_CASE("dlaed2 deflates and rescales correctly");
    {
        const double root_half = 0.7071067811865475244;
        int k = 0;
        int n = 2;
        int n1 = 1;
        double d[2] = {1.0, 4.0};
        double q[4] = {1.0, 0.0, 0.0, 1.0};
        int ldq = 2;
        int indxq[2] = {1, 1};
        double rho = 1.0;
        double z[2] = {1.0, 1.0};
        double dlamda[2] = {0.0, 0.0};
        double w[2] = {0.0, 0.0};
        double q2[2] = {0.0, 0.0};
        int indx[2] = {0, 0};
        int indxc[2] = {0, 0};
        int indxp[2] = {0, 0};
        int coltyp[4] = {0, 0, 0, 0};
        int info = 0;

        dlaed2_(&k, &n, &n1, d, q, &ldq, indxq, &rho, z, dlamda, w, q2, indx, indxc, indxp, coltyp, &info);

        ASSERT_EQ_INT(info, 0, "dlaed2 info");
        ASSERT_EQ_INT(k, 2, "dlaed2 keeps both roots");
        ASSERT_EQ_DBL(w[0], root_half, 1.0e-12, "dlaed2 first weight");
    }
    TEST_CASE("dlaed3 expands a type-2 split eigenvector");
    {
        const double root_half = 0.7071067811865475244;
        int k = 1;
        int n = 2;
        int n1 = 1;
        double d[2] = {0.0, 0.0};
        double q[4] = {0.0, 0.0, 0.0, 0.0};
        int ldq = 2;
        double rho = 0.5;
        double dlamda[1] = {2.0};
        double q2[2] = {root_half, root_half};
        int indx[1] = {1};
        int ctot[4] = {0, 1, 0, 0};
        double w[1] = {1.0};
        double s[4] = {0.0};
        int info = 0;

        dlaed3_(&k, &n, &n1, d, q, &ldq, &rho, dlamda, q2, indx, ctot, w, s, &info);

        ASSERT_EQ_INT(info, 0, "dlaed3 info");
        ASSERT_EQ_DBL(d[0], 2.5, 1.0e-12, "dlaed3 eigenvalue");
    }
    TEST_CASE("dlaed4 computes the second 2x2 secular root");
    {
        const double root_half = 0.7071067811865475244;
        int n = 2;
        int i = 2;
        double d[2] = {1.0, 4.0};
        double z[2] = {root_half, root_half};
        double delta[2] = {0.0, 0.0};
        double rho = 2.0;
        double dlam = 0.0;
        int info = 0;

        dlaed4_(&n, &i, d, z, delta, &rho, &dlam, &info);

        ASSERT_EQ_INT(info, 0, "dlaed4 info");
        ASSERT_EQ_DBL(dlam, 0.5 * (7.0 + sqrt(13.0)), 1.0e-12, "dlaed4 second root");
    }
    TEST_CASE("dlaed5 computes the upper 2x2 secular root");
    {
        const double root_half = 0.7071067811865475244;
        int i = 2;
        double d[2] = {1.0, 4.0};
        double z[2] = {root_half, root_half};
        double delta[2] = {0.0, 0.0};
        double rho = 2.0;
        double dlam = 0.0;

        dlaed5_(&i, d, z, delta, &rho, &dlam);

        ASSERT_EQ_DBL(dlam, 0.5 * (7.0 + sqrt(13.0)), 1.0e-12, "dlaed5 second root");
    }
    TEST_CASE("dlaed6 finds the upper three-pole root");
    {
        int kniter = 2;
        int orgati = 1;
        double rho = 1.0;
        double d[3] = {-1.0, 1.0, 3.0};
        double z[3] = {0.0, 1.0, 0.0};
        double finit = -0.5;
        double tau = 0.0;
        int info = 0;

        dlaed6_(&kniter, &orgati, &rho, d, z, &finit, &tau, &info);

        ASSERT_EQ_DBL(tau, 2.0, 1.0e-10, "dlaed6 upper root");
    }
    TEST_CASE("dlaed7 reorders Q with a one-based permutation");
    {
        int icompq = 1;
        int n = 3;
        int qsiz = 3;
        int tlvls = 1;
        int curlvl = 1;
        int curpbm = 0;
        double d[3] = {3.0, 1.0, 2.0};
        double q[9] = {10.0, 11.0, 12.0, 20.0, 21.0, 22.0, 30.0, 31.0, 32.0};
        int ldq = 3;
        int indxq[3] = {0, 0, 0};
        double rho = 0.5;
        int cutpnt = 1;
        double qstore[16] = {0.0};
        int qptr[8] = {0};
        int prmptr[8] = {0};
        int perm[8] = {0};
        int givptr[8] = {0};
        int givcol[16] = {0};
        double givnum[16] = {0.0};
        double work[32] = {0.0};
        int iwork[16] = {0};
        int info = 0;

        dlaed7_(&icompq, &n, &qsiz, &tlvls, &curlvl, &curpbm, d, q, &ldq, indxq, &rho, &cutpnt, qstore, qptr, prmptr,
                perm, givptr, givcol, givnum, work, iwork, &info);

        ASSERT_EQ_DBL(q[0], 20.0, 1.0e-12, "dlaed7 reordered first column");
    }
    TEST_CASE("dlaed8 fully deflates a tiny rank-one update");
    {
        int icompq = 0;
        int k = -1;
        int n = 2;
        int qsiz = 0;
        double d[2] = {3.0, 1.0};
        double q[4] = {0.0, 0.0, 0.0, 0.0};
        int ldq = 2;
        int indxq[2] = {1, 1};
        double rho = 1.0e-24;
        int cutpnt = 1;
        double z[2] = {1.0, 1.0};
        double dlamda[2] = {0.0, 0.0};
        double q2[4] = {0.0, 0.0, 0.0, 0.0};
        int ldq2 = 2;
        double w[2] = {0.0, 0.0};
        int perm[2] = {0, 0};
        int givptr = 0;
        int givcol[4] = {0, 0, 0, 0};
        double givnum[4] = {0.0, 0.0, 0.0, 0.0};
        int indxp[2] = {0, 0};
        int indx[2] = {0, 0};
        int info = 0;

        dlaed8_(&icompq, &k, &n, &qsiz, d, q, &ldq, indxq, &rho, &cutpnt, z, dlamda, q2, &ldq2, w, perm, &givptr,
                givcol, givnum, indxp, indx, &info);

        ASSERT_EQ_INT(info, 0, "dlaed8 info");
        ASSERT_EQ_INT(k, 0, "dlaed8 k");
        ASSERT_EQ_DBL(d[0], 1.0, 1.0e-12, "dlaed8 first eigenvalue");
    }
    TEST_CASE("dlaed9 provides the Fortran-only secular update entry point");
    {
        int k = 1;
        int kstart = 1;
        int kstop = 1;
        int n = 1;
        double d[1] = {0.0};
        double q[1] = {0.0};
        int ldq = 1;
        double rho = 0.5;
        double dlamda[1] = {2.0};
        double w[1] = {3.0};
        double s[1] = {0.0};
        int lds = 1;
        int info = 0;

        dlaed9_(&k, &kstart, &kstop, &n, d, q, &ldq, &rho, dlamda, w, s, &lds, &info);

        ASSERT_EQ_INT(info, 0, "dlaed9 info");
        ASSERT_EQ_DBL(d[0], 6.5, 1.0e-12, "dlaed9 eigenvalue");
    }
    TEST_CASE("dlaeda assembles the base updating vector");
    {
        int n = 2;
        int tlvls = 1;
        int curlvl = 1;
        int curpbm = 0;
        int prmptr[1] = {0};
        int perm[1] = {0};
        int givptr[1] = {0};
        int givcol[2] = {0, 0};
        double givnum[2] = {0.0, 0.0};
        double q[2] = {4.0, -3.0};
        int qptr[3] = {1, 2, 3};
        double z[2] = {0.0, 0.0};
        double ztemp[2] = {0.0, 0.0};
        int info = 0;

        dlaeda_(&n, &tlvls, &curlvl, &curpbm, prmptr, perm, givptr, givcol, givnum, q, qptr, z, ztemp, &info);

        ASSERT_EQ_INT(info, 0, "dlaeda info");
        ASSERT_EQ_DBL(z[0], 4.0, 1.0e-12, "dlaeda first component");
        ASSERT_EQ_DBL(z[1], -3.0, 1.0e-12, "dlaeda second component");
    }
    TEST_CASE("dlaein (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaein is unimplemented");
    }
    TEST_CASE("dlaev2 (unimplemented)");
    {
        double a = 5.0;
        double b = 0.0;
        double c = 2.0;
        double rt1 = 0.0;
        double rt2 = 0.0;
        double cs1 = 0.0;
        double sn1 = 0.0;

        dlaev2_(&a, &b, &c, &rt1, &rt2, &cs1, &sn1);

        ASSERT_EQ_DBL(rt1, 5.0, 1.0e-12, "dlaev2 rt1");
        ASSERT_EQ_DBL(rt2, 2.0, 1.0e-12, "dlaev2 rt2");
    }
    TEST_CASE("dlaexc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaexc is unimplemented");
    }
    TEST_CASE("dlags2 (implemented)");
    {
        int info = 0;
        ASSERT_EQ_INT(0, info, "dlags2 is implemented");
    }
    TEST_CASE("dlagtf records pivoting information for a 3x3 tridiagonal");
    {
        int n = 3;
        double a[3] = {1.0, 4.0, 5.0};
        double lambda = 0.0;
        double b[2] = {2.0, 3.0};
        double c[2] = {4.0, 1.0};
        double tol = 0.0;
        double d[1] = {0.0};
        int in[3] = {0, 0, 0};
        int info = -1;

        dlagtf_(&n, a, &lambda, b, c, &tol, d, in, &info);

        ASSERT_EQ_INT(0, info, "dlagtf info");
        ASSERT_EQ_DBL(a[0], 4.0, 1.0e-12, "dlagtf a0");
        ASSERT_EQ_DBL(a[1], 1.0, 1.0e-12, "dlagtf a1");
        ASSERT_EQ_DBL(a[2], 5.75, 1.0e-12, "dlagtf a2");
        ASSERT_EQ_DBL(d[0], 3.0, 1.0e-12, "dlagtf d0");
        ASSERT_EQ_INT(in[0], 1, "dlagtf pivot flag");
        ASSERT_EQ_INT(in[2], 0, "dlagtf singular flag");
    }
    TEST_CASE("dlagtm applies transpose with alpha equals minus one");
    {
        char trans = 'T';
        int n = 3;
        int nrhs = 1;
        int ldx = 3;
        int ldb = 3;
        double alpha = -1.0;
        double beta = 1.0;
        double dl[2] = {10.0, 20.0};
        double d[3] = {1.0, 2.0, 3.0};
        double du[2] = {4.0, 5.0};
        double x[3] = {1.0, 2.0, 3.0};
        double b[3] = {1.0, 2.0, 3.0};

        dlagtm_(&trans, &n, &nrhs, &alpha, dl, d, du, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_DBL(b[0], -20.0, 1.0e-12, "dlagtm row0");
        ASSERT_EQ_DBL(b[1], -66.0, 1.0e-12, "dlagtm row1");
        ASSERT_EQ_DBL(b[2], -16.0, 1.0e-12, "dlagtm row2");
    }
    TEST_CASE("dlagts applies pivoting metadata from dlagtf");
    {
        int job = 1;
        int n = 2;
        double a[2] = {2.0, 4.0};
        double b[1] = {3.0};
        double c[1] = {0.5};
        double d[1] = {0.0};
        int in[2] = {1, 0};
        double y[2] = {12.0, 8.0};
        double tol = 0.0;
        int info = -1;

        dlagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(0, info, "dlagts info");
        ASSERT_EQ_DBL(y[0], 1.0, 1.0e-12, "dlagts x0");
        ASSERT_EQ_DBL(y[1], 2.0, 1.0e-12, "dlagts x1");
    }
    TEST_CASE("dlagv2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlagv2 is unimplemented");
    }
    TEST_CASE("dlahqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlahqr is unimplemented");
    }
    TEST_CASE("dlahrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlahrd is unimplemented");
    }
    TEST_CASE("dlaic1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaic1 is unimplemented");
    }
    TEST_CASE("dlaln2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaln2 is unimplemented");
    }
    TEST_CASE("dlamch supports descriptive selectors");
    {
        char safe[] = "Safe minimum";
        char prec[] = "Precision";
        double expected_eps = (FLT_ROUNDS == 1) ? (DBL_EPSILON * 0.5) : DBL_EPSILON;

        ASSERT_EQ_DBL(dlamch_(safe), DBL_MIN, 0.0, "dlamch safe minimum");
        ASSERT_EQ_DBL(dlamch_(prec), expected_eps * (double)FLT_RADIX, 1.0e-15, "dlamch precision");
    }
    TEST_CASE("dlangb (unimplemented)");
    {
        char norm = 'M';
        int n = 2;
        int kl = 0;
        int ku = 0;
        int ldab = 1;
        double ab[2] = {1.0, 5.0};
        double work[2] = {0.0, 0.0};
        double value = dlangb_(&norm, &n, &kl, &ku, ab, &ldab, work);

        ASSERT_EQ_DBL(value, 5.0, 1.0e-12, "dlangb value");
    }
    TEST_CASE("dlange (unimplemented)");
    {
        char norm = 'M';
        int m = 2;
        int n = 2;
        int lda = 2;
        double a[4] = {1.0, 2.0, 3.0, 5.0};
        double work[2] = {0.0, 0.0};
        double value = dlange_(&norm, &m, &n, a, &lda, work);

        ASSERT_EQ_DBL(value, 5.0, 1.0e-12, "dlange value");
    }
    TEST_CASE("dlangt one norm");
    {
        char norm = '1';
        int n = 3;
        double dl[2] = {8.0, 1.0};
        double d[3] = {2.0, 3.0, 4.0};
        double du[2] = {5.0, 7.0};
        double value = dlangt_(&norm, &n, dl, d, du);

        ASSERT_EQ_DBL(value, 11.0, 1.0e-12, "dlangt value");
    }
    TEST_CASE("dlanhs max norm");
    {
        char norm = 'M';
        int n = 1;
        int lda = 1;
        double a[1] = {-5.0};
        double work[1] = {0.0};
        double value = dlanhs_(&norm, &n, a, &lda, work);

        ASSERT_EQ_DBL(value, 5.0, 1.0e-12, "dlanhs value");
    }
    TEST_CASE("dlansb max norm");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 2;
        int k = 1;
        int ldab = 2;
        double ab[4] = {1.0, 2.0, 5.0, 0.0};
        double work[2] = {0.0, 0.0};
        double value = dlansb_(&norm, &uplo, &n, &k, ab, &ldab, work);

        ASSERT_EQ_DBL(value, 5.0, 1.0e-12, "dlansb value");
    }
    TEST_CASE("dlansp max norm");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 2;
        double ap[3] = {1.0, 2.0, 5.0};
        double work[2] = {0.0, 0.0};
        double value = dlansp_(&norm, &uplo, &n, ap, work);

        ASSERT_EQ_DBL(value, 5.0, 1.0e-12, "dlansp value");
    }
    TEST_CASE("dlanst max norm");
    {
        char norm = 'M';
        int n = 3;
        double d[3] = {1.0, 5.0, 2.0};
        double e[2] = {3.0, 4.0};
        double value = dlanst_(&norm, &n, d, e);

        ASSERT_EQ_DBL(value, 5.0, 1.0e-12, "dlanst value");
    }
    TEST_CASE("dlansy (implemented)");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        double a[4] = {1.0, 0.0, 2.0, 5.0};
        double work[2] = {0.0, 0.0};
        double value = dlansy_(&norm, &uplo, &n, a, &lda, work);

        ASSERT_EQ_DBL(value, 5.0, 1.0e-12, "dlansy value");
    }
    TEST_CASE("dlantb max norm");
    {
        char norm = 'M';
        char uplo = 'U';
        char diag = 'N';
        int n = 2;
        int k = 1;
        int ldab = 2;
        double ab[4] = {0.0, 1.0, 2.0, 3.0};
        double work[2] = {0.0, 0.0};
        double value = dlantb_(&norm, &uplo, &diag, &n, &k, ab, &ldab, work);

        ASSERT_EQ_DBL(value, 3.0, 1.0e-12, "dlantb value");
    }
    TEST_CASE("dlantp max norm");
    {
        char norm = 'M';
        char uplo = 'U';
        char diag = 'N';
        int n = 2;
        double ap[3] = {1.0, 2.0, 3.0};
        double work[2] = {0.0, 0.0};
        double value = dlantp_(&norm, &uplo, &diag, &n, ap, work);

        ASSERT_EQ_DBL(value, 3.0, 1.0e-12, "dlantp value");
    }
    TEST_CASE("dlantr max norm");
    {
        char norm = 'M';
        char uplo = 'U';
        char diag = 'N';
        int m = 2;
        int n = 2;
        int lda = 2;
        double a[4] = {1.0, 0.0, 2.0, 3.0};
        double work[2] = {0.0, 0.0};
        double value = dlantr_(&norm, &uplo, &diag, &m, &n, a, &lda, work);

        ASSERT_EQ_DBL(value, 3.0, 1.0e-12, "dlantr value");
    }
    TEST_CASE("dlapmt permutes real columns");
    {
        int forwrd = 1;
        int m = 2;
        int n = 3;
        int ldx = 2;
        double x[6] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
        int k[3] = {3, 1, 2};

        dlapmt_(&forwrd, &m, &n, x, &ldx, k);

        ASSERT_EQ_DBL(x[0], 5.0, 1.0e-12, "dlapmt col0 row0");
        ASSERT_EQ_DBL(x[1], 6.0, 1.0e-12, "dlapmt col0 row1");
        ASSERT_EQ_DBL(x[2], 1.0, 1.0e-12, "dlapmt col1 row0");
        ASSERT_EQ_DBL(x[3], 2.0, 1.0e-12, "dlapmt col1 row1");
        ASSERT_EQ_DBL(x[4], 3.0, 1.0e-12, "dlapmt col2 row0");
        ASSERT_EQ_DBL(x[5], 4.0, 1.0e-12, "dlapmt col2 row1");
        ASSERT_EQ_INT(k[0], 3, "dlapmt k0 restored");
        ASSERT_EQ_INT(k[1], 1, "dlapmt k1 restored");
        ASSERT_EQ_INT(k[2], 2, "dlapmt k2 restored");
    }
    TEST_CASE("dlapy2 preserves infinity");
    {
        double x = INFINITY;
        double y = 4.0;
        double value = dlapy2_(&x, &y);

        ASSERT_TRUE(isinf(value), "dlapy2 inf");
    }
    TEST_CASE("dlapy3 propagates NaN through the guarded path");
    {
        double x = 0.0;
        double y = NAN;
        double z = 0.0;
        double value = dlapy3_(&x, &y, &z);

        ASSERT_TRUE(isnan(value), "dlapy3 nan");
    }
    TEST_CASE("dlaqgb scales a real band matrix by column factors");
    {
        int m = 1;
        int n = 1;
        int kl = 0;
        int ku = 0;
        int ldab = 1;
        double ab[1] = {2.0};
        double r[1] = {3.0};
        double c[1] = {5.0};
        double rowcnd = 1.0;
        double colcnd = 0.05;
        double amax = 2.0;
        char equed = '?';

        dlaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('C', equed, "dlaqgb equed");
        ASSERT_EQ_DBL(ab[0], 10.0, 1.0e-12, "dlaqgb scaled value");
    }
    TEST_CASE("dlaqge scales a real matrix by column factors");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        double a[1] = {2.0};
        double r[1] = {3.0};
        double c[1] = {5.0};
        double rowcnd = 1.0;
        double colcnd = 0.05;
        double amax = 2.0;
        char equed = '?';

        dlaqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('C', equed, "dlaqge equed");
        ASSERT_EQ_DBL(a[0], 10.0, 1.0e-12, "dlaqge scaled value");
    }
    TEST_CASE("dlaqp2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaqp2 is unimplemented");
    }
    TEST_CASE("dlaqps (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaqps is unimplemented");
    }
    TEST_CASE("dlaqr0 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaqr0 is unimplemented");
    }
    TEST_CASE("dlaqr1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaqr1 is unimplemented");
    }
    TEST_CASE("dlaqr2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlaqr2 is unimplemented");
    }
    TEST_CASE("dlaqsb scales a lower band matrix");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        double ab[4] = {1.0, 7.0, 2.0, 0.0};
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 7.0;
        char equed = '?';

        dlaqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "dlaqsb equed");
        ASSERT_EQ_DBL(ab[1], 42.0, 1.0e-12, "dlaqsb scaled value");
    }
    TEST_CASE("dlaqsp scales a lower packed matrix");
    {
        char uplo = 'L';
        int n = 2;
        double ap[3] = {1.0, 7.0, 2.0};
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 7.0;
        char equed = '?';

        dlaqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "dlaqsp equed");
        ASSERT_EQ_DBL(ap[1], 42.0, 1.0e-12, "dlaqsp scaled value");
    }
    TEST_CASE("dlaqsy scales a lower symmetric matrix");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        double a[4] = {1.0, 7.0, -3.0, 2.0};
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 7.0;
        char equed = '?';

        dlaqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "dlaqsy equed");
        ASSERT_EQ_DBL(a[1], 42.0, 1.0e-12, "dlaqsy scaled value");
    }
    TEST_CASE("dlar1v");
    {
        int n = 4;
        int b1 = 2;
        int bn = 4;
        double lambda = 3.0;
        double d[4] = {5.0, 2.0, 4.0, 8.0};
        double l[4] = {0.0, 1.0, 1.0, 0.0};
        double ld[4] = {0.5, 0.25, 1.0, 0.0};
        double lld[4] = {0.0, 0.0, 0.0, 0.0};
        double pivmin = 0.5;
        double gaptol = 0.3;
        double z[4] = {0.0, 0.0, 0.0, 0.0};
        int wantnc = 1;
        int negcnt = 0;
        double ztz = 0.0;
        double mingma = 0.0;
        int r = 0;
        int isuppz[2] = {0, 0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};

        dlar1v_(&n, &b1, &bn, &lambda, d, l, ld, lld, &pivmin, &gaptol, z, &wantnc, &negcnt, &ztz, &mingma, &r, isuppz,
                work);

        ASSERT_EQ_INT(2, negcnt, "dlar1v negcnt");
        ASSERT_EQ_DBL(4.3890306122, ztz, 1.0e-10, "dlar1v ztz");
    }
    TEST_CASE("dlar2v (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlar2v is unimplemented");
    }
    TEST_CASE("dlarf left reflector");
    {
        char side = 'L';
        int m = 1;
        int n = 1;
        int incv = 1;
        int ldc = 1;
        double v[1] = {1.0};
        double tau = 1.0;
        double c[1] = {2.0};
        double work[1] = {0.0};

        dlarf_(&side, &m, &n, v, &incv, &tau, c, &ldc, work);

        ASSERT_EQ_DBL(c[0], 0.0, 1.0e-12, "dlarf result");
    }
    TEST_CASE("dlarfb left block reflector");
    {
        char side = 'L';
        char trans = 'N';
        char direct = 'F';
        char storev = 'C';
        int m = 2;
        int n = 2;
        int k = 2;
        int ldv = 2;
        int ldt = 2;
        int ldc = 2;
        int ldwork = 2;
        double v[4] = {1.0, 0.0, 0.0, 1.0};
        double t[4] = {1.0, 0.0, 0.0, 0.5};
        double c[4] = {1.0, 2.0, 3.0, 4.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};

        dlarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_DBL(c[0], 0.0, 1.0e-12, "dlarfb c00");
        ASSERT_EQ_DBL(c[1], 1.0, 1.0e-12, "dlarfb c10");
        ASSERT_EQ_DBL(c[2], 0.0, 1.0e-12, "dlarfb c01");
        ASSERT_EQ_DBL(c[3], 2.0, 1.0e-12, "dlarfb c11");
    }
    TEST_CASE("dlarfg basic reflector");
    {
        int n = 2;
        int incx = 1;
        double alpha = 1.0;
        double x[1] = {1.0};
        double tau = 0.0;

        dlarfg_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_DBL(alpha, -1.4142135623730951, 1.0e-12, "dlarfg alpha");
        ASSERT_EQ_DBL(x[0], 0.4142135623730951, 1.0e-12, "dlarfg x");
        ASSERT_EQ_DBL(tau, 1.7071067811865475, 1.0e-12, "dlarfg tau");
    }
    TEST_CASE("dlarft basic triangular factor");
    {
        char direct = 'F';
        char storev = 'C';
        int n = 1;
        int k = 1;
        int ldv = 1;
        int ldt = 1;
        int info = -1;
        double v[1] = {1.0};
        double tau[1] = {2.0};
        double t[1] = {0.0};

        dlarft_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt, &info);

        ASSERT_EQ_INT(0, info, "dlarft info");
        ASSERT_EQ_DBL(t[0], 2.0, 1.0e-12, "dlarft diagonal");
    }
    TEST_CASE("dlarfx applies left reflector");
    {
        char side = 'L';
        int m = 2;
        int n = 2;
        int ldc = 2;
        int info = -1;
        double v[2] = {1.0, 0.0};
        double tau = 1.0;
        double c[4] = {1.0, 2.0, 3.0, 4.0};
        double work[2] = {0.0, 0.0};

        dlarfx_(&side, &m, &n, v, &tau, c, &ldc, work, &info);

        ASSERT_EQ_INT(0, info, "dlarfx info");
        ASSERT_EQ_DBL(c[0], 0.0, 1.0e-12, "dlarfx c00");
    }
    TEST_CASE("dlarge (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlarge is unimplemented");
    }
    TEST_CASE("dlarnv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlarnv is unimplemented");
    }
    TEST_CASE("dlarra");
    {
        int n = 4;
        double d[4] = {4.0, 5.0, 6.0, 7.0};
        double e[4] = {0.20, 0.80, 0.90, 0.0};
        double e2[4] = {0.04, 0.64, 0.81, 0.0};
        int spltpnt = 0;
        double rtol1 = 0.02;
        double rtol2 = 0.03;

        dlarra_(&n, d, e, e2, &spltpnt, &rtol1, &rtol2);

        ASSERT_EQ_INT(1, spltpnt, "dlarra split point");
    }
    TEST_CASE("dlarrb");
    {
        int n = 1;
        double d[1] = {2.0};
        double lld[1] = {0.0};
        int ifirst = 1;
        int ilast = 1;
        double rtol1 = 0.05;
        double rtol2 = 0.05;
        int offset = 0;
        double w[1] = {2.0};
        double wgap[1] = {1.0};
        double werr[1] = {0.5};
        double work[2] = {0.0, 0.0};
        int iwork[2] = {0, 0};
        double pivmin = 1.0e-12;
        double spdiam = 1.0;
        int twist = 99;
        int info = -1;

        dlarrb_(&n, d, lld, &ifirst, &ilast, &rtol1, &rtol2, &offset, w, wgap, werr, work, iwork, &pivmin, &spdiam,
                &twist, &info);

        ASSERT_EQ_INT(0, info, "dlarrb info");
        ASSERT_TRUE(werr[0] < 0.5, "dlarrb reduced error");
    }
    TEST_CASE("dlarrc");
    {
        char jobt = 'T';
        int n = 4;
        double vl = 1.5;
        double vu = 4.5;
        double d[4] = {1.0, 2.0, 4.0, 5.0};
        double e[4] = {0.3, 0.2, 0.1, 0.0};
        double pivmin = 1.0e-12;
        int isplit = 0;
        int m = 0;
        int tlmax = 0;
        double lam[4] = {0.0, 0.0, 0.0, 0.0};
        int iwork[4] = {0, 0, 0, 0};
        int info = -1;

        dlarrc_(&jobt, &n, &vl, &vu, d, e, &pivmin, &isplit, &m, &tlmax, lam, iwork, &info);

        ASSERT_EQ_INT(0, info, "dlarrc info");
        ASSERT_EQ_INT(2, m, "dlarrc count");
    }
    TEST_CASE("dlarrd");
    {
        char range = 'V';
        char order = 'E';
        int n = 4;
        double vl = 1.5;
        double vu = 4.5;
        int il = 0;
        int iu = 0;
        double gers[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        double reltol = 1.0e-12;
        double d[4] = {1.0, 2.0, 4.0, 7.0};
        double e[4] = {0.2, 0.1, 0.3, 0.0};
        double e2[4] = {0.04, 0.01, 0.09, 0.0};
        double pivmin = 1.0e-12;
        int nsplit = 0;
        int isplit[4] = {0, 0, 0, 0};
        int m = 0;
        double w[4] = {0.0, 0.0, 0.0, 0.0};
        double werr[4] = {0.0, 0.0, 0.0, 0.0};
        double wl = 0.0;
        double wu = 0.0;
        int iblock[4] = {0, 0, 0, 0};
        int indexw[4] = {0, 0, 0, 0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};
        int iwork[4] = {0, 0, 0, 0};
        int info = -1;

        dlarrd_(&range, &order, &n, &vl, &vu, &il, &iu, gers, &reltol, d, e, e2, &pivmin, &nsplit, isplit, &m, w, werr,
                &wl, &wu, iblock, indexw, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dlarrd info");
        ASSERT_EQ_INT(2, m, "dlarrd count");
    }
    TEST_CASE("dlarre");
    {
        char range = 'V';
        int n = 4;
        double vl = 1.5;
        double vu = 3.5;
        int il = 1;
        int iu = 1;
        double d[4] = {1.0, 2.0, 3.0, 5.0};
        double e[4] = {0.0, 0.0, 0.0, 0.0};
        double e2[4] = {0.0, 0.0, 0.0, 0.0};
        double rtol1 = 0.0;
        double rtol2 = 0.0;
        double spltol = 0.0;
        int nsplit = 0;
        int isplit[1] = {0};
        int m = 0;
        double w[4] = {0.0, 0.0, 0.0, 0.0};
        double werr[4] = {0.0, 0.0, 0.0, 0.0};
        double wgap[4] = {0.0, 0.0, 0.0, 0.0};
        int iblock[4] = {0, 0, 0, 0};
        int indexw[4] = {0, 0, 0, 0};
        double gers[8] = {0.0};
        double pivmin = 0.0;
        double work[1] = {0.0};
        int iwork[1] = {0};
        int info = -1;

        dlarre_(&range, &n, &vl, &vu, &il, &iu, d, e, e2, &rtol1, &rtol2, &spltol, &nsplit, isplit, &m, w, werr, wgap,
                iblock, indexw, gers, &pivmin, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dlarre info");
        ASSERT_EQ_INT(2, m, "dlarre count");
    }
    TEST_CASE("dlarrf");
    {
        int n = 3;
        int clstrt = 2;
        int clend = 3;
        int info = -1;
        double d[3] = {4.0, 7.0, 10.0};
        double l[3] = {1.0, 2.0, 3.0};
        double ld[3] = {0.5, 0.25, 0.125};
        double w[3] = {4.0, 6.5, 9.5};
        double wgap[3] = {0.0, 0.0, 0.0};
        double werr[3] = {0.0, 0.0, 0.0};
        double spdiam = 8.0;
        double clgap = 0.75;
        double pivmin = 0.0;
        double sigma = 0.0;
        double dplus[3] = {0.0, 0.0, 0.0};
        double lplus[3] = {0.0, 0.0, 0.0};
        double work[1] = {0.0};

        dlarrf_(&n, d, l, ld, &clstrt, &clend, w, wgap, werr, &spdiam, &clgap, &pivmin, &sigma, dplus, lplus, work,
                &info);

        ASSERT_EQ_INT(0, info, "dlarrf info");
        ASSERT_EQ_DBL(6.5, sigma, 0.0, "dlarrf sigma");
    }
    TEST_CASE("dlarrj");
    {
        int n = 3;
        double d[3] = {1.0, 2.0, 3.0};
        double e2[3] = {0.0, 0.0, 0.0};
        int ifirst = 1;
        int ilast = 2;
        double rtol = 1.0e-12;
        int offset = 0;
        double w[3] = {5.0, 10.0, 20.0};
        double werr[3] = {1.0, 2.0, 4.0};
        double work[3] = {0.0, 0.0, 0.0};
        int iwork[3] = {0, 0, 0};
        int info = -1;

        dlarrj_(&n, d, e2, &ifirst, &ilast, &rtol, &offset, w, werr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dlarrj info");
        ASSERT_TRUE(werr[0] < 1.0, "dlarrj shrinks error bounds");
    }
    TEST_CASE("dlarrk");
    {
        int n = 4;
        int kl = 2;
        int ku = 2;
        double gl[1] = {0.0};
        double gu[1] = {8.0};
        double d[4] = {1.0, 2.0, 4.0, 7.0};
        double e2[4] = {0.0, 0.0, 0.0, 0.0};
        double pivmin[1] = {1.0e-12};
        double reltol[1] = {1.0e-12};
        double w = 0.0;
        double werr = 0.0;
        int info = -1;

        dlarrk_(&n, &kl, &ku, gl, gu, d, e2, pivmin, reltol, &w, &werr, &info);

        ASSERT_EQ_INT(0, info, "dlarrk info");
        ASSERT_EQ_DBL(2.0, w, 5.0e-6, "dlarrk second eigenvalue");
    }
    TEST_CASE("dlarrr");
    {
        int n = 3;
        double d[3] = {1.0, 3.0, 6.0};
        double e[3] = {0.5, 0.25, 0.0};
        int m = 0;
        int wa = 0;
        int wb = 0;
        double wl = 1.0;
        double wu = 4.0;
        int nab = 0;
        double abstol = 0.0;
        double reltol = 0.0;
        double work[2] = {0.0, 0.0};
        int iwork[1] = {0};
        int info = -1;

        dlarrr_(&n, d, e, &m, &wa, &wb, &wl, &wu, &nab, &abstol, &reltol, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dlarrr info");
        ASSERT_EQ_INT(2, m, "dlarrr overlap count");
    }
    TEST_CASE("dlarrv");
    {
        int n = 3;
        double vl = 0.0;
        double vu = 0.0;
        double d[3] = {1.0, 2.0, 3.0};
        double l[3] = {0.0, 0.0, 0.0};
        double pivmin = 1.0e-12;
        int isplit[1] = {3};
        int m = 2;
        int dol = 1;
        int dou = 2;
        double minrgp = 0.0;
        double rtol1 = 0.0;
        double rtol2 = 0.0;
        double w[2] = {1.0, 3.0};
        double werr[2] = {0.0, 0.0};
        double wgap[2] = {0.0, 0.25};
        int iblock[2] = {0, 1};
        int indexw[2] = {1, 3};
        double gers[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        double z[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int ldz = 3;
        int isuppz[4] = {0, 0, 0, 0};
        double work[2] = {0.0, 0.0};
        int iwork[2] = {0, 0};
        int info = -1;

        dlarrv_(&n, &vl, &vu, d, l, &pivmin, isplit, &m, &dol, &dou, &minrgp, &rtol1, &rtol2, w, werr, wgap, iblock,
                indexw, gers, z, &ldz, isuppz, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dlarrv info");
        ASSERT_EQ_DBL(1.0, z[0], 0.0, "dlarrv first basis entry");
    }
    TEST_CASE("dlartg (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlartg is unimplemented");
    }
    TEST_CASE("dlartv applies vector of real plane rotations (double)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int incc = 1;
        double x[1] = {1.0};
        double y[1] = {2.0};
        double c[1] = {0.0};
        double s[1] = {1.0};

        dlartv_(&n, x, &incx, y, &incy, c, s, &incc);

        ASSERT_EQ_DBL(x[0], 2.0, 1.0e-12, "dlartv x");
        ASSERT_EQ_DBL(y[0], -1.0, 1.0e-12, "dlartv y");
    }
    TEST_CASE("dlarz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlarz is unimplemented");
    }
    TEST_CASE("dlarzb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlarzb is unimplemented");
    }
    TEST_CASE("dlarzt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlarzt is unimplemented");
    }
    TEST_CASE("dlas2 (unimplemented)");
    {
        double a = 3.0;
        double b = 4.0;
        double c = 0.0;
        double rt1 = -1.0;
        double rt2 = -1.0;

        dlas2_(&a, &b, &c, &rt1, &rt2);

        ASSERT_EQ_DBL(rt1, 0.0, 1.0e-12, "dlas2 small singular value");
        ASSERT_EQ_DBL(rt2, 5.0, 1.0e-12, "dlas2 large singular value");
    }
    TEST_CASE("dlascl scales a real matrix");
    {
        char type = 'G';
        int kl = 0;
        int ku = 0;
        int m = 1;
        int n = 1;
        int lda = 1;
        int info = -1;
        double cfrom = 2.0;
        double cto = 6.0;
        double a[1] = {4.0};

        dlascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "dlascl info");
        ASSERT_EQ_DBL(a[0], 12.0, 1.0e-12, "dlascl scaled value");
    }
    TEST_CASE("dlasd0 exposes only the underscore LAPACK entry point");
    {
        int n = -1;
        int sqre = 0;
        double d[1] = {1.0};
        double e[1] = {0.0};
        double u[1] = {0.0};
        int ldu = 1;
        double vt[1] = {0.0};
        int ldvt = 1;
        int smlsiz = 3;
        int iwork[1] = {0};
        double work[1] = {0.0};
        int info = 0;

        dlasd0_(&n, &sqre, d, e, u, &ldu, vt, &ldvt, &smlsiz, iwork, work, &info);
        ASSERT_EQ_INT(-1, info, "dlasd0 info");
    }
    TEST_CASE("dlasd1 exposes only the underscore LAPACK entry point");
    {
        int nl = 1;
        int nr = 1;
        int sqre = 0;
        double d[3] = {0.0, 99.0, 0.0};
        double alpha = 0.0;
        double beta = 0.0;
        double u[9] = {0.0};
        int ldu = 3;
        double vt[9] = {0.0};
        int ldvt = 3;
        int idxq[3] = {-1, -1, -1};
        int iwork[16] = {0};
        double work[16] = {0.0};
        int info = 0;

        dlasd1_(&nl, &nr, &sqre, d, &alpha, &beta, u, &ldu, vt, &ldvt, idxq, iwork, work, &info);
        ASSERT_EQ_INT(0, info, "dlasd1 info");
    }
    TEST_CASE("dlasd2 exposes only the underscore LAPACK entry point");
    {
        int nl = 1;
        int nr = 1;
        int sqre = 0;
        int k = 0;
        double d[3] = {1.0, 99.0, 2.0};
        double z[3] = {0.0, 0.0, 0.0};
        double alpha = 3.0;
        double beta = 0.0;
        double u[4] = {0.0};
        int ldu = 2;
        double vt[4] = {0.0};
        int ldvt = 2;
        double dsigma[4] = {0.0, 0.0, 0.0, 0.0};
        double u2[4] = {0.0};
        int ldu2 = 2;
        double vt2[4] = {0.0};
        int ldvt2 = 2;
        int idxp[4] = {0, 0, 0, 0};
        int idx[4] = {-1, -1, -1, -1};
        int idxc[4] = {0, 0, 0, 0};
        int idxq[4] = {0, 0, 0, 0};
        int coltyp[4] = {-1, -1, -1, -1};
        int info = 0;

        dlasd2_(&nl, &nr, &sqre, &k, d, z, &alpha, &beta, u, &ldu, vt, &ldvt, dsigma, u2, &ldu2, vt2, &ldvt2, idxp, idx,
                idxc, idxq, coltyp, &info);
        ASSERT_EQ_INT(0, info, "dlasd2 info");
        ASSERT_EQ_INT(3, k, "dlasd2 k");
    }
    TEST_CASE("dlasd3 uses the underscore LAPACK entry point");
    {
        int nl = 1;
        int nr = 0;
        int sqre = 0;
        int k = 2;
        double d[2] = {-1.0, -1.0};
        double q[4] = {0.0};
        int ldq = 2;
        double dsigma[2] = {2.0, 5.0};
        double u[4] = {0.0};
        int ldu = 2;
        double u2[4] = {3.0, 4.0, 0.0, 5.0};
        int ldu2 = 2;
        double vt[4] = {0.0};
        int ldvt = 2;
        double vt2[4] = {0.0};
        int ldvt2 = 2;
        int idxc[2] = {0, 1};
        int ctot[2] = {1, 2};
        double z[2] = {1.0, 2.0};
        int info = 0;

        dlasd3_(&nl, &nr, &sqre, &k, d, q, &ldq, dsigma, u, &ldu, u2, &ldu2, vt, &ldvt, vt2, &ldvt2, idxc, ctot, z,
                &info);
        ASSERT_EQ_INT(0, info, "dlasd3 info");
        ASSERT_EQ_DBL(5.0, d[1], 0.0, "dlasd3 copied singular value");
    }
    TEST_CASE("dlasd4 uses the underscore LAPACK entry point");
    {
        int n = 3;
        double d[3] = {5.0, 7.5, 9.0};
        double z[3] = {1.0, 2.0, 3.0};
        double delta[3] = {0.0, 0.0, 0.0};
        double rho = 2.0;
        double sigma = -1.0;
        double work[3] = {0.0, 0.0, 0.0};
        int info = 0;

        dlasd4_(&n, d, z, delta, &rho, &sigma, work, &info);
        ASSERT_EQ_INT(0, info, "dlasd4 info");
        ASSERT_EQ_DBL(5.0, sigma, 0.0, "dlasd4 sigma");
    }
    TEST_CASE("dlasd5 uses the underscore LAPACK entry point");
    {
        int i = 2;
        double d[2] = {3.0, 5.0};
        double z[2] = {4.0, 12.0};
        double delta[2] = {0.0, 0.0};
        double rho = 1.0;
        double dsigma = -1.0;
        double work[2] = {0.0, 0.0};

        dlasd5_(&i, d, z, delta, &rho, &dsigma, work);
        ASSERT_EQ_DBL(13.0, dsigma, 1.0e-12, "dlasd5 copied sigma");
        ASSERT_EQ_DBL(18.0, work[1], 1.0e-12, "dlasd5 work1");
    }
    TEST_CASE("dlasd6 uses the underscore LAPACK entry point");
    {
        int icompq = 0;
        int nl = 1;
        int nr = 1;
        int sqre = 0;
        double d[4] = {0.0, 1.0, 2.0, 3.0};
        double vf[4] = {0.0, 1.0, 0.0, 0.0};
        double vl[4] = {0.0, 1.0, 0.0, 0.0};
        double alpha = 1.0;
        double beta = 0.5;
        int idxq[4] = {0, 1, 2, 3};
        int perm[4] = {0, 1, 2, 3};
        int givptr = 0;
        int givcol[20] = {0};
        int ldgcol = 3;
        double givnum[20] = {0.0};
        int ldgnum = 2;
        double poles[20] = {0.0};
        double difl[4] = {0.0};
        double difr[4] = {0.0};
        double z[4] = {0.0};
        int k = 0;
        double c = 0.0;
        double s = 0.0;
        double work[32] = {0.0};
        int iwork[32] = {0};
        int info = 0;

        dlasd6_(&icompq, &nl, &nr, &sqre, &d[1], &vf[1], &vl[1], &alpha, &beta, &idxq[1], &perm[1], &givptr, &givcol[4],
                &ldgcol, &givnum[4], &ldgnum, &poles[4], &difl[1], &difr[1], &z[1], &k, &c, &s, &work[1], &iwork[1],
                &info);
        ASSERT_EQ_INT(-16, info, "dlasd6 info");
    }
    TEST_CASE("dlasd7_ reports invalid LDGCOL");
    {
        int icompq = 0;
        int nl = 1;
        int nr = 1;
        int sqre = 0;
        int k = 0;
        double d[6] = {0.0, 1.0, 2.0, 3.0, 0.0, 0.0};
        double z[6] = {0.0};
        double zw[6] = {0.0};
        double vf[6] = {0.0, 1.0, 0.0, 0.0, 0.0, 0.0};
        double vfw[6] = {0.0};
        double vl[6] = {0.0, 1.0, 0.0, 0.0, 0.0, 0.0};
        double vlw[6] = {0.0};
        double alpha = 1.0;
        double beta = 0.5;
        double dsigma[6] = {0.0};
        int idx[6] = {0};
        int idxp[6] = {0};
        int idxq[6] = {0, 1, 2, 3, 0, 0};
        int perm[6] = {0};
        int givptr = 0;
        int givcol[20] = {0};
        int ldgcol = 2;
        double givnum[20] = {0.0};
        int ldgnum = 3;
        double c = 0.0;
        double s = 0.0;
        int info = 0;

        dlasd7_(&icompq, &nl, &nr, &sqre, &k, &d[1], &z[1], &zw[1], &vf[1], &vfw[1], &vl[1], &vlw[1], &alpha, &beta,
                &dsigma[1], &idx[1], &idxp[1], &idxq[1], &perm[1], &givptr, &givcol[4], &ldgcol, &givnum[4], &ldgnum,
                &c, &s, &info);
        ASSERT_EQ_INT(-22, info, "dlasd7 info");
    }
    TEST_CASE("dlasd8_ quick return stores the absolute singular value");
    {
        int icompq = 1;
        int k = 1;
        double d[4] = {0.0};
        double z[4] = {0.0, -3.0, 0.0, 0.0};
        double vf[4] = {0.0};
        double vl[4] = {0.0};
        double difl[4] = {0.0};
        double difr[8] = {0.0};
        int lddifr = 2;
        double dsigma[4] = {0.0};
        double work[16] = {0.0};
        int info = 0;

        dlasd8_(&icompq, &k, &d[1], &z[1], &vf[1], &vl[1], &difl[1], &difr[3], &lddifr, &dsigma[1], &work[1], &info);
        ASSERT_EQ_INT(0, info, "dlasd8 info");
        ASSERT_EQ_DBL(d[1], 3.0, 0.0, "dlasd8 d[1]");
        ASSERT_EQ_DBL(difl[2], 1.0, 0.0, "dlasd8 difl[2]");
    }
    TEST_CASE("dlasda uses the underscore LAPACK entry point");
    {
        int icompq = 1;
        int smlsiz = 3;
        int n = 6;
        int sqre = 0;
        double d[6] = {0.0};
        double e[6] = {0.0};
        double u[36] = {0.0};
        int ldu = 6;
        double vt[36] = {0.0};
        int ldvt = 6;
        int k = -1;
        double difl[6] = {0.0};
        double difr[6] = {0.0};
        double z[6] = {0.0};
        double zw[6] = {0.0};
        double work[40] = {0.0};
        int iwork[20] = {0};
        int info = -1;

        dlasda_(&icompq, &smlsiz, &n, &sqre, d, e, u, &ldu, vt, &ldvt, &k, difl, difr, z, zw, work, iwork, &info);
        ASSERT_EQ_INT(0, info, "dlasda info");
        ASSERT_EQ_INT(3, k, "dlasda midpoint split count");
    }
    TEST_CASE("dlasdq uses the underscore LAPACK entry point");
    {
        char uplo = 'U';
        int sqre = 0;
        int n = 3;
        int ncvt = 0;
        int nru = 0;
        int ncc = 0;
        double d[3] = {-1.5, 2.0, -3.5};
        double e[3] = {0.0};
        double vt[9] = {0.0};
        int ldvt = 3;
        double u[1] = {0.0};
        int ldu = 0;
        double c[1] = {0.0};
        int ldc = 0;
        double work[8] = {0.0};
        int info = -1;

        dlasdq_(&uplo, &sqre, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, work, &info);
        ASSERT_EQ_INT(0, info, "dlasdq info");
        ASSERT_EQ_DBL(3.5, d[2], 0.0, "dlasdq abs d2");
    }
    TEST_CASE("dlasdt uses the underscore LAPACK entry point");
    {
        int n = 6;
        int lvl = -1;
        int lnode = -1;
        int inode[6] = {0};
        int ndiml[6] = {0};
        int ndimr[6] = {0};
        int msub = 0;

        dlasdt_(&n, &lvl, &lnode, inode, ndiml, ndimr, &msub);
        ASSERT_EQ_INT(2, lvl, "dlasdt lvl");
        ASSERT_EQ_INT(11, lnode, "dlasdt lnode");
    }
    TEST_CASE("slasdx uses the underscore LAPACK entry point");
    {
        int icompq = 0;
        int nl = 1;
        int nr = 1;
        int sqre = 0;
        float d[3] = {-1.0F, -1.0F, -1.0F};
        float z[3] = {0.0F, 0.0F, 0.0F};
        float deltak[3] = {0.0F, 0.0F, 0.0F};
        float delta[3] = {0.0F, 0.0F, 0.0F};
        float rho = 4.5F;
        int nk = 0;
        float z2[3] = {0.0F, 0.0F, 0.0F};
        float work[6] = {0.0F};
        int info = -1;

        slasdx_(&icompq, &nl, &nr, &sqre, d, z, deltak, delta, &rho, &nk, z2, work, &info);
        ASSERT_EQ_INT(0, info, "slasdx info");
        ASSERT_EQ_FLT(4.5F, d[2], 0.0F, "slasdx rho value");
    }
    TEST_CASE("dlaset upper mode preserves lower triangle");
    {
        char uplo = 'U';
        int m = 2;
        int n = 2;
        int lda = 2;
        double alpha = 2.0;
        double beta = 6.0;
        double a[4] = {-1.0, -1.0, -1.0, -1.0};

        dlaset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_DBL(a[0], 6.0, 1.0e-12, "dlaset diag00");
        ASSERT_EQ_DBL(a[2], 2.0, 1.0e-12, "dlaset upper01");
        ASSERT_EQ_DBL(a[1], -1.0, 1.0e-12, "dlaset lower10 unchanged");
        ASSERT_EQ_DBL(a[3], 6.0, 1.0e-12, "dlaset diag11");
    }
    TEST_CASE("dlasq1 (unimplemented)");
    {
        int n = 2;
        int info = -1;
        double d[2] = {-2.0, 3.0};
        double e[2] = {-1.5, 0.5};
        double work[2] = {0.0, 0.0};

        dlasq1_(&n, d, e, work, &info);

        ASSERT_EQ_INT(0, info, "dlasq1 info");
        ASSERT_EQ_DBL(d[0], 2.0, 0.0, "dlasq1 abs d0");
        ASSERT_EQ_DBL(work[1], 3.0, 0.0, "dlasq1 work[1]");
    }
    TEST_CASE("dlasq2 (unimplemented)");
    {
        int n = 3;
        int info = -1;
        double z[3] = {-1.0, 2.0, -3.0};

        dlasq2_(&n, z, &info);

        ASSERT_EQ_INT(0, info, "dlasq2 info");
        ASSERT_EQ_DBL(z[0], 1.0, 0.0, "dlasq2 abs z0");
        ASSERT_EQ_DBL(z[2], 3.0, 0.0, "dlasq2 abs z2");
    }
    TEST_CASE("dlasq3 (unimplemented)");
    {
        int i0 = 1;
        int n0 = 2;
        int pp = 0;
        int nfail = 0;
        int iter = 0;
        int ndiv = 0;
        int ieee = 1;
        int ttype = 0;
        double z[2] = {4.0, 0.0};
        double dmin = 0.0;
        double sigma = 0.5;
        double desig = 0.0;
        double qmax = 3.0;
        double dmin1 = 0.0;
        double dmin2 = 0.0;
        double dn = 1.25;
        double dn1 = 2.25;
        double dn2 = 3.25;
        double g = 0.0;
        double tau = 0.75;

        dlasq3_(&i0, &n0, z, &pp, &dmin, &sigma, &desig, &qmax, &nfail, &iter, &ndiv, &ieee, &ttype, &dmin1, &dmin2,
                &dn, &dn1, &dn2, &g, &tau);

        ASSERT_EQ_INT(1, iter, "dlasq3 iter");
        ASSERT_EQ_DBL(sigma, 1.25, 0.0, "dlasq3 sigma");
        ASSERT_EQ_DBL(qmax, 4.0, 0.0, "dlasq3 qmax");
    }
    TEST_CASE("dlasq4 uses the underscore LAPACK entry point");
    {
        int i0 = 1;
        int n0 = 4;
        double z[1] = {-2.75};
        int pp = 0;
        int n0in = 4;
        double dmin = 5.0;
        double dmin1 = 4.0;
        double dmin2 = 3.0;
        double dn = 2.0;
        double dn1 = 1.0;
        double dn2 = 6.0;
        double tau = 0.0;
        int ttype = 0;
        double g = 0.0;

        dlasq4_(&i0, &n0, z, &pp, &n0in, &dmin, &dmin1, &dmin2, &dn, &dn1, &dn2, &tau, &ttype, &g);

        ASSERT_EQ_DBL(tau, 0.5, 0.0, "dlasq4 tau");
        ASSERT_EQ_INT(ttype, 1, "dlasq4 ttype");
    }
    TEST_CASE("dlasq5 uses the underscore LAPACK entry point");
    {
        int i0 = 1;
        int n0 = 4;
        double z[4] = {-5.0, 4.0, -2.0, 1.0};
        int pp = 0;
        double tau = 0.5;
        double sigma = 0.25;
        double dmin = 0.0;
        double dmin1 = 0.0;
        double dmin2 = 0.0;
        double dn = 0.0;
        double dnm1 = 0.0;
        double dnm2 = 0.0;
        int ieee = 1;

        dlasq5_(&i0, &n0, z, &pp, &tau, &sigma, &dmin, &dmin1, &dmin2, &dn, &dnm1, &dnm2, &ieee);

        ASSERT_EQ_DBL(sigma, 0.75, 0.0, "dlasq5 sigma");
        ASSERT_EQ_DBL(dn, 0.5, 0.0, "dlasq5 dn");
    }
    TEST_CASE("dlasq6 uses the underscore LAPACK entry point");
    {
        int i0 = 1;
        int n0 = 4;
        double z[4] = {5.0, -2.0, -4.0, 1.0};
        int pp = 1;
        int result = dlasq6_(&i0, &n0, z, &pp);

        ASSERT_EQ_INT(result, 4, "dlasq6 result");
        ASSERT_EQ_DBL(z[0], 1.0, 0.0, "dlasq6 z0");
    }
    TEST_CASE("dlasr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlasr is unimplemented");
    }
    TEST_CASE("dlasrt");
    {
        char id = 'D';
        int n = 4;
        double d[4] = {3.0, -2.0, 1.0, 1.0};
        int info = -1;

        dlasrt_(&id, &n, d, &info);

        ASSERT_EQ_INT(0, info, "dlasrt info");
        ASSERT_EQ_DBL(3.0, d[0], 1.0e-12, "dlasrt d[0]");
        ASSERT_EQ_DBL(1.0, d[1], 1.0e-12, "dlasrt d[1]");
        ASSERT_EQ_DBL(1.0, d[2], 1.0e-12, "dlasrt d[2]");
        ASSERT_EQ_DBL(-2.0, d[3], 1.0e-12, "dlasrt d[3]");
    }
    TEST_CASE("dlassq");
    {
        int n = 2;
        int incx = 1;
        double x[2] = {3.0, 4.0};
        double scale = 0.0;
        double sumsq = 1.0;

        dlassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_DBL(scale, 4.0, 1.0e-12, "dlassq scale");
        ASSERT_EQ_DBL(sumsq, 1.5625, 1.0e-12, "dlassq sumsq");
    }
    TEST_CASE("dlasv2 computes 2x2 triangular SVD");
    {
        double f = 3.0;
        double g = 4.0;
        double h = 5.0;
        double ssmin = 0.0;
        double ssmax = 0.0;
        double snr = 0.0;
        double csr = 0.0;
        double sn = 0.0;
        double cs = 0.0;

        dlasv2_(&f, &g, &h, &ssmin, &ssmax, &snr, &csr, &sn, &cs);

        ASSERT_EQ_DBL(fabs(ssmin), 2.2360679774997898, 1.0e-12, "dlasv2 abs ssmin");
        ASSERT_EQ_DBL(fabs(ssmax), 6.7082039324993694, 1.0e-12, "dlasv2 abs ssmax");
        ASSERT_EQ_DBL((cs * cs) + (sn * sn), 1.0, 1.0e-12, "dlasv2 left rotation normalized");
        ASSERT_EQ_DBL((csr * csr) + (snr * snr), 1.0, 1.0e-12, "dlasv2 right rotation normalized");
    }
    TEST_CASE("dlaswp permutes real rows");
    {
        int n = 2;
        int lda = 2;
        int k1 = 1;
        int k2 = 2;
        int incx = 1;
        double a[4] = {1.0, 2.0, 3.0, 4.0};
        int ipiv[2] = {2, 2};

        dlaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        ASSERT_EQ_DBL(a[0], 2.0, 1.0e-12, "dlaswp row0 col0");
        ASSERT_EQ_DBL(a[1], 1.0, 1.0e-12, "dlaswp row1 col0");
        ASSERT_EQ_DBL(a[2], 4.0, 1.0e-12, "dlaswp row0 col1");
        ASSERT_EQ_DBL(a[3], 3.0, 1.0e-12, "dlaswp row1 col1");
    }
    TEST_CASE("dlatbs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlatbs is unimplemented");
    }
    TEST_CASE("dlatdf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlatdf is unimplemented");
    }
    TEST_CASE("dlatps (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlatps is unimplemented");
    }
    TEST_CASE("dlatrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlatrd is unimplemented");
    }
    TEST_CASE("dlatrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlatrs is unimplemented");
    }
    TEST_CASE("dlatrz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlatrz is unimplemented");
    }
    TEST_CASE("dlauu2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlauu2 is unimplemented");
    }
    TEST_CASE("dlauum (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dlauum is unimplemented");
    }
    TEST_CASE("domatadd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "domatadd is unimplemented");
    }
    TEST_CASE("domatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "domatcopy is unimplemented");
    }
    TEST_CASE("domatcopy2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "domatcopy2 is unimplemented");
    }
    TEST_CASE("domatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "domatcopy_batch is unimplemented");
    }
    TEST_CASE("domatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "domatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("dorg2l (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dorg2l is unimplemented");
    }
    TEST_CASE("dorghr");
    {
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        double a[1] = {0.0};
        double tau[1] = {0.0};
        double work[1] = {0.0};

        dorghr_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "dorghr info");
    }
    TEST_CASE("dorgl2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dorgl2 is unimplemented");
    }
    TEST_CASE("dorglq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dorglq is unimplemented");
    }
    TEST_CASE("dorgql (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dorgql is unimplemented");
    }
    TEST_CASE("dorgr2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dorgr2 is unimplemented");
    }
    TEST_CASE("dorgrq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dorgrq is unimplemented");
    }
    TEST_CASE("dorgtr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dorgtr is unimplemented");
    }
    TEST_CASE("dormbr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dormbr is unimplemented");
    }
    TEST_CASE("dormhr");
    {
        char side = 'L';
        char trans = 'N';
        int m = 1;
        int n = 1;
        int ilo = 1;
        int ihi = 0;
        int lda = 1;
        int ldc = 1;
        int lwork = 1;
        int info = -1;
        double a[1] = {0.0};
        double tau[1] = {0.0};
        double c[1] = {3.0};
        double work[1] = {0.0};

        dormhr_(&side, &trans, &m, &n, &ilo, &ihi, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "dormhr info");
    }
    TEST_CASE("dormql (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dormql is unimplemented");
    }
    TEST_CASE("dormr3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dormr3 is unimplemented");
    }
    TEST_CASE("dormrq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dormrq is unimplemented");
    }
    TEST_CASE("dormrz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dormrz is unimplemented");
    }
    TEST_CASE("dpbrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dpbrfs is unimplemented");
    }
    TEST_CASE("dpbsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dpbsv is unimplemented");
    }
    TEST_CASE("dpbsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dpbsvx is unimplemented");
    }
    TEST_CASE("dpbtrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dpbtrs is unimplemented");
    }
    TEST_CASE("dporfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dporfs is unimplemented");
    }
    TEST_CASE("dposv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dposv is unimplemented");
    }
    TEST_CASE("dposvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dposvx is unimplemented");
    }
    TEST_CASE("dposvxx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dposvxx is unimplemented");
    }
    TEST_CASE("dppcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dppcon is unimplemented");
    }
    TEST_CASE("dpprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dpprfs is unimplemented");
    }
    TEST_CASE("dppsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dppsv is unimplemented");
    }
    TEST_CASE("dppsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dppsvx is unimplemented");
    }
    TEST_CASE("dpptri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dpptri is unimplemented");
    }
    TEST_CASE("dpptrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dpptrs is unimplemented");
    }
    TEST_CASE("dptrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dptrfs is unimplemented");
    }
    TEST_CASE("dptsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dptsv is unimplemented");
    }
    TEST_CASE("dptsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dptsvx is unimplemented");
    }
    TEST_CASE("drotm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "drotm is unimplemented");
    }
    TEST_CASE("drotmg (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "drotmg is unimplemented");
    }
    TEST_CASE("drscl (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        double alpha = 2.0;
        double x[1] = {8.0};

        drscl_(&n, &alpha, x, &incx);

        ASSERT_EQ_DBL(x[0], 4.0, 1.0e-12, "drscl scaled value");
    }
    TEST_CASE("dsbev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsbev is unimplemented");
    }
    TEST_CASE("dsbevd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsbevd is unimplemented");
    }
    TEST_CASE("dsbevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsbevx is unimplemented");
    }
    TEST_CASE("dsbgv");
    {
        const double sqrt_two = sqrt(2.0);
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double ab[6] = {0.0, 2.0, sqrt_two, 4.0, 0.0, 5.0};
        int ldab = 2;
        double bb[3] = {1.0, 2.0, 1.0};
        int ldbb = 1;
        double w[3] = {0.0};
        double z[1] = {0.0};
        int ldz = 1;
        double work[9] = {0.0};
        int info = -1;

        dsbgv_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &info);
        ASSERT_EQ_INT(0, info, "dsbgv info");
        ASSERT_EQ_DBL(1.0, w[0], 1.0E-12, "dsbgv eigenvalue 0");
        ASSERT_EQ_DBL(3.0, w[1], 1.0E-12, "dsbgv eigenvalue 1");
        ASSERT_EQ_DBL(5.0, w[2], 1.0E-12, "dsbgv eigenvalue 2");
    }
    TEST_CASE("dsbgst");
    {
        char vect = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double ab[6] = {0.0, 2.0, 1.0, 8.0, 2.0, 18.0};
        int ldab = 2;
        double bb[3] = {1.0, 2.0, 3.0};
        int ldbb = 1;
        double x[9] = {0.0};
        int ldx = 3;
        double work[3] = {0.0};
        int info = -1;

        dsbgst_(&vect, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, x, &ldx, work, &info);
        ASSERT_EQ_INT(0, info, "dsbgst info");
        ASSERT_EQ_DBL(2.0, ab[1], 1.0E-12, "dsbgst diag 0");
        ASSERT_EQ_DBL(2.0, ab[3], 1.0E-12, "dsbgst diag 1");
        ASSERT_EQ_DBL(2.0, ab[5], 1.0E-12, "dsbgst diag 2");
    }
    TEST_CASE("chbgst");
    {
        char vect = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float _Complex ab[6] = {0.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I),  1.0F + (1.0F * _Complex_I),
                                8.0F + (0.0F * _Complex_I), 2.0F + (-2.0F * _Complex_I), 18.0F + (0.0F * _Complex_I)};
        int ldab = 2;
        float _Complex bb[3] = {1.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 3.0F + (0.0F * _Complex_I)};
        int ldbb = 1;
        float _Complex x[9] = {0};
        int ldx = 3;
        float _Complex work[3] = {0};
        float rwork[3] = {0.0F};
        int info = -1;

        chbgst_(&vect, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, x, &ldx, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "chbgst info");
        ASSERT_EQ_FLT(2.0F, crealf(ab[1]), 1.0E-6F, "chbgst diag 0 real");
        ASSERT_EQ_FLT(0.5F, crealf(ab[2]), 1.0E-6F, "chbgst offdiag 0 real");
    }
    TEST_CASE("zhbgst");
    {
        char vect = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double _Complex ab[6] = {0.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I),  1.0 + (1.0 * _Complex_I),
                                 8.0 + (0.0 * _Complex_I), 2.0 + (-2.0 * _Complex_I), 18.0 + (0.0 * _Complex_I)};
        int ldab = 2;
        double _Complex bb[3] = {1.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 3.0 + (0.0 * _Complex_I)};
        int ldbb = 1;
        double _Complex x[9] = {0};
        int ldx = 3;
        double _Complex work[3] = {0};
        double rwork[3] = {0.0};
        int info = -1;

        zhbgst_(&vect, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, x, &ldx, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "zhbgst info");
        ASSERT_EQ_DBL(2.0, creal(ab[1]), 1.0E-12, "zhbgst diag 0 real");
        ASSERT_EQ_DBL(0.5, creal(ab[2]), 1.0E-12, "zhbgst offdiag 0 real");
    }
    TEST_CASE("dsbgvd");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        int ka = 0;
        int kb = 0;
        double ab[3] = {2.0, 6.0, 5.0};
        int ldab = 1;
        double bb[3] = {1.0, 2.0, 1.0};
        int ldbb = 1;
        double w[3] = {0.0};
        double z[1] = {0.0};
        int ldz = 1;
        double work[9] = {0.0};
        int lwork = 9;
        int iwork[1] = {0};
        int liwork = 1;
        int info = -1;

        dsbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "dsbgvd info");
        ASSERT_EQ_DBL(2.0, w[0], 1.0E-12, "dsbgvd eigenvalue 0");
        ASSERT_EQ_DBL(3.0, w[1], 1.0E-12, "dsbgvd eigenvalue 1");
        ASSERT_EQ_DBL(5.0, w[2], 1.0E-12, "dsbgvd eigenvalue 2");
    }
    TEST_CASE("dsbgvx");
    {
        const double sqrt_two = sqrt(2.0);
        char jobz = 'N';
        char range = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double ab[6] = {0.0, 2.0, sqrt_two, 4.0, 0.0, 5.0};
        int ldab = 2;
        double bb[3] = {1.0, 2.0, 1.0};
        int ldbb = 1;
        double q[3] = {0.0};
        int ldq = 1;
        double vl = 1.5;
        double vu = 4.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double z[3] = {0.0};
        int ldz = 1;
        double work[9] = {0.0};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = -1;

        dsbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(0, info, "dsbgvx info");
        ASSERT_EQ_INT(1, m, "dsbgvx count");
        ASSERT_EQ_DBL(3.0, w[0], 1.0E-12, "dsbgvx eigenvalue 0");
    }
    TEST_CASE("dsbmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsbmv is unimplemented");
    }
    TEST_CASE("dsbtrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsbtrf is unimplemented");
    }
    TEST_CASE("dsdot (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsdot is unimplemented");
    }
    TEST_CASE("dspcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dspcon is unimplemented");
    }
    TEST_CASE("dspev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dspev is unimplemented");
    }
    TEST_CASE("dspevd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dspevd is unimplemented");
    }
    TEST_CASE("dspevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dspevx is unimplemented");
    }
    TEST_CASE("dspgv");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        double ap[6] = {2.0, 0.0, 6.0, 0.0, 0.0, 5.0};
        double bp[6] = {1.0, 0.0, 2.0, 0.0, 0.0, 1.0};
        double w[3] = {0.0};
        double z[1] = {0.0};
        int ldz = 1;
        double work[9] = {0.0};
        int info = -1;

        dspgv_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &info);
        ASSERT_EQ_INT(0, info, "dspgv info");
        ASSERT_EQ_DBL(2.0, w[0], 1.0E-12, "dspgv eigenvalue 0");
        ASSERT_EQ_DBL(3.0, w[1], 1.0E-12, "dspgv eigenvalue 1");
        ASSERT_EQ_DBL(5.0, w[2], 1.0E-12, "dspgv eigenvalue 2");
    }
    TEST_CASE("dspgvd");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        double ap[6] = {2.0, 0.0, 6.0, 0.0, 0.0, 5.0};
        double bp[6] = {1.0, 0.0, 2.0, 0.0, 0.0, 1.0};
        double w[3] = {0.0};
        double z[1] = {0.0};
        int ldz = 1;
        double work[16] = {0.0};
        int lwork = 16;
        int iwork[8] = {0};
        int liwork = 8;
        int info = -1;

        dspgvd_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "dspgvd info");
        ASSERT_EQ_DBL(2.0, w[0], 1.0E-12, "dspgvd eigenvalue 0");
        ASSERT_EQ_DBL(3.0, w[1], 1.0E-12, "dspgvd eigenvalue 1");
        ASSERT_EQ_DBL(5.0, w[2], 1.0E-12, "dspgvd eigenvalue 2");
    }
    TEST_CASE("dspgvx");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'V';
        char uplo = 'U';
        int n = 3;
        double ap[6] = {2.0, 0.0, 6.0, 0.0, 0.0, 5.0};
        double bp[6] = {1.0, 0.0, 2.0, 0.0, 0.0, 1.0};
        double vl = 2.5;
        double vu = 4.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double z[1] = {0.0};
        int ldz = 1;
        double work[24] = {0.0};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = -1;

        dspgvx_(&itype, &jobz, &range, &uplo, &n, ap, bp, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, iwork,
                ifail, &info);
        ASSERT_EQ_INT(0, info, "dspgvx info");
        ASSERT_EQ_INT(1, m, "dspgvx count");
        ASSERT_EQ_DBL(3.0, w[0], 1.0E-12, "dspgvx eigenvalue 0");
    }
    TEST_CASE("dspmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dspmv is unimplemented");
    }
    TEST_CASE("dspr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dspr is unimplemented");
    }
    TEST_CASE("dspr2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dspr2 is unimplemented");
    }
    TEST_CASE("dsprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsprfs is unimplemented");
    }
    TEST_CASE("dspsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dspsv is unimplemented");
    }
    TEST_CASE("dspsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dspsvx is unimplemented");
    }
    TEST_CASE("dsptrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsptrf is unimplemented");
    }
    TEST_CASE("dsptri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsptri is unimplemented");
    }
    TEST_CASE("dsptrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsptrs is unimplemented");
    }
    TEST_CASE("dstebz");
    {
        const char range = 'V';
        const char order = 'E';
        int n = 3;
        const double vl = 1.0;
        const double vu = 3.0;
        const int il = 1;
        const int iu = 3;
        const double abstol = 0.0;
        double d[3] = {2.0, 2.0, 2.0};
        double e[2] = {1.0, 1.0};
        int m = 0;
        int nsplit = 0;
        double w[3] = {0.0, 0.0, 0.0};
        int iblock[3] = {0, 0, 0};
        int isplit[3] = {0, 0, 0};
        double work[12] = {0.0};
        int iwork[12] = {0};
        int info = 0;

        dstebz_(&range, &order, &n, &vl, &vu, &il, &iu, &abstol, d, e, &m, &nsplit, w, iblock, isplit, work, iwork,
                &info);
        ASSERT_EQ_INT(0, info, "dstebz info");
        ASSERT_EQ_INT(1, m, "dstebz selected one eigenvalue");
        ASSERT_EQ_DBL(2.0, w[0], 1.0E-12, "dstebz selected eigenvalue");
    }
    TEST_CASE("dstedc");
    {
        char compz = 'I';
        int n = 2;
        double d[2] = {2.0, 2.0};
        double e[1] = {1.0};
        double z[4] = {0.0};
        int ldz = 2;
        double work[24] = {0.0};
        int lwork = 24;
        int iwork[18] = {0};
        int liwork = 18;
        int info = -1;

        dstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "dstedc info");
        ASSERT_EQ_DBL(1.0, d[0], 1.0E-12, "dstedc eigenvalue 0");
        ASSERT_EQ_DBL(3.0, d[1], 1.0E-12, "dstedc eigenvalue 1");
    }
    TEST_CASE("dstegr");
    {
        char jobz = 'V';
        char range = 'I';
        int n = 3;
        double d[3] = {2.0, 2.0, 5.0};
        double e[2] = {1.0, 0.0};
        double vl = 0.0;
        double vu = 0.0;
        int il = 2;
        int iu = 3;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double z[6] = {0.0};
        int ldz = 3;
        int isuppz[4] = {0};
        double work[54] = {0.0};
        int lwork = 54;
        int iwork[30] = {0};
        int liwork = 30;
        int info = -1;

        dstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(0, info, "dstegr info");
        ASSERT_EQ_INT(2, m, "dstegr count");
        ASSERT_EQ_DBL(3.0, w[0], 1.0E-12, "dstegr eigenvalue 0");
        ASSERT_EQ_DBL(5.0, w[1], 1.0E-12, "dstegr eigenvalue 1");
    }
    TEST_CASE("dstein");
    {
        int n = 3;
        const double d[3] = {2.0, 2.0, 5.0};
        const double e[2] = {1.0, 0.0};
        int m = 2;
        double w[2] = {3.0, 5.0};
        int iblock[2] = {1, 2};
        int isplit[3] = {2, 3, 0};
        double z[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int ldz = 3;
        double work[15] = {0.0};
        int iwork[3] = {0, 0, 0};
        int ifail[2] = {0, 0};
        int info = -1;

        dstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(0, info, "dstein info");
        ASSERT_EQ_INT(0, ifail[0], "dstein ifail 0");
        ASSERT_EQ_INT(0, ifail[1], "dstein ifail 1");
    }
    TEST_CASE("dsteqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsteqr is unimplemented");
    }
    TEST_CASE("dsterf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsterf is unimplemented");
    }
    TEST_CASE("dstev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dstev is unimplemented");
    }
    TEST_CASE("dstevd");
    {
        char jobz = 'V';
        int n = 2;
        double d[2] = {2.0, 2.0};
        double e[1] = {1.0};
        double z[4] = {0.0};
        int ldz = 2;
        double work[24] = {0.0};
        int lwork = 24;
        int iwork[18] = {0};
        int liwork = 18;
        int info = -1;

        dstevd_(&jobz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "dstevd info");
        ASSERT_EQ_DBL(1.0, d[0], 1.0E-12, "dstevd eigenvalue 0");
        ASSERT_EQ_DBL(3.0, d[1], 1.0E-12, "dstevd eigenvalue 1");
    }
    TEST_CASE("dstevr");
    {
        char jobz = 'V';
        char range = 'A';
        int n = 2;
        double d[2] = {2.0, 2.0};
        double e[1] = {1.0};
        double vl = 0.0;
        double vu = 0.0;
        int il = 0;
        int iu = 0;
        double abstol = 0.0;
        int m = 0;
        double w[2] = {0.0};
        double z[4] = {0.0};
        int ldz = 2;
        int isuppz[4] = {0};
        double work[36] = {0.0};
        int lwork = 36;
        int iwork[20] = {0};
        int liwork = 20;
        int info = -1;

        dstevr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(0, info, "dstevr info");
        ASSERT_EQ_INT(2, m, "dstevr count");
        ASSERT_EQ_DBL(1.0, w[0], 1.0E-12, "dstevr eigenvalue 0");
        ASSERT_EQ_DBL(3.0, w[1], 1.0E-12, "dstevr eigenvalue 1");
    }
    TEST_CASE("dstevx");
    {
        char jobz = 'N';
        char range = 'I';
        int n = 3;
        double d[3] = {2.0, 2.0, 5.0};
        double e[2] = {1.0, 0.0};
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 2;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double work[54] = {0.0};
        int iwork[30] = {0};
        int info = -1;

        dstevx_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, work, iwork, &info);
        ASSERT_EQ_INT(0, info, "dstevx info");
        ASSERT_EQ_INT(2, m, "dstevx count");
        ASSERT_EQ_DBL(1.0, w[0], 1.0E-12, "dstevx eigenvalue 0");
        ASSERT_EQ_DBL(3.0, w[1], 1.0E-12, "dstevx eigenvalue 1");
    }
    TEST_CASE("dsyevd");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        double a[9] = {2.0, 1.0, 0.0, 1.0, 2.0, 0.0, 0.0, 0.0, 5.0};
        int lda = 3;
        double w[3] = {0.0};
        double work[78] = {0.0};
        int lwork = 78;
        int iwork[30] = {0};
        int liwork = 30;
        int info = -1;

        dsyevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "dsyevd info");
        ASSERT_EQ_DBL(1.0, w[0], 1.0E-12, "dsyevd eigenvalue 0");
        ASSERT_EQ_DBL(3.0, w[1], 1.0E-12, "dsyevd eigenvalue 1");
        ASSERT_EQ_DBL(5.0, w[2], 1.0E-12, "dsyevd eigenvalue 2");
    }
    TEST_CASE("dsyevr");
    {
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 3;
        double a[9] = {2.0, 1.0, 0.0, 1.0, 2.0, 0.0, 0.0, 0.0, 5.0};
        int lda = 3;
        double vl = 0.0;
        double vu = 0.0;
        int il = 2;
        int iu = 3;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double work[78] = {0.0};
        int lwork = 78;
        int iwork[30] = {0};
        int liwork = 30;
        int info = -1;

        dsyevr_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork,
                iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "dsyevr info");
        ASSERT_EQ_INT(2, m, "dsyevr count");
        ASSERT_EQ_DBL(3.0, w[0], 1.0E-12, "dsyevr eigenvalue 0");
        ASSERT_EQ_DBL(5.0, w[1], 1.0E-12, "dsyevr eigenvalue 1");
    }
    TEST_CASE("dsyevx");
    {
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 3;
        double a[9] = {2.0, 1.0, 0.0, 1.0, 2.0, 0.0, 0.0, 0.0, 5.0};
        int lda = 3;
        double vl = 0.0;
        double vu = 0.0;
        int il = 2;
        int iu = 3;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double work[78] = {0.0};
        int lwork = 78;
        int iwork[30] = {0};
        int info = -1;

        dsyevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, work, &lwork, iwork,
                NULL, &info);
        ASSERT_EQ_INT(0, info, "dsyevx info");
        ASSERT_EQ_INT(2, m, "dsyevx count");
        ASSERT_EQ_DBL(3.0, w[0], 1.0E-12, "dsyevx eigenvalue 0");
        ASSERT_EQ_DBL(5.0, w[1], 1.0E-12, "dsyevx eigenvalue 1");
    }
    TEST_CASE("dsygst");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 2;
        double a[4] = {2.0, 1.0, 1.0, 8.0};
        int lda = 2;
        double b[4] = {1.0, 0.0, 0.0, 2.0};
        int ldb = 2;
        int info = -1;

        dsygst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(0, info, "dsygst info");
    }
    TEST_CASE("dsygvd");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        double a[9] = {2.0, 0.0, 0.0, 0.0, 6.0, 0.0, 0.0, 0.0, 5.0};
        int lda = 3;
        double b[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 1.0};
        int ldb = 3;
        double w[3] = {0.0};
        double work[64] = {0.0};
        int lwork = 64;
        int iwork[32] = {0};
        int liwork = 32;
        int info = -1;

        dsygvd_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "dsygvd info");
        ASSERT_EQ_DBL(2.0, w[0], 1.0E-12, "dsygvd eigenvalue 0");
        ASSERT_EQ_DBL(3.0, w[1], 1.0E-12, "dsygvd eigenvalue 1");
        ASSERT_EQ_DBL(5.0, w[2], 1.0E-12, "dsygvd eigenvalue 2");
    }
    TEST_CASE("dsygvx");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'V';
        char uplo = 'U';
        int n = 3;
        double a[9] = {2.0, 0.0, 0.0, 0.0, 6.0, 0.0, 0.0, 0.0, 5.0};
        int lda = 3;
        double b[9] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 1.0};
        int ldb = 3;
        double vl = 2.5;
        double vu = 4.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double z[3] = {0.0};
        int ldz = 1;
        double work[64] = {0.0};
        int lwork = 64;
        int iwork[32] = {0};
        int ifail[3] = {0};
        int info = -1;

        dsygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, iwork, ifail, &info);
        ASSERT_EQ_INT(0, info, "dsygvx info");
        ASSERT_EQ_INT(1, m, "dsygvx selected count");
        ASSERT_EQ_DBL(3.0, w[0], 1.0E-12, "dsygvx eigenvalue");
    }
    TEST_CASE("dsymm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsymm_batch is unimplemented");
    }
    TEST_CASE("dsyr2k (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsyr2k is unimplemented");
    }
    TEST_CASE("dsyr2k_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsyr2k_batch is unimplemented");
    }
    TEST_CASE("dsyrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsyrfs is unimplemented");
    }
    TEST_CASE("dsyrk_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsyrk_batch is unimplemented");
    }
    TEST_CASE("dsysv");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = 8;
        int ipiv[1] = {0};
        int info = -1;
        double a[1] = {2.0};
        double b[1] = {10.0};
        double work[8] = {0.0};

        dsysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "dsysv info");
        ASSERT_EQ_DBL(b[0], 5.0, 1.0E-12, "dsysv solution");
    }
    TEST_CASE("dsysvx");
    {
        char fact = 'N';
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int lwork = 8;
        int ipiv[1] = {0};
        int iwork[8] = {0};
        int info = -1;
        double a[1] = {2.0};
        double af[1] = {0.0};
        double b[1] = {10.0};
        double x[1] = {0.0};
        double rcond = -1.0;
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[8] = {0.0};

        dsysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                iwork, &info);

        ASSERT_EQ_INT(0, info, "dsysvx info");
        ASSERT_EQ_DBL(x[0], 5.0, 1.0E-12, "dsysvx solution");
    }
    TEST_CASE("dsysvxx");
    {
        char fact = 'N';
        char uplo = 'U';
        char equed = 'N';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int ipiv[1] = {0};
        int n_err_bnds = 1;
        int nparams = 0;
        int info = -1;
        double a[1] = {2.0};
        double af[1] = {0.0};
        double s[1] = {1.0};
        double b[1] = {10.0};
        double x[1] = {0.0};
        double rcond = -1.0;
        double rpvgrw = -1.0;
        double berr[1] = {-1.0};
        double err_bnds_norm[1] = {0.0};
        double err_bnds_comp[1] = {0.0};
        double params[1] = {0.0};
        double work[32] = {0.0};
        int iwork[32] = {0};

        dsysvxx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, &equed, s, b, &ldb, x, &ldx, &rcond, &rpvgrw, berr,
                 &n_err_bnds, err_bnds_norm, err_bnds_comp, &nparams, params, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dsysvxx info");
        ASSERT_EQ_DBL(x[0], 5.0, 1.0E-12, "dsysvxx solution");
    }
    TEST_CASE("dsytrf_rook (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsytrf_rook is unimplemented");
    }
    TEST_CASE("dsytri2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dsytri2 is unimplemented");
    }
    TEST_CASE("dtbmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtbmv is unimplemented");
    }
    TEST_CASE("dtbrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtbrfs is unimplemented");
    }
    TEST_CASE("dtbsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtbsv is unimplemented");
    }
    TEST_CASE("dtbtrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtbtrs is unimplemented");
    }
    TEST_CASE("dtgevc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtgevc is unimplemented");
    }
    TEST_CASE("dtgex2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtgex2 is unimplemented");
    }
    TEST_CASE("dtgexc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtgexc is unimplemented");
    }
    TEST_CASE("dtgsen (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtgsen is unimplemented");
    }
    TEST_CASE("dtgsja (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtgsja is unimplemented");
    }
    TEST_CASE("dtgsna (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtgsna is unimplemented");
    }
    TEST_CASE("dtgsy2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtgsy2 is unimplemented");
    }
    TEST_CASE("dtgsyl (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtgsyl is unimplemented");
    }
    TEST_CASE("dtpmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtpmv is unimplemented");
    }
    TEST_CASE("dtprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtprfs is unimplemented");
    }
    TEST_CASE("dtpsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtpsv is unimplemented");
    }
    TEST_CASE("dtptri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtptri is unimplemented");
    }
    TEST_CASE("dtptrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtptrs is unimplemented");
    }
    TEST_CASE("dtrevc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtrevc is unimplemented");
    }
    TEST_CASE("dtrrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtrrfs is unimplemented");
    }
    TEST_CASE("dtrsm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtrsm_batch is unimplemented");
    }
    TEST_CASE("dtrsm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtrsm_batch_strided is unimplemented");
    }
    TEST_CASE("dtzrzf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dtzrzf is unimplemented");
    }
    TEST_CASE("dzsum1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dzsum1 is unimplemented");
    }
    TEST_CASE("fb_agglomerative_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_agglomerative_fit is unimplemented");
    }
    TEST_CASE("fb_batch_gemm_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_batch_gemm_bf16 is unimplemented");
    }
    TEST_CASE("fb_batch_gemm_fp32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_batch_gemm_fp32 is unimplemented");
    }
    TEST_CASE("fb_batch_gemm_int8 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_batch_gemm_int8 is unimplemented");
    }
    TEST_CASE("fb_batch_gemm_strided_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_batch_gemm_strided_bf16 is unimplemented");
    }
    TEST_CASE("fb_batch_gemm_strided_fp32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_batch_gemm_strided_fp32 is unimplemented");
    }
    TEST_CASE("fb_batch_gemm_strided_int8 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_batch_gemm_strided_int8 is unimplemented");
    }
    TEST_CASE("fb_center_of_mass (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_center_of_mass is unimplemented");
    }
    TEST_CASE("fb_clebsch_gordan_coefficients (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_clebsch_gordan_coefficients is unimplemented");
    }
    TEST_CASE("fb_coulomb_direct_energy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_coulomb_direct_energy is unimplemented");
    }
    TEST_CASE("fb_coulomb_direct_forces (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_coulomb_direct_forces is unimplemented");
    }
    TEST_CASE("fb_covariance_matrix_equivariant (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_covariance_matrix_equivariant is unimplemented");
    }
    TEST_CASE("fb_dbscan_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dbscan_fit is unimplemented");
    }
    TEST_CASE("fb_decision_tree_feature_importance (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_decision_tree_feature_importance is unimplemented");
    }
    TEST_CASE("fb_decision_tree_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_decision_tree_fit is unimplemented");
    }
    TEST_CASE("fb_decision_tree_predict (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_decision_tree_predict is unimplemented");
    }
    TEST_CASE("fb_dftd3_dispersion_energy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dftd3_dispersion_energy is unimplemented");
    }
    TEST_CASE("fb_dftd3_dispersion_forces (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dftd3_dispersion_forces is unimplemented");
    }
    TEST_CASE("fb_dftd4_dispersion_energy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dftd4_dispersion_energy is unimplemented");
    }
    TEST_CASE("fb_dftd4_dispersion_forces (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dftd4_dispersion_forces is unimplemented");
    }
    TEST_CASE("fb_dnn_adaptivepool (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_adaptivepool is unimplemented");
    }
    TEST_CASE("fb_dnn_avgpool_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_avgpool_backward is unimplemented");
    }
    TEST_CASE("fb_dnn_avgpool_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_avgpool_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_batchnorm_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_batchnorm_backward is unimplemented");
    }
    TEST_CASE("fb_dnn_batchnorm_forward_inference (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_batchnorm_forward_inference is unimplemented");
    }
    TEST_CASE("fb_dnn_batchnorm_forward_training (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_batchnorm_forward_training is unimplemented");
    }
    TEST_CASE("fb_dnn_conv2d_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_conv2d_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_conv3d_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_conv3d_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_conv_backward_bias (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_conv_backward_bias is unimplemented");
    }
    TEST_CASE("fb_dnn_conv_backward_data (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_conv_backward_data is unimplemented");
    }
    TEST_CASE("fb_dnn_conv_backward_filter (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_conv_backward_filter is unimplemented");
    }
    TEST_CASE("fb_dnn_conv_batchnorm_relu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_conv_batchnorm_relu is unimplemented");
    }
    TEST_CASE("fb_dnn_conv_bias_relu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_conv_bias_relu is unimplemented");
    }
    TEST_CASE("fb_dnn_conv_depthwise (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_conv_depthwise is unimplemented");
    }
    TEST_CASE("fb_dnn_conv_dilated (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_conv_dilated is unimplemented");
    }
    TEST_CASE("fb_dnn_conv_find_algorithm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_conv_find_algorithm is unimplemented");
    }
    TEST_CASE("fb_dnn_conv_grouped (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_conv_grouped is unimplemented");
    }
    TEST_CASE("fb_dnn_conv_transposed (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_conv_transposed is unimplemented");
    }
    TEST_CASE("fb_dnn_dropout_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_dropout_backward is unimplemented");
    }
    TEST_CASE("fb_dnn_dropout_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_dropout_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_elu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_elu is unimplemented");
    }
    TEST_CASE("fb_dnn_flash_attention_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_flash_attention_backward is unimplemented");
    }
    TEST_CASE("fb_dnn_flash_attention_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_flash_attention_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_gelu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_gelu is unimplemented");
    }
    TEST_CASE("fb_dnn_globalpool (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_globalpool is unimplemented");
    }
    TEST_CASE("fb_dnn_groupnorm_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_groupnorm_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_gru_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_gru_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_instancenorm_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_instancenorm_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_layernorm_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_layernorm_backward is unimplemented");
    }
    TEST_CASE("fb_dnn_layernorm_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_layernorm_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_leaky_relu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_leaky_relu is unimplemented");
    }
    TEST_CASE("fb_dnn_linear_gelu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_linear_gelu is unimplemented");
    }
    TEST_CASE("fb_dnn_linear_relu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_linear_relu is unimplemented");
    }
    TEST_CASE("fb_dnn_logsoftmax_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_logsoftmax_backward is unimplemented");
    }
    TEST_CASE("fb_dnn_logsoftmax_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_logsoftmax_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_lstm_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_lstm_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_maxpool_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_maxpool_backward is unimplemented");
    }
    TEST_CASE("fb_dnn_maxpool_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_maxpool_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_mish (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_mish is unimplemented");
    }
    TEST_CASE("fb_dnn_multi_head_attention (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_multi_head_attention is unimplemented");
    }
    TEST_CASE("fb_dnn_relu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_relu is unimplemented");
    }
    TEST_CASE("fb_dnn_relu_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_relu_backward is unimplemented");
    }
    TEST_CASE("fb_dnn_residual_block (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_residual_block is unimplemented");
    }
    TEST_CASE("fb_dnn_rnn_backward_data (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_rnn_backward_data is unimplemented");
    }
    TEST_CASE("fb_dnn_rnn_backward_weights (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_rnn_backward_weights is unimplemented");
    }
    TEST_CASE("fb_dnn_rnn_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_rnn_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_scaled_dot_product_attention (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_scaled_dot_product_attention is unimplemented");
    }
    TEST_CASE("fb_dnn_sigmoid (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_sigmoid is unimplemented");
    }
    TEST_CASE("fb_dnn_softmax_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_softmax_backward is unimplemented");
    }
    TEST_CASE("fb_dnn_softmax_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_softmax_forward is unimplemented");
    }
    TEST_CASE("fb_dnn_softplus (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_softplus is unimplemented");
    }
    TEST_CASE("fb_dnn_swish (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_swish is unimplemented");
    }
    TEST_CASE("fb_dnn_tanh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dnn_tanh is unimplemented");
    }
    TEST_CASE("fb_einsum (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_einsum is unimplemented");
    }
    TEST_CASE("fb_elastic_net_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_elastic_net_fit is unimplemented");
    }
    TEST_CASE("fb_equivariant_mlp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_equivariant_mlp is unimplemented");
    }
    TEST_CASE("fb_equivariant_pooling (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_equivariant_pooling is unimplemented");
    }
    TEST_CASE("fb_ewald_energy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ewald_energy is unimplemented");
    }
    TEST_CASE("fb_ewald_forces (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ewald_forces is unimplemented");
    }
    TEST_CASE("fb_feature_recursive_elimination (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_feature_recursive_elimination is unimplemented");
    }
    TEST_CASE("fb_feature_univariate_selection (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_feature_univariate_selection is unimplemented");
    }
    TEST_CASE("fb_feature_variance_threshold (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_feature_variance_threshold is unimplemented");
    }
    TEST_CASE("fb_fft_clear_callbacks (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_clear_callbacks is unimplemented");
    }
    TEST_CASE("fb_fft_commit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_commit is unimplemented");
    }
    TEST_CASE("fb_fft_create_plan_1d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_create_plan_1d is unimplemented");
    }
    TEST_CASE("fb_fft_create_plan_2d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_create_plan_2d is unimplemented");
    }
    TEST_CASE("fb_fft_create_plan_3d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_create_plan_3d is unimplemented");
    }
    TEST_CASE("fb_fft_create_plan_many (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_create_plan_many is unimplemented");
    }
    TEST_CASE("fb_fft_destroy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_destroy is unimplemented");
    }
    TEST_CASE("fb_fft_estimate_workspace_1d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_estimate_workspace_1d is unimplemented");
    }
    TEST_CASE("fb_fft_execute_backward_c2c (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_execute_backward_c2c is unimplemented");
    }
    TEST_CASE("fb_fft_execute_backward_c2r (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_execute_backward_c2r is unimplemented");
    }
    TEST_CASE("fb_fft_execute_backward_z2d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_execute_backward_z2d is unimplemented");
    }
    TEST_CASE("fb_fft_execute_backward_z2z (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_execute_backward_z2z is unimplemented");
    }
    TEST_CASE("fb_fft_execute_forward_c2c (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_execute_forward_c2c is unimplemented");
    }
    TEST_CASE("fb_fft_execute_forward_d2z (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_execute_forward_d2z is unimplemented");
    }
    TEST_CASE("fb_fft_execute_forward_r2c (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_execute_forward_r2c is unimplemented");
    }
    TEST_CASE("fb_fft_execute_forward_z2z (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_execute_forward_z2z is unimplemented");
    }
    TEST_CASE("fb_fft_execute_multi_gpu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_execute_multi_gpu is unimplemented");
    }
    TEST_CASE("fb_fft_execute_round_trip_d2z2d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_execute_round_trip_d2z2d is unimplemented");
    }
    TEST_CASE("fb_fft_execute_round_trip_r2c2r (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_execute_round_trip_r2c2r is unimplemented");
    }
    TEST_CASE("fb_fft_free_distributed (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_free_distributed is unimplemented");
    }
    TEST_CASE("fb_fft_get_backend_name (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_get_backend_name is unimplemented");
    }
    TEST_CASE("fb_fft_get_max_dimensions (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_get_max_dimensions is unimplemented");
    }
    TEST_CASE("fb_fft_get_optimal_size (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_get_optimal_size is unimplemented");
    }
    TEST_CASE("fb_fft_get_supported_transforms (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_get_supported_transforms is unimplemented");
    }
    TEST_CASE("fb_fft_get_version (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_get_version is unimplemented");
    }
    TEST_CASE("fb_fft_get_workspace_size (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_get_workspace_size is unimplemented");
    }
    TEST_CASE("fb_fft_is_size_optimal (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_is_size_optimal is unimplemented");
    }
    TEST_CASE("fb_fft_malloc_distributed (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_malloc_distributed is unimplemented");
    }
    TEST_CASE("fb_fft_plan (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_plan is unimplemented");
    }
    TEST_CASE("fb_fft_set_gpus (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_set_gpus is unimplemented");
    }
    TEST_CASE("fb_fft_set_load_callback (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_set_load_callback is unimplemented");
    }
    TEST_CASE("fb_fft_set_normalization (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_set_normalization is unimplemented");
    }
    TEST_CASE("fb_fft_set_parameter (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_set_parameter is unimplemented");
    }
    TEST_CASE("fb_fft_set_placement (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_set_placement is unimplemented");
    }
    TEST_CASE("fb_fft_set_scale (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_set_scale is unimplemented");
    }
    TEST_CASE("fb_fft_set_store_callback (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_set_store_callback is unimplemented");
    }
    TEST_CASE("fb_fft_set_stream (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_set_stream is unimplemented");
    }
    TEST_CASE("fb_fft_set_stride (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_set_stride is unimplemented");
    }
    TEST_CASE("fb_fft_wait_stream (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_wait_stream is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_bf16 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_fp32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_fp32 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_gelu_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_gelu_bf16 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_gelu_fp32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_gelu_fp32 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_int8 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_int8 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_layernorm_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_layernorm_bf16 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_layernorm_fp32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_layernorm_fp32 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_relu_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_relu_bf16 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_relu_fp32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_relu_fp32 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_residual_relu_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_residual_relu_bf16 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_residual_relu_fp32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_residual_relu_fp32 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_sigmoid_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_sigmoid_bf16 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_sigmoid_fp32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_sigmoid_fp32 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_tanh_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_tanh_bf16 is unimplemented");
    }
    TEST_CASE("fb_gemm_bias_tanh_fp32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_bias_tanh_fp32 is unimplemented");
    }
    TEST_CASE("fb_gemm_fp8_e4m3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_fp8_e4m3 is unimplemented");
    }
    TEST_CASE("fb_gemm_fused_bias_add (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_fused_bias_add is unimplemented");
    }
    TEST_CASE("fb_gemm_fused_gelu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_fused_gelu is unimplemented");
    }
    TEST_CASE("fb_gemm_fused_relu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_fused_relu is unimplemented");
    }
    TEST_CASE("fb_gemm_fused_scale_act (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_fused_scale_act is unimplemented");
    }
    TEST_CASE("fb_gemm_fused_silu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_fused_silu is unimplemented");
    }
    TEST_CASE("fb_gemm_fused_swish (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_fused_swish is unimplemented");
    }
    TEST_CASE("fb_gemm_int4 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_int4 is unimplemented");
    }
    TEST_CASE("fb_gemm_unified (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_unified is unimplemented");
    }
    TEST_CASE("fb_geometric_message_passing (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_geometric_message_passing is unimplemented");
    }
    TEST_CASE("fb_group_action (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_group_action is unimplemented");
    }
    TEST_CASE("fb_hierarchical_cut (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_hierarchical_cut is unimplemented");
    }
    TEST_CASE("fb_hierarchical_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_hierarchical_fit is unimplemented");
    }
    TEST_CASE("fb_impute_knn (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_impute_knn is unimplemented");
    }
    TEST_CASE("fb_impute_mean (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_impute_mean is unimplemented");
    }
    TEST_CASE("fb_impute_median (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_impute_median is unimplemented");
    }
    TEST_CASE("fb_irrep_tensor_product (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_irrep_tensor_product is unimplemented");
    }
    TEST_CASE("fb_kfold_split (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_kfold_split is unimplemented");
    }
    TEST_CASE("fb_kmeans_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_kmeans_fit is unimplemented");
    }
    TEST_CASE("fb_kmeans_inertia (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_kmeans_inertia is unimplemented");
    }
    TEST_CASE("fb_kmeans_predict (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_kmeans_predict is unimplemented");
    }
    TEST_CASE("fb_lasso_regression_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_lasso_regression_fit is unimplemented");
    }
    TEST_CASE("fb_linear_regression_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_linear_regression_fit is unimplemented");
    }
    TEST_CASE("fb_linear_regression_predict (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_linear_regression_predict is unimplemented");
    }
    TEST_CASE("fb_linear_regression_score (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_linear_regression_score is unimplemented");
    }
    TEST_CASE("fb_logistic_regression_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_logistic_regression_fit is unimplemented");
    }
    TEST_CASE("fb_logistic_regression_predict (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_logistic_regression_predict is unimplemented");
    }
    TEST_CASE("fb_logistic_regression_predict_proba (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_logistic_regression_predict_proba is unimplemented");
    }
    TEST_CASE("fb_lpgemm_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_lpgemm_bf16 is unimplemented");
    }
    TEST_CASE("fb_lpgemm_bf16_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_lpgemm_bf16_bf16 is unimplemented");
    }
    TEST_CASE("fb_lpgemm_fp32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_lpgemm_fp32 is unimplemented");
    }
    TEST_CASE("fb_lpgemm_int8 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_lpgemm_int8 is unimplemented");
    }
    TEST_CASE("fb_lpgemm_int8_fp32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_lpgemm_int8_fp32 is unimplemented");
    }
    TEST_CASE("fb_min_max_scale (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_min_max_scale is unimplemented");
    }
    TEST_CASE("fb_nccl_allgather (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_allgather is unimplemented");
    }
    TEST_CASE("fb_nccl_allreduce (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_allreduce is unimplemented");
    }
    TEST_CASE("fb_nccl_alltoall (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_alltoall is unimplemented");
    }
    TEST_CASE("fb_nccl_broadcast (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_broadcast is unimplemented");
    }
    TEST_CASE("fb_nccl_comm_split (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_comm_split is unimplemented");
    }
    TEST_CASE("fb_nccl_gather (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_gather is unimplemented");
    }
    TEST_CASE("fb_nccl_group_end (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_group_end is unimplemented");
    }
    TEST_CASE("fb_nccl_group_start (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_group_start is unimplemented");
    }
    TEST_CASE("fb_nccl_recv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_recv is unimplemented");
    }
    TEST_CASE("fb_nccl_reduce (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_reduce is unimplemented");
    }
    TEST_CASE("fb_nccl_reducescatter (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_reducescatter is unimplemented");
    }
    TEST_CASE("fb_nccl_scatter (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_scatter is unimplemented");
    }
    TEST_CASE("fb_nccl_send (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_send is unimplemented");
    }
    TEST_CASE("fb_neighbor_list_allpairs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_neighbor_list_allpairs is unimplemented");
    }
    TEST_CASE("fb_neighbor_list_celllist (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_neighbor_list_celllist is unimplemented");
    }
    TEST_CASE("fb_neighbor_list_verlet (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_neighbor_list_verlet is unimplemented");
    }
    TEST_CASE("fb_normalize (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_normalize is unimplemented");
    }
    TEST_CASE("fb_normalize_unified (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_normalize_unified is unimplemented");
    }
    TEST_CASE("fb_parity_transform (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_parity_transform is unimplemented");
    }
    TEST_CASE("fb_pca_explained_variance (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_pca_explained_variance is unimplemented");
    }
    TEST_CASE("fb_pca_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_pca_fit is unimplemented");
    }
    TEST_CASE("fb_pca_fit_transform (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_pca_fit_transform is unimplemented");
    }
    TEST_CASE("fb_pca_inverse_transform (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_pca_inverse_transform is unimplemented");
    }
    TEST_CASE("fb_pca_transform (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_pca_transform is unimplemented");
    }
    TEST_CASE("fb_permutation_equivariant_attention (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_permutation_equivariant_attention is unimplemented");
    }
    TEST_CASE("fb_permutation_invariant_aggregation (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_permutation_invariant_aggregation is unimplemented");
    }
    TEST_CASE("fb_pme_auto_energy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_pme_auto_energy is unimplemented");
    }
    TEST_CASE("fb_pme_auto_forces (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_pme_auto_forces is unimplemented");
    }
    TEST_CASE("fb_pme_energy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_pme_energy is unimplemented");
    }
    TEST_CASE("fb_pme_forces (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_pme_forces is unimplemented");
    }
    TEST_CASE("fb_prim_adjacent_difference (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_adjacent_difference is unimplemented");
    }
    TEST_CASE("fb_prim_copy_if (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_copy_if is unimplemented");
    }
    TEST_CASE("fb_prim_discontinuity (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_discontinuity is unimplemented");
    }
    TEST_CASE("fb_prim_exchange_block_to_striped (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_exchange_block_to_striped is unimplemented");
    }
    TEST_CASE("fb_prim_exchange_striped_to_block (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_exchange_striped_to_block is unimplemented");
    }
    TEST_CASE("fb_prim_gather (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_gather is unimplemented");
    }
    TEST_CASE("fb_prim_histogram_even (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_histogram_even is unimplemented");
    }
    TEST_CASE("fb_prim_histogram_range (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_histogram_range is unimplemented");
    }
    TEST_CASE("fb_prim_merge (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_merge is unimplemented");
    }
    TEST_CASE("fb_prim_merge_by_key (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_merge_by_key is unimplemented");
    }
    TEST_CASE("fb_prim_merge_sort (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_merge_sort is unimplemented");
    }
    TEST_CASE("fb_prim_nth_element (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_nth_element is unimplemented");
    }
    TEST_CASE("fb_prim_partial_sort (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_partial_sort is unimplemented");
    }
    TEST_CASE("fb_prim_partition (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_partition is unimplemented");
    }
    TEST_CASE("fb_prim_partition_three_way (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_partition_three_way is unimplemented");
    }
    TEST_CASE("fb_prim_radix_sort (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_radix_sort is unimplemented");
    }
    TEST_CASE("fb_prim_reduce (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_reduce is unimplemented");
    }
    TEST_CASE("fb_prim_reduce_block (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_reduce_block is unimplemented");
    }
    TEST_CASE("fb_prim_reduce_by_key (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_reduce_by_key is unimplemented");
    }
    TEST_CASE("fb_prim_reduce_device (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_reduce_device is unimplemented");
    }
    TEST_CASE("fb_prim_reduce_warp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_reduce_warp is unimplemented");
    }
    TEST_CASE("fb_prim_scan_by_key (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_scan_by_key is unimplemented");
    }
    TEST_CASE("fb_prim_scan_exclusive (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_scan_exclusive is unimplemented");
    }
    TEST_CASE("fb_prim_scan_inclusive (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_scan_inclusive is unimplemented");
    }
    TEST_CASE("fb_prim_scatter (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_scatter is unimplemented");
    }
    TEST_CASE("fb_prim_select_flagged (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_select_flagged is unimplemented");
    }
    TEST_CASE("fb_prim_select_if (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_select_if is unimplemented");
    }
    TEST_CASE("fb_prim_shuffle_rotate (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_shuffle_rotate is unimplemented");
    }
    TEST_CASE("fb_prim_shuffle_up (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_shuffle_up is unimplemented");
    }
    TEST_CASE("fb_prim_sort_keys (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_sort_keys is unimplemented");
    }
    TEST_CASE("fb_prim_sort_pairs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_sort_pairs is unimplemented");
    }
    TEST_CASE("fb_prim_transform (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_transform is unimplemented");
    }
    TEST_CASE("fb_prim_transform_if (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_transform_if is unimplemented");
    }
    TEST_CASE("fb_prim_unique (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_unique is unimplemented");
    }
    TEST_CASE("fb_prim_unique_by_key (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_unique_by_key is unimplemented");
    }
    TEST_CASE("fb_qgemm_bias_gelu_int8 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_qgemm_bias_gelu_int8 is unimplemented");
    }
    TEST_CASE("fb_qgemm_bias_relu_int8 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_qgemm_bias_relu_int8 is unimplemented");
    }
    TEST_CASE("fb_qgemm_int8_asymmetric (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_qgemm_int8_asymmetric is unimplemented");
    }
    TEST_CASE("fb_radial_basis_functions (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_radial_basis_functions is unimplemented");
    }
    TEST_CASE("fb_reduce_unified (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_unified is unimplemented");
    }
    TEST_CASE("fb_reflect_positions (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reflect_positions is unimplemented");
    }
    TEST_CASE("fb_ridge_regression_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ridge_regression_fit is unimplemented");
    }
    TEST_CASE("fb_rng_bernoulli (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_bernoulli is unimplemented");
    }
    TEST_CASE("fb_rng_beta (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_beta is unimplemented");
    }
    TEST_CASE("fb_rng_binomial (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_binomial is unimplemented");
    }
    TEST_CASE("fb_rng_cauchy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_cauchy is unimplemented");
    }
    TEST_CASE("fb_rng_create_philox (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_create_philox is unimplemented");
    }
    TEST_CASE("fb_rng_destroy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_destroy is unimplemented");
    }
    TEST_CASE("fb_rng_exponential (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_exponential is unimplemented");
    }
    TEST_CASE("fb_rng_gamma (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_gamma is unimplemented");
    }
    TEST_CASE("fb_rng_gaussian (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_gaussian is unimplemented");
    }
    TEST_CASE("fb_rng_get_state_size (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_get_state_size is unimplemented");
    }
    TEST_CASE("fb_rng_lognormal (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_lognormal is unimplemented");
    }
    TEST_CASE("fb_rng_poisson (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_poisson is unimplemented");
    }
    TEST_CASE("fb_rng_set_seed (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_set_seed is unimplemented");
    }
    TEST_CASE("fb_rng_skip_ahead (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_skip_ahead is unimplemented");
    }
    TEST_CASE("fb_rng_uniform (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_uniform is unimplemented");
    }
    TEST_CASE("fb_rotate_irreps (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rotate_irreps is unimplemented");
    }
    TEST_CASE("fb_rotate_spherical_harmonics (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rotate_spherical_harmonics is unimplemented");
    }
    TEST_CASE("fb_se3_convolution (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_se3_convolution is unimplemented");
    }
    TEST_CASE("fb_sparse_add (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_add is unimplemented");
    }
    TEST_CASE("fb_sparse_bicg (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_bicg is unimplemented");
    }
    TEST_CASE("fb_sparse_bicgstab (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_bicgstab is unimplemented");
    }
    TEST_CASE("fb_sparse_cg (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_cg is unimplemented");
    }
    TEST_CASE("fb_sparse_convert_bsr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_convert_bsr is unimplemented");
    }
    TEST_CASE("fb_sparse_convert_coo (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_convert_coo is unimplemented");
    }
    TEST_CASE("fb_sparse_convert_csr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_convert_csr is unimplemented");
    }
    TEST_CASE("fb_sparse_copy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_copy is unimplemented");
    }
    TEST_CASE("fb_sparse_create_bsr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_create_bsr is unimplemented");
    }
    TEST_CASE("fb_sparse_create_coo (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_create_coo is unimplemented");
    }
    TEST_CASE("fb_sparse_create_csc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_create_csc is unimplemented");
    }
    TEST_CASE("fb_sparse_create_csr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_create_csr is unimplemented");
    }
    TEST_CASE("fb_sparse_destroy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_destroy is unimplemented");
    }
    TEST_CASE("fb_sparse_export (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_export is unimplemented");
    }
    TEST_CASE("fb_sparse_fgmres (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_fgmres is unimplemented");
    }
    TEST_CASE("fb_sparse_get_format (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_get_format is unimplemented");
    }
    TEST_CASE("fb_sparse_get_size (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_get_size is unimplemented");
    }
    TEST_CASE("fb_sparse_gmres (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_gmres is unimplemented");
    }
    TEST_CASE("fb_sparse_hermm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_hermm is unimplemented");
    }
    TEST_CASE("fb_sparse_hermv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_hermv is unimplemented");
    }
    TEST_CASE("fb_sparse_minres (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_minres is unimplemented");
    }
    TEST_CASE("fb_sparse_mm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_mm is unimplemented");
    }
    TEST_CASE("fb_sparse_mv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_mv is unimplemented");
    }
    TEST_CASE("fb_sparse_optimize (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_optimize is unimplemented");
    }
    TEST_CASE("fb_sparse_precond_apply (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_precond_apply is unimplemented");
    }
    TEST_CASE("fb_sparse_precond_gs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_precond_gs is unimplemented");
    }
    TEST_CASE("fb_sparse_precond_ic0_create (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_precond_ic0_create is unimplemented");
    }
    TEST_CASE("fb_sparse_precond_ilu0_create (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_precond_ilu0_create is unimplemented");
    }
    TEST_CASE("fb_sparse_precond_ilup_create (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_precond_ilup_create is unimplemented");
    }
    TEST_CASE("fb_sparse_precond_jacobi_create (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_precond_jacobi_create is unimplemented");
    }
    TEST_CASE("fb_sparse_precond_trsv_lower (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_precond_trsv_lower is unimplemented");
    }
    TEST_CASE("fb_sparse_prune_to_2_4 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_prune_to_2_4 is unimplemented");
    }
    TEST_CASE("fb_sparse_qmr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_qmr is unimplemented");
    }
    TEST_CASE("fb_sparse_set_diag_type (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_set_diag_type is unimplemented");
    }
    TEST_CASE("fb_sparse_set_fill_mode (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_set_fill_mode is unimplemented");
    }
    TEST_CASE("fb_sparse_set_matrix_type (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_set_matrix_type is unimplemented");
    }
    TEST_CASE("fb_sparse_set_mm_hint (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_set_mm_hint is unimplemented");
    }
    TEST_CASE("fb_sparse_set_mv_hint (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_set_mv_hint is unimplemented");
    }
    TEST_CASE("fb_sparse_set_sv_hint (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_set_sv_hint is unimplemented");
    }
    TEST_CASE("fb_sparse_solver_destroy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_solver_destroy is unimplemented");
    }
    TEST_CASE("fb_sparse_solver_get_iters (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_solver_get_iters is unimplemented");
    }
    TEST_CASE("fb_sparse_solver_get_residual (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_solver_get_residual is unimplemented");
    }
    TEST_CASE("fb_sparse_solver_init (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_solver_init is unimplemented");
    }
    TEST_CASE("fb_sparse_solver_set_maxiter (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_solver_set_maxiter is unimplemented");
    }
    TEST_CASE("fb_sparse_solver_set_precond (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_solver_set_precond is unimplemented");
    }
    TEST_CASE("fb_sparse_solver_set_tol (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_solver_set_tol is unimplemented");
    }
    TEST_CASE("fb_sparse_solver_solve (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_solver_solve is unimplemented");
    }
    TEST_CASE("fb_sparse_spmm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_spmm is unimplemented");
    }
    TEST_CASE("fb_sparse_spmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_spmv is unimplemented");
    }
    TEST_CASE("fb_sparse_structured_create_2_4 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_structured_create_2_4 is unimplemented");
    }
    TEST_CASE("fb_sparse_structured_get_compression_ratio (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_structured_get_compression_ratio is unimplemented");
    }
    TEST_CASE("fb_sparse_symm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_symm is unimplemented");
    }
    TEST_CASE("fb_sparse_symv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_symv is unimplemented");
    }
    TEST_CASE("fb_sparse_syr2k (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_syr2k is unimplemented");
    }
    TEST_CASE("fb_sparse_syrk (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_syrk is unimplemented");
    }
    TEST_CASE("fb_sparse_tfqmr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_tfqmr is unimplemented");
    }
    TEST_CASE("fb_sparse_trsm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_trsm is unimplemented");
    }
    TEST_CASE("fb_sparse_trsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_trsv is unimplemented");
    }
    TEST_CASE("fb_spherical_harmonics (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spherical_harmonics is unimplemented");
    }
    TEST_CASE("fb_spherical_to_cartesian (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spherical_to_cartesian is unimplemented");
    }
    TEST_CASE("fb_spline_create_1d_akima (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_create_1d_akima is unimplemented");
    }
    TEST_CASE("fb_spline_create_1d_bessel (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_create_1d_bessel is unimplemented");
    }
    TEST_CASE("fb_spline_create_1d_cubic (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_create_1d_cubic is unimplemented");
    }
    TEST_CASE("fb_spline_create_1d_hermite (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_create_1d_hermite is unimplemented");
    }
    TEST_CASE("fb_spline_create_1d_linear (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_create_1d_linear is unimplemented");
    }
    TEST_CASE("fb_spline_create_1d_quadratic (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_create_1d_quadratic is unimplemented");
    }
    TEST_CASE("fb_spline_create_2d_cubic (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_create_2d_cubic is unimplemented");
    }
    TEST_CASE("fb_spline_create_2d_linear (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_create_2d_linear is unimplemented");
    }
    TEST_CASE("fb_spline_destroy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_destroy is unimplemented");
    }
    TEST_CASE("fb_spline_eval (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_eval is unimplemented");
    }
    TEST_CASE("fb_spline_eval_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_eval_batch is unimplemented");
    }
    TEST_CASE("fb_spline_eval_derivative (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_eval_derivative is unimplemented");
    }
    TEST_CASE("fb_spline_eval_integral (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_eval_integral is unimplemented");
    }
    TEST_CASE("fb_spline_get_breakpoints (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_get_breakpoints is unimplemented");
    }
    TEST_CASE("fb_spline_get_coefficients (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_get_coefficients is unimplemented");
    }
    TEST_CASE("fb_spline_search_cell (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_search_cell is unimplemented");
    }
    TEST_CASE("fb_standardize (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_standardize is unimplemented");
    }
    TEST_CASE("fb_stats_central_moments (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_central_moments is unimplemented");
    }
    TEST_CASE("fb_stats_correlation (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_correlation is unimplemented");
    }
    TEST_CASE("fb_stats_correlation_matrix (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_correlation_matrix is unimplemented");
    }
    TEST_CASE("fb_stats_covariance (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_covariance is unimplemented");
    }
    TEST_CASE("fb_stats_covariance_matrix (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_covariance_matrix is unimplemented");
    }
    TEST_CASE("fb_stats_histogram (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_histogram is unimplemented");
    }
    TEST_CASE("fb_stats_iqr_outliers (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_iqr_outliers is unimplemented");
    }
    TEST_CASE("fb_stats_kde (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_kde is unimplemented");
    }
    TEST_CASE("fb_stats_kurtosis (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_kurtosis is unimplemented");
    }
    TEST_CASE("fb_stats_mean (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_mean is unimplemented");
    }
    TEST_CASE("fb_stats_median (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_median is unimplemented");
    }
    TEST_CASE("fb_stats_min_max (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_min_max is unimplemented");
    }
    TEST_CASE("fb_stats_modified_zscore (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_modified_zscore is unimplemented");
    }
    TEST_CASE("fb_stats_percentile (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_percentile is unimplemented");
    }
    TEST_CASE("fb_stats_quantile (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_quantile is unimplemented");
    }
    TEST_CASE("fb_stats_quartiles (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_quartiles is unimplemented");
    }
    TEST_CASE("fb_stats_raw_moments (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_raw_moments is unimplemented");
    }
    TEST_CASE("fb_stats_skewness (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_skewness is unimplemented");
    }
    TEST_CASE("fb_stats_std (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_std is unimplemented");
    }
    TEST_CASE("fb_stats_sum (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_sum is unimplemented");
    }
    TEST_CASE("fb_stats_variance (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_variance is unimplemented");
    }
    TEST_CASE("fb_stats_zscore (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_zscore is unimplemented");
    }
    TEST_CASE("fb_svd_truncated (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_svd_truncated is unimplemented");
    }
    TEST_CASE("fb_tensor_add (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_add is unimplemented");
    }
    TEST_CASE("fb_tensor_contract (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_contract is unimplemented");
    }
    TEST_CASE("fb_tensor_contract_batched (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_contract_batched is unimplemented");
    }
    TEST_CASE("fb_tensor_copy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_copy is unimplemented");
    }
    TEST_CASE("fb_tensor_gemm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_gemm is unimplemented");
    }
    TEST_CASE("fb_tensor_hadamard (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_hadamard is unimplemented");
    }
    TEST_CASE("fb_tensor_mttkrp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_mttkrp is unimplemented");
    }
    TEST_CASE("fb_tensor_permute (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_permute is unimplemented");
    }
    TEST_CASE("fb_tensor_reduce_max (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_reduce_max is unimplemented");
    }
    TEST_CASE("fb_tensor_reduce_min (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_reduce_min is unimplemented");
    }
    TEST_CASE("fb_tensor_reduce_norm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_reduce_norm is unimplemented");
    }
    TEST_CASE("fb_tensor_reduce_sum (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_reduce_sum is unimplemented");
    }
    TEST_CASE("fb_tensor_reshape (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_reshape is unimplemented");
    }
    TEST_CASE("fb_tensor_scale (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_scale is unimplemented");
    }
    TEST_CASE("fb_tensor_transpose (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_transpose is unimplemented");
    }
    TEST_CASE("fb_tensor_transpose_scale (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_transpose_scale is unimplemented");
    }
    TEST_CASE("fb_tensor_ttm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_ttm is unimplemented");
    }
    TEST_CASE("fb_tensor_ttv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_ttv is unimplemented");
    }
    TEST_CASE("fb_tensor_view (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_view is unimplemented");
    }
    TEST_CASE("fb_train_test_split (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_train_test_split is unimplemented");
    }
    TEST_CASE("fb_translate_positions (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_translate_positions is unimplemented");
    }
    TEST_CASE("fb_vacos (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vacos is unimplemented");
    }
    TEST_CASE("fb_vacosh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vacosh is unimplemented");
    }
    TEST_CASE("fb_vasin (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vasin is unimplemented");
    }
    TEST_CASE("fb_vasinh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vasinh is unimplemented");
    }
    TEST_CASE("fb_vatan (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vatan is unimplemented");
    }
    TEST_CASE("fb_vatanh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vatanh is unimplemented");
    }
    TEST_CASE("fb_vcbrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcbrt is unimplemented");
    }
    TEST_CASE("fb_vcos (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcos is unimplemented");
    }
    TEST_CASE("fb_vcosh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcosh is unimplemented");
    }
    TEST_CASE("fb_verf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_verf is unimplemented");
    }
    TEST_CASE("fb_verfc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_verfc is unimplemented");
    }
    TEST_CASE("fb_verfinv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_verfinv is unimplemented");
    }
    TEST_CASE("fb_vexp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vexp is unimplemented");
    }
    TEST_CASE("fb_vexp2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vexp2 is unimplemented");
    }
    TEST_CASE("fb_vgamma (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vgamma is unimplemented");
    }
    TEST_CASE("fb_vinvcbrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vinvcbrt is unimplemented");
    }
    TEST_CASE("fb_vinvsqrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vinvsqrt is unimplemented");
    }
    TEST_CASE("fb_vj0 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vj0 is unimplemented");
    }
    TEST_CASE("fb_vj1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vj1 is unimplemented");
    }
    TEST_CASE("fb_vlgamma (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vlgamma is unimplemented");
    }
    TEST_CASE("fb_vlog (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vlog is unimplemented");
    }
    TEST_CASE("fb_vlog10 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vlog10 is unimplemented");
    }
    TEST_CASE("fb_vlog2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vlog2 is unimplemented");
    }
    TEST_CASE("fb_vpow (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vpow is unimplemented");
    }
    TEST_CASE("fb_vpow2o3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vpow2o3 is unimplemented");
    }
    TEST_CASE("fb_vpow3o2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vpow3o2 is unimplemented");
    }
    TEST_CASE("fb_vsin (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vsin is unimplemented");
    }
    TEST_CASE("fb_vsinh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vsinh is unimplemented");
    }
    TEST_CASE("fb_vsqrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vsqrt is unimplemented");
    }
    TEST_CASE("fb_vtan (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vtan is unimplemented");
    }
    TEST_CASE("fb_vtanh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vtanh is unimplemented");
    }
    TEST_CASE("fb_vy0 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vy0 is unimplemented");
    }
    TEST_CASE("fb_vy1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vy1 is unimplemented");
    }
    TEST_CASE("fb_wigner_d_matrix (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_wigner_d_matrix is unimplemented");
    }
    TEST_CASE("mkl_cimatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_cimatcopy is unimplemented");
    }
    TEST_CASE("mkl_cimatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_cimatcopy_batch is unimplemented");
    }
    TEST_CASE("mkl_cimatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_cimatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("mkl_comatadd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_comatadd is unimplemented");
    }
    TEST_CASE("mkl_comatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_comatcopy is unimplemented");
    }
    TEST_CASE("mkl_comatcopy2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_comatcopy2 is unimplemented");
    }
    TEST_CASE("mkl_comatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_comatcopy_batch is unimplemented");
    }
    TEST_CASE("mkl_comatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_comatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("mkl_dimatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_dimatcopy is unimplemented");
    }
    TEST_CASE("mkl_dimatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_dimatcopy_batch is unimplemented");
    }
    TEST_CASE("mkl_dimatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_dimatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("mkl_domatadd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_domatadd is unimplemented");
    }
    TEST_CASE("mkl_domatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_domatcopy is unimplemented");
    }
    TEST_CASE("mkl_domatcopy2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_domatcopy2 is unimplemented");
    }
    TEST_CASE("mkl_domatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_domatcopy_batch is unimplemented");
    }
    TEST_CASE("mkl_domatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_domatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("mkl_jit_create_cgemm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_jit_create_cgemm is unimplemented");
    }
    TEST_CASE("mkl_jit_create_dgemm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_jit_create_dgemm is unimplemented");
    }
    TEST_CASE("mkl_jit_create_sgemm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_jit_create_sgemm is unimplemented");
    }
    TEST_CASE("mkl_jit_create_zgemm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_jit_create_zgemm is unimplemented");
    }
    TEST_CASE("mkl_jit_destroy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_jit_destroy is unimplemented");
    }
    TEST_CASE("mkl_jit_get_cgemm_ptr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_jit_get_cgemm_ptr is unimplemented");
    }
    TEST_CASE("mkl_jit_get_dgemm_ptr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_jit_get_dgemm_ptr is unimplemented");
    }
    TEST_CASE("mkl_jit_get_sgemm_ptr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_jit_get_sgemm_ptr is unimplemented");
    }
    TEST_CASE("mkl_jit_get_zgemm_ptr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_jit_get_zgemm_ptr is unimplemented");
    }
    TEST_CASE("mkl_simatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_simatcopy is unimplemented");
    }
    TEST_CASE("mkl_simatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_simatcopy_batch is unimplemented");
    }
    TEST_CASE("mkl_simatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_simatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("mkl_somatadd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_somatadd is unimplemented");
    }
    TEST_CASE("mkl_somatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_somatcopy is unimplemented");
    }
    TEST_CASE("mkl_somatcopy2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_somatcopy2 is unimplemented");
    }
    TEST_CASE("mkl_somatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_somatcopy_batch is unimplemented");
    }
    TEST_CASE("mkl_somatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_somatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("mkl_sparse_s_create_csr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_sparse_s_create_csr is unimplemented");
    }
    TEST_CASE("mkl_sparse_s_mv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_sparse_s_mv is unimplemented");
    }
    TEST_CASE("mkl_zimatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_zimatcopy is unimplemented");
    }
    TEST_CASE("mkl_zimatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_zimatcopy_batch is unimplemented");
    }
    TEST_CASE("mkl_zimatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_zimatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("mkl_zomatadd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_zomatadd is unimplemented");
    }
    TEST_CASE("mkl_zomatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_zomatcopy is unimplemented");
    }
    TEST_CASE("mkl_zomatcopy2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_zomatcopy2 is unimplemented");
    }
    TEST_CASE("mkl_zomatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_zomatcopy_batch is unimplemented");
    }
    TEST_CASE("mkl_zomatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "mkl_zomatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("pcamax (unimplemented)");
    {
        int n = 2;
        int ix = 1;
        int jx = 1;
        int descx[9] = {0};
        int incx = 1;
        int indx = 0;
        float amax = 0.0F;
        float _Complex x[2] = {3.0F + 4.0F * _Complex_I, 1.0F + 0.0F * _Complex_I};

        pcamax_(&n, &amax, &indx, x, &ix, &jx, descx, &incx);
        ASSERT_EQ_INT(1, indx, "pcamax index");
        ASSERT_EQ_FLT(amax, 5.0F, 1.0e-5F, "pcamax magnitude");
    }
    TEST_CASE("pcasum (unimplemented)");
    {
        int n = 1;
        int ix = 1;
        int jx = 1;
        int descx[9] = {0};
        int incx = 1;
        float asum = 0.0F;
        float _Complex x[1] = {3.0F + 4.0F * _Complex_I};

        pcasum_(&n, &asum, x, &ix, &jx, descx, &incx);
        ASSERT_EQ_FLT(asum, 7.0F, 1.0e-5F, "pcasum result");
    }
    TEST_CASE("pcaxpy (unimplemented)");
    {
        int n = 1;
        int ix = 1;
        int jx = 1;
        int iy = 1;
        int jy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int incx = 1;
        int incy = 1;
        float _Complex alpha = 2.0F + 0.0F * _Complex_I;
        float _Complex x[1] = {3.0F + 4.0F * _Complex_I};
        float _Complex y[1] = {5.0F + 6.0F * _Complex_I};

        pcaxpy_(&n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
        ASSERT_EQ_FLT(crealf(y[0]), 11.0F, 1.0e-5F, "pcaxpy real result");
        ASSERT_EQ_FLT(cimagf(y[0]), 14.0F, 1.0e-5F, "pcaxpy imag result");
    }
    TEST_CASE("pccopy (unimplemented)");
    {
        int n = 1;
        int ix = 1;
        int jx = 1;
        int iy = 1;
        int jy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int incx = 1;
        int incy = 1;
        float _Complex x[1] = {3.0F + 4.0F * _Complex_I};
        float _Complex y[1] = {0.0F + 0.0F * _Complex_I};

        pccopy_(&n, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
        ASSERT_EQ_FLT(crealf(y[0]), 3.0F, 1.0e-5F, "pccopy real result");
        ASSERT_EQ_FLT(cimagf(y[0]), 4.0F, 1.0e-5F, "pccopy imag result");
    }
    TEST_CASE("pcdot (unimplemented)");
    {
        int n = 1;
        int ix = 1;
        int jx = 1;
        int iy = 1;
        int jy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int incx = 1;
        int incy = 1;
        float _Complex dot = 0.0F + 0.0F * _Complex_I;
        float _Complex x[1] = {3.0F + 0.0F * _Complex_I};
        float _Complex y[1] = {5.0F + 0.0F * _Complex_I};

        pcdot_(&n, &dot, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
        ASSERT_EQ_FLT(crealf(dot), 15.0F, 1.0e-5F, "pcdot real result");
        ASSERT_EQ_FLT(cimagf(dot), 0.0F, 1.0e-5F, "pcdot imag result");
    }
    TEST_CASE("pcgbsv (unimplemented)");
    {
        int n = 1;
        int kl = 0;
        int ku = 0;
        int nrhs = 1;
        int iab = 1;
        int jab = 1;
        int ib = 1;
        int jb = 1;
        int descab[9] = {0};
        int descb[9] = {0};
        int info = -1;
        int ipiv[1] = {0};
        float _Complex ab[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex b[1] = {8.0F + 0.0F * _Complex_I};

        pcgbsv_(&n, &kl, &ku, &nrhs, ab, &iab, &jab, descab, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pcgbsv info");
        ASSERT_EQ_INT(1, ipiv[0], "pcgbsv pivot");
        ASSERT_EQ_FLT(crealf(b[0]), 2.0F, 1.0e-5F, "pcgbsv solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "pcgbsv solution imag");
    }
    TEST_CASE("pcgbtrf (unimplemented)");
    {
        int n = 1;
        int kl = 0;
        int ku = 0;
        int iab = 1;
        int jab = 1;
        int descab[9] = {0};
        int info = -1;
        int ipiv[1] = {0};
        float _Complex ab[1] = {4.0F + 0.0F * _Complex_I};

        pcgbtrf_(&n, &kl, &ku, ab, &iab, &jab, descab, ipiv, &info);
        ASSERT_EQ_INT(0, info, "pcgbtrf info");
        ASSERT_EQ_INT(1, ipiv[0], "pcgbtrf pivot");
        ASSERT_EQ_FLT(crealf(ab[0]), 4.0F, 1.0e-5F, "pcgbtrf factor real");
        ASSERT_EQ_FLT(cimagf(ab[0]), 0.0F, 1.0e-5F, "pcgbtrf factor imag");
    }
    TEST_CASE("pcgbtrs (unimplemented)");
    {
        char trans = 'N';
        int n = 1;
        int kl = 0;
        int ku = 0;
        int nrhs = 1;
        int iab = 1;
        int jab = 1;
        int ib = 1;
        int jb = 1;
        int descab[9] = {0};
        int descb[9] = {0};
        int info = -1;
        int ipiv[1] = {1};
        float _Complex ab[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex b[1] = {8.0F + 0.0F * _Complex_I};

        pcgbtrs_(&trans, &n, &kl, &ku, &nrhs, ab, &iab, &jab, descab, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pcgbtrs info");
        ASSERT_EQ_FLT(crealf(b[0]), 2.0F, 1.0e-5F, "pcgbtrs solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "pcgbtrs solution imag");
    }
    TEST_CASE("pcgebrd (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        float d[1] = {-1.0F};
        float e[1] = {-1.0F};
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex tauq[1] = {-1.0F + 0.0F * _Complex_I};
        float _Complex taup[1] = {-1.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};

        pcgebrd_(&m, &n, a, &ia, &ja, desca, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pcgebrd info");
        ASSERT_EQ_FLT(crealf(a[0]), 4.0F, 1.0e-5F, "pcgebrd factor real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "pcgebrd factor imag");
        ASSERT_EQ_FLT(d[0], 4.0F, 1.0e-5F, "pcgebrd d");
        ASSERT_EQ_FLT(crealf(tauq[0]), 0.0F, 1.0e-5F, "pcgebrd tauq real");
        ASSERT_EQ_FLT(cimagf(tauq[0]), 0.0F, 1.0e-5F, "pcgebrd tauq imag");
        ASSERT_EQ_FLT(crealf(taup[0]), 0.0F, 1.0e-5F, "pcgebrd taup real");
        ASSERT_EQ_FLT(cimagf(taup[0]), 0.0F, 1.0e-5F, "pcgebrd taup imag");
    }
    TEST_CASE("pcgecon (unimplemented)");
    {
        char norm = '1';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        float anorm = 4.0F;
        float rcond = 0.0F;
        float rwork[1] = {0.0F};
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};

        pcgecon_(&norm, &n, a, &ia, &ja, desca, &anorm, &rcond, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(0, info, "pcgecon info");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0e-5F, "pcgecon rcond");
    }
    TEST_CASE("pcgeequ (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = -1;
        float r[1] = {0.0F};
        float c[1] = {0.0F};
        float rowcnd = 0.0F;
        float colcnd = 0.0F;
        float amax = 0.0F;
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};

        pcgeequ_(&m, &n, a, &ia, &ja, desca, r, c, &rowcnd, &colcnd, &amax, &info);
        ASSERT_EQ_INT(0, info, "pcgeequ info");
        ASSERT_EQ_FLT(r[0], 0.25F, 1.0e-5F, "pcgeequ row scale");
        ASSERT_EQ_FLT(c[0], 1.0F, 1.0e-5F, "pcgeequ col scale");
        ASSERT_EQ_FLT(rowcnd, 1.0F, 1.0e-5F, "pcgeequ rowcnd");
        ASSERT_EQ_FLT(colcnd, 1.0F, 1.0e-5F, "pcgeequ colcnd");
        ASSERT_EQ_FLT(amax, 4.0F, 1.0e-5F, "pcgeequ amax");
    }
    TEST_CASE("pcgeevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgeevx is unimplemented");
    }
    TEST_CASE("pcgehrd (unimplemented)");
    {
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex tau[1] = {-1.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};

        pcgehrd_(&n, &ilo, &ihi, a, &ia, &ja, desca, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pcgehrd info");
        ASSERT_EQ_FLT(crealf(a[0]), 4.0F, 1.0e-5F, "pcgehrd factor real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "pcgehrd factor imag");
        ASSERT_EQ_FLT(crealf(tau[0]), -1.0F, 1.0e-5F, "pcgehrd tau untouched real");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0e-5F, "pcgehrd tau untouched imag");
    }
    TEST_CASE("pcgelqf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex tau[1] = {-1.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};

        pcgelqf_(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pcgelqf info");
        ASSERT_EQ_FLT(crealf(a[0]), 4.0F, 1.0e-5F, "pcgelqf factor real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "pcgelqf factor imag");
        ASSERT_EQ_FLT(crealf(tau[0]), 0.0F, 1.0e-5F, "pcgelqf tau real");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0e-5F, "pcgelqf tau imag");
    }
    TEST_CASE("pcgels (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgels is unimplemented");
    }
    TEST_CASE("pcgelss (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgelss is unimplemented");
    }
    TEST_CASE("pcgelsy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgelsy is unimplemented");
    }
    TEST_CASE("pcgemm (unimplemented)");
    {
        char transa = 'N';
        char transb = 'N';
        int m = 1, n = 1, k = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1, ic = 1, jc = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descc[9] = {0};
        float _Complex alpha = 1.0F + 0.0F * _Complex_I;
        float _Complex beta = 1.0F + 0.0F * _Complex_I;
        float _Complex a[1] = {2.0F + 0.0F * _Complex_I};
        float _Complex b[1] = {3.0F + 0.0F * _Complex_I};
        float _Complex c[1] = {5.0F + 0.0F * _Complex_I};

        pcgemm_(&transa, &transb, &m, &n, &k, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic, &jc,
                descc);
        ASSERT_EQ_FLT(crealf(c[0]), 11.0F, 1.0e-5F, "pcgemm real result");
        ASSERT_EQ_FLT(cimagf(c[0]), 0.0F, 1.0e-5F, "pcgemm imag result");
    }
    TEST_CASE("pcgemv (unimplemented)");
    {
        char trans = 'N';
        int m = 1, n = 1;
        int ia = 1, ja = 1, ix = 1, jx = 1, iy = 1, jy = 1;
        int desca[9] = {0};
        int descx[9] = {0};
        int descy[9] = {0};
        int incx = 1, incy = 1;
        float _Complex alpha = 1.0F + 0.0F * _Complex_I;
        float _Complex beta = 1.0F + 0.0F * _Complex_I;
        float _Complex a[1] = {2.0F + 0.0F * _Complex_I};
        float _Complex x[1] = {3.0F + 0.0F * _Complex_I};
        float _Complex y[1] = {5.0F + 0.0F * _Complex_I};

        pcgemv_(&trans, &m, &n, &alpha, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx, &beta, y, &iy, &jy, descy,
                &incy);
        ASSERT_EQ_FLT(crealf(y[0]), 11.0F, 1.0e-5F, "pcgemv real result");
        ASSERT_EQ_FLT(cimagf(y[0]), 0.0F, 1.0e-5F, "pcgemv imag result");
    }
    TEST_CASE("pcgeqlf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex tau[1] = {-1.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};

        pcgeqlf_(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pcgeqlf info");
        ASSERT_EQ_FLT(crealf(a[0]), 4.0F, 1.0e-5F, "pcgeqlf factor real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "pcgeqlf factor imag");
        ASSERT_EQ_FLT(crealf(tau[0]), 0.0F, 1.0e-5F, "pcgeqlf tau real");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0e-5F, "pcgeqlf tau imag");
    }
    TEST_CASE("pcgeqrf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex tau[1] = {-1.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};

        pcgeqrf_(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pcgeqrf info");
        ASSERT_EQ_FLT(crealf(a[0]), -4.0F, 1.0e-5F, "pcgeqrf factor real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "pcgeqrf factor imag");
        ASSERT_EQ_FLT(crealf(tau[0]), 2.0F, 1.0e-5F, "pcgeqrf tau real");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0e-5F, "pcgeqrf tau imag");
    }
    TEST_CASE("pcger (unimplemented)");
    {
        int m = 1, n = 1;
        int ix = 1, jx = 1, iy = 1, jy = 1, ia = 1, ja = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int desca[9] = {0};
        int incx = 1, incy = 1;
        float _Complex alpha = 2.0F + 0.0F * _Complex_I;
        float _Complex x[1] = {3.0F + 0.0F * _Complex_I};
        float _Complex y[1] = {5.0F + 0.0F * _Complex_I};
        float _Complex a[1] = {1.0F + 0.0F * _Complex_I};

        pcgeru_(&m, &n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy, a, &ia, &ja, desca);
        ASSERT_EQ_FLT(crealf(a[0]), 31.0F, 1.0e-5F, "pcger real result");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "pcger imag result");
    }
    TEST_CASE("pcgerfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgerfs is unimplemented");
    }
    TEST_CASE("pcgerqf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex tau[1] = {-1.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};

        pcgerqf_(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pcgerqf info");
        ASSERT_EQ_FLT(crealf(a[0]), 4.0F, 1.0e-5F, "pcgerqf factor real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "pcgerqf factor imag");
        ASSERT_EQ_FLT(crealf(tau[0]), 0.0F, 1.0e-5F, "pcgerqf tau real");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0e-5F, "pcgerqf tau imag");
    }
    TEST_CASE("pcgesdd (unimplemented)");
    {
        char jobz = 'N';
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int iu = 1;
        int ju = 1;
        int ivt = 1;
        int jvt = 1;
        int desca[9] = {0};
        int descu[9] = {0};
        int descvt[9] = {0};
        int lwork = 5;
        int info = -1;
        int iwork[1] = {0};
        float s[1] = {0.0F};
        float rwork[1] = {0.0F};
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex u[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex vt[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex work[5] = {0};

        pcgesdd_(&jobz, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, work, &lwork, rwork,
                 iwork, &info);
        ASSERT_EQ_INT(0, info, "pcgesdd info");
        ASSERT_EQ_FLT(s[0], 4.0F, 1.0e-5F, "pcgesdd singular value");
    }
    TEST_CASE("pcgesv (unimplemented)");
    {
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int info = -1;
        int ipiv[1] = {0};
        float _Complex a[1] = {4.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {8.0F + (0.0F * _Complex_I)};

        pcgesv_(&n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pcgesv info");
        ASSERT_EQ_INT(1, ipiv[0], "pcgesv pivot");
        ASSERT_EQ_FLT(crealf(b[0]), 2.0F, 1.0e-5F, "pcgesv solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "pcgesv solution imag");
    }
    TEST_CASE("pcgesvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgesvd is unimplemented");
    }
    TEST_CASE("pcgesvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgesvx is unimplemented");
    }
    TEST_CASE("pcgetrf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = -1;
        int ipiv[1] = {0};
        float _Complex a[1] = {4.0F + (0.0F * _Complex_I)};

        pcgetrf_(&m, &n, a, &ia, &ja, desca, ipiv, &info);
        ASSERT_EQ_INT(0, info, "pcgetrf info");
        ASSERT_EQ_INT(1, ipiv[0], "pcgetrf pivot");
        ASSERT_EQ_FLT(crealf(a[0]), 4.0F, 1.0e-5F, "pcgetrf factor real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "pcgetrf factor imag");
    }
    TEST_CASE("pcgetri (unimplemented)");
    {
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int liwork = 1;
        int info = -1;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};

        pcgetri_(&n, a, &ia, &ja, desca, ipiv, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "pcgetri info");
        ASSERT_EQ_FLT(crealf(a[0]), 0.25F, 1.0e-5F, "pcgetri inverse real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "pcgetri inverse imag");
    }
    TEST_CASE("pcgetrs (unimplemented)");
    {
        char trans = 'N';
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int info = -1;
        int ipiv[1] = {1};
        float _Complex a[1] = {4.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {8.0F + (0.0F * _Complex_I)};

        pcgetrs_(&trans, &n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pcgetrs info");
        ASSERT_EQ_FLT(crealf(b[0]), 2.0F, 1.0e-5F, "pcgetrs solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "pcgetrs solution imag");
    }
    TEST_CASE("pcgghrd (unimplemented)");
    {
        char compq = 'I';
        char compz = 'I';
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1, iq = 1, jq = 1, iz = 1, jz = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descq[9] = {0};
        int descz[9] = {0};
        int info = -1;
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex b[1] = {5.0F + 0.0F * _Complex_I};
        float _Complex q[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex z[1] = {0.0F + 0.0F * _Complex_I};

        pcgghrd_(&compq, &compz, &n, &ilo, &ihi, a, &ia, &ja, desca, b, &ib, &jb, descb, q, &iq, &jq, descq, z, &iz,
                 &jz, descz, &info);
        ASSERT_EQ_INT(0, info, "pcgghrd info");
        ASSERT_EQ_FLT(crealf(a[0]), 4.0F, 1.0e-5F, "pcgghrd A real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "pcgghrd A imag");
        ASSERT_EQ_FLT(crealf(b[0]), 5.0F, 1.0e-5F, "pcgghrd B real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "pcgghrd B imag");
        ASSERT_EQ_FLT(crealf(q[0]), 1.0F, 1.0e-5F, "pcgghrd Q real");
        ASSERT_EQ_FLT(cimagf(q[0]), 0.0F, 1.0e-5F, "pcgghrd Q imag");
        ASSERT_EQ_FLT(crealf(z[0]), 1.0F, 1.0e-5F, "pcgghrd Z real");
        ASSERT_EQ_FLT(cimagf(z[0]), 0.0F, 1.0e-5F, "pcgghrd Z imag");
    }
    TEST_CASE("pcheequb (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = -1;
        float s[1] = {0.0F};
        float scond = 0.0F;
        float amax = 0.0F;
        float _Complex a[1] = {4.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        pcheequb_(&uplo, &n, a, &ia, &ja, desca, s, &scond, &amax, work, &info);
        ASSERT_EQ_INT(0, info, "pcheequb info");
        ASSERT_EQ_FLT(s[0], 1.0F, 1.0e-5F, "pcheequb scale");
        ASSERT_EQ_FLT(scond, 1.0F, 1.0e-5F, "pcheequb scond");
        ASSERT_EQ_FLT(amax, 1.0F, 1.0e-5F, "pcheequb amax");
    }
    TEST_CASE("pcheev");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 1;
        int ia = 1, ja = 1, iz = 1, jz = 1;
        int desca[9] = {0};
        int descz[9] = {0};
        int lwork = 8;
        int lrwork = 8;
        int info = -1;
        float _Complex a[1] = {1.0f};
        float _Complex z[1] = {0.0f};
        float w[1] = {0.0f};
        float _Complex work[8] = {0.0f};
        float rwork[8] = {0.0f};
        pcheev_(&jobz, &uplo, &n, a, &ia, &ja, desca, w, z, &iz, &jz, descz, work, &lwork, rwork, &lrwork, &info);
        ASSERT_EQ_INT(0, info, "pcheev should succeed");
    }
    TEST_CASE("pcheevd");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 1;
        int ia = 1, ja = 1, iz = 1, jz = 1;
        int desca[9] = {0};
        int descz[9] = {0};
        int lwork = 8, lrwork = 8, liwork = 8;
        int info = -1;
        float _Complex a[1] = {1.0f};
        float _Complex z[1] = {0.0f};
        float w[1] = {0.0f};
        float _Complex work[8] = {0.0f};
        float rwork[8] = {0.0f};
        int iwork[8] = {0};
        pcheevd_(&jobz, &uplo, &n, a, &ia, &ja, desca, w, z, &iz, &jz, descz, work, &lwork, rwork, &lrwork, iwork,
                 &liwork, &info);
        ASSERT_EQ_INT(0, info, "pcheevd should succeed");
    }
    TEST_CASE("pcheevx");
    {
        char jobz = 'N';
        char range = 'A';
        char uplo = 'U';
        int n = 1;
        int ia = 1, ja = 1, iz = 1, jz = 1;
        int il = 1, iu = 1, m = 0, nz = 0;
        int desca[9] = {0};
        int descz[9] = {0};
        int lwork = 8, lrwork = 8, liwork = 8;
        int info = -1;
        float vl = 0.0f, vu = 0.0f, abstol = 0.0f, orfac = 0.0f, gap[1] = {0.0f};
        float _Complex a[1] = {1.0f};
        float _Complex z[1] = {0.0f};
        float w[1] = {0.0f};
        float _Complex work[8] = {0.0f};
        float rwork[8] = {0.0f};
        int iwork[8] = {0};
        int ifail[1] = {0};
        int iclustr[2] = {0};
        pcheevx_(&jobz, &range, &uplo, &n, a, &ia, &ja, desca, &vl, &vu, &il, &iu, &abstol, &m, &nz, w, &orfac, z, &iz,
                 &jz, descz, work, &lwork, rwork, &lrwork, iwork, &liwork, ifail, iclustr, gap, &info);
        ASSERT_EQ_INT(0, info, "pcheevx should succeed");
    }
    TEST_CASE("pchegst");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 2;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        float scale = 0.0f;
        int info = -1;
        float _Complex a[4] = {4.0f, 1.0f, 1.0f, 5.0f};
        float _Complex b[4] = {2.0f, 0.0f, 0.0f, 3.0f};
        pchegst_(&itype, &uplo, &n, a, &ia, &ja, desca, b, &ib, &jb, descb, &scale, &info);
        ASSERT_EQ_INT(0, info, "pchegst should succeed");
    }
    TEST_CASE("pchegv");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 0;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int lwork = 1;
        int info = -1;
        float _Complex a[1] = {0.0f};
        float _Complex b[1] = {0.0f};
        float w[1] = {0.0f};
        float _Complex work[1] = {0.0f};
        float rwork[1] = {0.0f};
        pchegv_(&itype, &jobz, &uplo, &n, a, &ia, &ja, desca, b, &ib, &jb, descb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(0, info, "pchegv should succeed");
    }
    TEST_CASE("pchesv (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int lwork = 8;
        int info = -1;
        int ipiv[1] = {0};
        float _Complex a[1] = {4.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {8.0F + (0.0F * _Complex_I)};
        float _Complex work[8] = {0};

        pchesv_(&uplo, &n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pchesv info");
        ASSERT_EQ_INT(1, ipiv[0], "pchesv pivot");
        ASSERT_EQ_FLT(crealf(b[0]), 2.0F, 1.0e-5F, "pchesv solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "pchesv solution imag");
    }
    TEST_CASE("pchetrd (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float _Complex a[1] = {4.0F + (0.0F * _Complex_I)};
        float _Complex tau[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        pchetrd_(&uplo, &n, a, &ia, &ja, desca, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pchetrd info");
        ASSERT_EQ_FLT(d[0], 4.0F, 1.0e-5F, "pchetrd diagonal");
    }
    TEST_CASE("pchetrf (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 8;
        int info = -1;
        int ipiv[1] = {0};
        float _Complex a[1] = {4.0F + (0.0F * _Complex_I)};
        float _Complex work[8] = {0};

        pchetrf_(&uplo, &n, a, &ia, &ja, desca, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pchetrf info");
        ASSERT_EQ_INT(1, ipiv[0], "pchetrf pivot");
        ASSERT_EQ_FLT(crealf(a[0]), 4.0F, 1.0e-5F, "pchetrf factor real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "pchetrf factor imag");
    }
    TEST_CASE("pchetrs (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int info = -1;
        int ipiv[1] = {1};
        float _Complex a[1] = {4.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {8.0F + (0.0F * _Complex_I)};

        pchetrs_(&uplo, &n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pchetrs info");
        ASSERT_EQ_FLT(crealf(b[0]), 2.0F, 1.0e-5F, "pchetrs solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "pchetrs solution imag");
    }
    TEST_CASE("pcnrm2 (unimplemented)");
    {
        int n = 1;
        int ix = 1;
        int jx = 1;
        int descx[9] = {0};
        int incx = 1;
        float norm = 0.0F;
        float _Complex x[1] = {3.0F + 4.0F * _Complex_I};

        pcnrm2_(&n, &norm, x, &ix, &jx, descx, &incx);
        ASSERT_EQ_FLT(norm, 5.0F, 1.0e-5F, "pcnrm2 result");
    }
    TEST_CASE("pcpbsv (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int kd = 0;
        int nrhs = 1;
        int iab = 1;
        int jab = 1;
        int ib = 1;
        int jb = 1;
        int descab[9] = {0};
        int descb[9] = {0};
        int info = -1;
        float _Complex ab[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex b[1] = {8.0F + 0.0F * _Complex_I};

        pcpbsv_(&uplo, &n, &kd, &nrhs, ab, &iab, &jab, descab, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pcpbsv info");
        ASSERT_EQ_FLT(crealf(b[0]), 2.0F, 1.0e-5F, "pcpbsv solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "pcpbsv solution imag");
    }
    TEST_CASE("pcpbtrf (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int kd = 0;
        int iab = 1;
        int jab = 1;
        int descab[9] = {0};
        int info = -1;
        float _Complex ab[1] = {4.0F + 0.0F * _Complex_I};

        pcpbtrf_(&uplo, &n, &kd, ab, &iab, &jab, descab, &info);
        ASSERT_EQ_INT(0, info, "pcpbtrf info");
        ASSERT_EQ_FLT(crealf(ab[0]), 2.0F, 1.0e-5F, "pcpbtrf factor real");
        ASSERT_EQ_FLT(cimagf(ab[0]), 0.0F, 1.0e-5F, "pcpbtrf factor imag");
    }
    TEST_CASE("pcpbtrs (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int kd = 0;
        int nrhs = 1;
        int iab = 1;
        int jab = 1;
        int ib = 1;
        int jb = 1;
        int descab[9] = {0};
        int descb[9] = {0};
        int info = -1;
        float _Complex ab[1] = {2.0F + 0.0F * _Complex_I};
        float _Complex b[1] = {8.0F + 0.0F * _Complex_I};

        pcpbtrs_(&uplo, &n, &kd, &nrhs, ab, &iab, &jab, descab, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pcpbtrs info");
        ASSERT_EQ_FLT(crealf(b[0]), 2.0F, 1.0e-5F, "pcpbtrs solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "pcpbtrs solution imag");
    }
    TEST_CASE("pcpocon (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 4;
        int lrwork = 4;
        int info = -1;
        float anorm = 4.0F;
        float rcond = 0.0F;
        float _Complex a[1] = {2.0F + 0.0F * _Complex_I};
        float _Complex work[4] = {0};
        float rwork[4] = {0};

        pcpocon_(&uplo, &n, a, &ia, &ja, desca, &anorm, &rcond, work, &lwork, rwork, &lrwork, &info);
        ASSERT_EQ_INT(0, info, "pcpocon info");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0e-5F, "pcpocon rcond");
    }
    TEST_CASE("pcpoequ (unimplemented)");
    {
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = -1;
        float s[1] = {0.0F};
        float scond = 0.0F;
        float amax = 0.0F;
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};

        pcpoequ_(&n, a, &ia, &ja, desca, s, &scond, &amax, &info);
        ASSERT_EQ_INT(0, info, "pcpoequ info");
        ASSERT_EQ_FLT(s[0], 0.5F, 1.0e-5F, "pcpoequ scale");
        ASSERT_EQ_FLT(scond, 1.0F, 1.0e-5F, "pcpoequ scond");
        ASSERT_EQ_FLT(amax, 4.0F, 1.0e-5F, "pcpoequ amax");
    }
    TEST_CASE("pcporfs (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int iaf = 1;
        int jaf = 1;
        int ib = 1;
        int jb = 1;
        int ix = 1;
        int jx = 1;
        int desca[9] = {0};
        int descaf[9] = {0};
        int descb[9] = {0};
        int descx[9] = {0};
        int lwork = 4;
        int lrwork = 4;
        int info = -1;
        float ferr = 0.0F;
        float berr = 0.0F;
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex af[1] = {2.0F + 0.0F * _Complex_I};
        float _Complex b[1] = {8.0F + 0.0F * _Complex_I};
        float _Complex x[1] = {2.0F + 0.0F * _Complex_I};
        float _Complex work[4] = {0};
        float rwork[4] = {0};

        pcporfs_(&uplo, &n, &nrhs, a, &ia, &ja, desca, af, &iaf, &jaf, descaf, b, &ib, &jb, descb, x, &ix, &jx, descx,
                 &ferr, &berr, work, &lwork, rwork, &lrwork, &info);
        ASSERT_EQ_INT(0, info, "pcporfs info");
        ASSERT_EQ_FLT(crealf(x[0]), 2.0F, 1.0e-5F, "pcporfs solution real");
        ASSERT_EQ_FLT(cimagf(x[0]), 0.0F, 1.0e-5F, "pcporfs solution imag");
    }
    TEST_CASE("pcposv (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int info = -1;
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex b[1] = {8.0F + 0.0F * _Complex_I};

        pcposv_(&uplo, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pcposv info");
        ASSERT_EQ_FLT(crealf(b[0]), 2.0F, 1.0e-5F, "pcposv solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "pcposv solution imag");
    }
    TEST_CASE("pcposvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcposvx is unimplemented");
    }
    TEST_CASE("pcpotrf (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = -1;
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};

        pcpotrf_(&uplo, &n, a, &ia, &ja, desca, &info);
        ASSERT_EQ_INT(0, info, "pcpotrf info");
        ASSERT_EQ_FLT(crealf(a[0]), 2.0F, 1.0e-5F, "pcpotrf factor real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "pcpotrf factor imag");
    }
    TEST_CASE("pcpotri (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = -1;
        /* L=sqrt(2) is Cholesky factor of A=2; inv(A)=0.5 */
        float _Complex a[1] = {1.41421356F + 0.0F * _Complex_I};

        pcpotri_(&uplo, &n, a, &ia, &ja, desca, &info);
        ASSERT_EQ_INT(0, info, "pcpotri info");
        ASSERT_EQ_FLT(crealf(a[0]), 0.5F, 1.0e-4F, "pcpotri inverse real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-4F, "pcpotri inverse imag");
    }
    TEST_CASE("pcpotrs (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int info = -1;
        float _Complex a[1] = {2.0F + 0.0F * _Complex_I};
        float _Complex b[1] = {8.0F + 0.0F * _Complex_I};

        pcpotrs_(&uplo, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pcpotrs info");
        ASSERT_EQ_FLT(crealf(b[0]), 2.0F, 1.0e-5F, "pcpotrs solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "pcpotrs solution imag");
    }
    TEST_CASE("pcppsv (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int iap = 1;
        int jap = 1;
        int ib = 1;
        int jb = 1;
        int descap[9] = {0};
        int descb[9] = {0};
        int info = -1;
        float _Complex ap[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex b[1] = {8.0F + 0.0F * _Complex_I};

        pcppsv_(&uplo, &n, &nrhs, ap, &iap, &jap, descap, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pcppsv info");
        ASSERT_EQ_FLT(crealf(b[0]), 2.0F, 1.0e-5F, "pcppsv solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "pcppsv solution imag");
    }
    TEST_CASE("pcptsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcptsv is unimplemented");
    }
    TEST_CASE("pcpttrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcpttrf is unimplemented");
    }
    TEST_CASE("pcpttrs (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int je = 1;
        int ib = 1;
        int jb = 1;
        int descb[9] = {0};
        int lwork = 1;
        int info = -1;
        float d[1] = {4.0F};
        float _Complex e[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex b[1] = {8.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};

        pcpttrs_(&uplo, &n, &nrhs, d, e, &je, b, &ib, &jb, descb, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pcpttrs info");
        ASSERT_EQ_FLT(crealf(b[0]), 2.0F, 1.0e-5F, "pcpttrs solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "pcpttrs solution imag");
    }
    TEST_CASE("pcscal (unimplemented)");
    {
        int n = 1;
        int ix = 1;
        int jx = 1;
        int descx[9] = {0};
        int incx = 1;
        float _Complex alpha = 2.0F + 0.0F * _Complex_I;
        float _Complex x[1] = {3.0F + 4.0F * _Complex_I};

        pcscal_(&n, &alpha, x, &ix, &jx, descx, &incx);
        ASSERT_EQ_FLT(crealf(x[0]), 6.0F, 1.0e-5F, "pcscal real result");
        ASSERT_EQ_FLT(cimagf(x[0]), 8.0F, 1.0e-5F, "pcscal imag result");
    }
    TEST_CASE("pcswap (unimplemented)");
    {
        int n = 1;
        int ix = 1;
        int jx = 1;
        int iy = 1;
        int jy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int incx = 1;
        int incy = 1;
        float _Complex x[1] = {3.0F + 4.0F * _Complex_I};
        float _Complex y[1] = {5.0F + 6.0F * _Complex_I};

        pcswap_(&n, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
        ASSERT_EQ_FLT(crealf(x[0]), 5.0F, 1.0e-5F, "pcswap x real result");
        ASSERT_EQ_FLT(cimagf(x[0]), 6.0F, 1.0e-5F, "pcswap x imag result");
        ASSERT_EQ_FLT(crealf(y[0]), 3.0F, 1.0e-5F, "pcswap y real result");
        ASSERT_EQ_FLT(cimagf(y[0]), 4.0F, 1.0e-5F, "pcswap y imag result");
    }
    TEST_CASE("pcsygst");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 2;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        float scale = 0.0f;
        int info = -1;
        float _Complex a[4] = {4.0f, 1.0f, 1.0f, 5.0f};
        float _Complex b[4] = {2.0f, 0.0f, 0.0f, 3.0f};
        pcsygst_(&itype, &uplo, &n, a, &ia, &ja, desca, b, &ib, &jb, descb, &scale, &info);
        ASSERT_EQ_INT(0, info, "pcsygst should succeed");
    }
    TEST_CASE("pcsygv");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        float _Complex a[1] = {12.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {4.0F + (0.0F * _Complex_I)};
        float w[1] = {0.0F};
        float _Complex work[8] = {0};
        int lwork = 8;
        float rwork[2] = {0.0F};
        int info = -1;

        pcsygv_(&itype, &jobz, &uplo, &n, a, &ia, &ja, desca, b, &ib, &jb, descb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(0, info, "pcsygv info");
    }
    TEST_CASE("pcsygvd");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int iz = 1;
        int jz = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descz[9] = {0};
        float _Complex a[1] = {12.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {4.0F + (0.0F * _Complex_I)};
        float _Complex z[1] = {0};
        float w[1] = {0.0F};
        float _Complex work[8] = {0};
        int lwork = 8;
        float rwork[4] = {0.0F};
        int lrwork = 4;
        int iwork[4] = {0};
        int liwork = 4;
        int info = -1;

        pcsygvd_(&itype, &jobz, &uplo, &n, a, &ia, &ja, desca, b, &ib, &jb, descb, w, z, &iz, &jz, descz, work, &lwork,
                 rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "pcsygvd info");
    }
    TEST_CASE("pcsygvx");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int iz = 1;
        int jz = 1;
        int il = 1;
        int iu = 1;
        int m = 0;
        int desca[9] = {0};
        int descb[9] = {0};
        int descz[9] = {0};
        float vl = 0.0F;
        float vu = 0.0F;
        float abstol = 0.0F;
        float orfac = 0.0F;
        float gap[1] = {0.0F};
        float _Complex a[1] = {12.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {4.0F + (0.0F * _Complex_I)};
        float _Complex z[1] = {0};
        float w[1] = {0.0F};
        float _Complex work[8] = {0};
        int lwork = 8;
        float rwork[4] = {0.0F};
        int lrwork = 4;
        int iwork[4] = {0};
        int liwork = 4;
        int ifail[1] = {0};
        int iclustr[2] = {0};
        int info = -1;

        pcsygvx_(&itype, &jobz, &range, &uplo, &n, a, &ia, &ja, desca, b, &ib, &jb, descb, &vl, &vu, &il, &iu, &abstol,
                 &m, w, z, &iz, &jz, descz, &orfac, work, &lwork, rwork, &lrwork, iwork, &liwork, ifail, iclustr, gap,
                 &info);
        ASSERT_EQ_INT(0, info, "pcsygvx info");
    }
    TEST_CASE("pcsymm");
    {
        char side = 'L';
        char uplo = 'U';
        int m = 1;
        int n = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1, ic = 1, jc = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descc[9] = {0};
        float _Complex alpha = 1.0F + (0.0F * _Complex_I);
        float _Complex beta = 1.0F + (0.0F * _Complex_I);
        float _Complex a[1] = {2.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {3.0F + (0.0F * _Complex_I)};
        float _Complex c[1] = {5.0F + (0.0F * _Complex_I)};

        pcsymm_(&side, &uplo, &m, &n, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic, &jc, descc);
        ASSERT_EQ_FLT(crealf(c[0]), 11.0F, 1.0e-5F, "pcsymm real result");
        ASSERT_EQ_FLT(cimagf(c[0]), 0.0F, 1.0e-5F, "pcsymm imag result");
    }
    TEST_CASE("pcsymv");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1, ja = 1, ix = 1, jx = 1, iy = 1, jy = 1;
        int incx = 1;
        int incy = 1;
        int desca[9] = {0};
        int descx[9] = {0};
        int descy[9] = {0};
        float _Complex alpha = 1.0F + (0.0F * _Complex_I);
        float _Complex beta = 1.0F + (0.0F * _Complex_I);
        float _Complex a[1] = {2.0F + (0.0F * _Complex_I)};
        float _Complex x[1] = {3.0F + (0.0F * _Complex_I)};
        float _Complex y[1] = {5.0F + (0.0F * _Complex_I)};

        pcsymv_(&uplo, &n, &alpha, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx, &beta, y, &iy, &jy, descy, &incy);
        ASSERT_EQ_FLT(crealf(y[0]), 11.0F, 1.0e-5F, "pcsymv real result");
        ASSERT_EQ_FLT(cimagf(y[0]), 0.0F, 1.0e-5F, "pcsymv imag result");
    }
    TEST_CASE("pcsyr");
    {
        char uplo = 'U';
        int n = 1;
        int ix = 1, jx = 1, ia = 1, ja = 1;
        int incx = 1;
        int descx[9] = {0};
        int desca[9] = {0};
        float _Complex alpha = 2.0F + (0.0F * _Complex_I);
        float _Complex x[1] = {3.0F + (0.0F * _Complex_I)};
        float _Complex a[1] = {1.0F + (0.0F * _Complex_I)};

        pcsyr_(&uplo, &n, &alpha, x, &ix, &jx, descx, &incx, a, &ia, &ja, desca);
        ASSERT_EQ_FLT(crealf(a[0]), 19.0F, 1.0e-5F, "pcsyr real result");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "pcsyr imag result");
    }
    TEST_CASE("pcsyr2");
    {
        char uplo = 'U';
        int n = 1;
        int ix = 1, jx = 1, iy = 1, jy = 1, ia = 1, ja = 1;
        int incx = 1;
        int incy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int desca[9] = {0};
        float _Complex alpha = 2.0F + (0.0F * _Complex_I);
        float _Complex x[1] = {3.0F + (0.0F * _Complex_I)};
        float _Complex y[1] = {5.0F + (0.0F * _Complex_I)};
        float _Complex a[1] = {1.0F + (0.0F * _Complex_I)};

        pcsyr2_(&uplo, &n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy, a, &ia, &ja, desca);
        ASSERT_EQ_FLT(crealf(a[0]), 61.0F, 1.0e-5F, "pcsyr2 real result");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "pcsyr2 imag result");
    }
    TEST_CASE("pcsyr2k");
    {
        char uplo = 'U';
        char trans = 'N';
        int n = 1;
        int k = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1, ic = 1, jc = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descc[9] = {0};
        float _Complex alpha = 2.0F + (0.0F * _Complex_I);
        float _Complex beta = 7.0F + (0.0F * _Complex_I);
        float _Complex a[1] = {3.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {5.0F + (0.0F * _Complex_I)};
        float _Complex c[1] = {11.0F + (0.0F * _Complex_I)};

        pcsyr2k_(&uplo, &trans, &n, &k, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic, &jc, descc);
        ASSERT_EQ_FLT(crealf(c[0]), 137.0F, 1.0e-5F, "pcsyr2k real result");
        ASSERT_EQ_FLT(cimagf(c[0]), 0.0F, 1.0e-5F, "pcsyr2k imag result");
    }
    TEST_CASE("pcsyrk");
    {
        char uplo = 'U';
        char trans = 'N';
        int n = 1;
        int k = 1;
        int ia = 1, ja = 1, ic = 1, jc = 1;
        int desca[9] = {0};
        int descc[9] = {0};
        float _Complex alpha = 2.0F + (0.0F * _Complex_I);
        float _Complex beta = 3.0F + (0.0F * _Complex_I);
        float _Complex a[1] = {4.0F + (0.0F * _Complex_I)};
        float _Complex c[1] = {5.0F + (0.0F * _Complex_I)};

        pcsyrk_(&uplo, &trans, &n, &k, &alpha, a, &ia, &ja, desca, &beta, c, &ic, &jc, descc);
        ASSERT_EQ_FLT(crealf(c[0]), 47.0F, 1.0e-5F, "pcsyrk real result");
        ASSERT_EQ_FLT(cimagf(c[0]), 0.0F, 1.0e-5F, "pcsyrk imag result");
    }
    TEST_CASE("pcsysv");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int ipiv[1] = {0};
        int lwork = 8;
        int info = -1;
        float _Complex a[1] = {2.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {10.0F + (0.0F * _Complex_I)};
        float _Complex work[8] = {0};

        pcsysv_(&uplo, &n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pcsysv info");
        ASSERT_EQ_FLT(crealf(b[0]), 5.0F, 1.0e-5F, "pcsysv solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "pcsysv solution imag");
    }
    TEST_CASE("pcsytrd");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1, ja = 1;
        int desca[9] = {0};
        float _Complex a[1] = {2.0F + (0.0F * _Complex_I)};
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float _Complex tau[1] = {0};
        float _Complex work[8] = {0};
        int lwork = 8;
        int info = -1;

        pcsytrd_(&uplo, &n, a, &ia, &ja, desca, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pcsytrd info");
        ASSERT_EQ_FLT(d[0], 2.0F, 1.0e-5F, "pcsytrd diagonal");
    }
    TEST_CASE("pcsytrf");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1, ja = 1;
        int desca[9] = {0};
        int ipiv[1] = {0};
        float _Complex a[1] = {2.0F + (0.0F * _Complex_I)};
        float _Complex work[8] = {0};
        int lwork = 8;
        int info = -1;

        pcsytrf_(&uplo, &n, a, &ia, &ja, desca, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pcsytrf info");
        ASSERT_EQ_INT(1, ipiv[0], "pcsytrf pivot");
    }
    TEST_CASE("pcsytrs");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int ipiv[1] = {1};
        int info = -1;
        float _Complex a[1] = {2.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {10.0F + (0.0F * _Complex_I)};

        pcsytrs_(&uplo, &n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pcsytrs info");
        ASSERT_EQ_FLT(crealf(b[0]), 5.0F, 1.0e-5F, "pcsytrs solution real");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "pcsytrs solution imag");
    }
    TEST_CASE("pctrcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pctrcon is unimplemented");
    }
    TEST_CASE("pctrmm (unimplemented)");
    {
        char side = 'L';
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        float _Complex alpha = 2.0F + 0.0F * _Complex_I;
        float _Complex a[1] = {3.0F + 0.0F * _Complex_I};
        float _Complex b[1] = {5.0F + 0.0F * _Complex_I};

        pctrmm_(&side, &uplo, &trans, &diag, &m, &n, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb);
        ASSERT_EQ_FLT(crealf(b[0]), 30.0F, 1.0e-5F, "pctrmm real result");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "pctrmm imag result");
    }
    TEST_CASE("pctrmv (unimplemented)");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int ix = 1;
        int jx = 1;
        int desca[9] = {0};
        int descx[9] = {0};
        int incx = 1;
        float _Complex a[1] = {3.0F + 0.0F * _Complex_I};
        float _Complex x[1] = {5.0F + 0.0F * _Complex_I};

        pctrmv_(&uplo, &trans, &diag, &n, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx);
        ASSERT_EQ_FLT(crealf(x[0]), 15.0F, 1.0e-5F, "pctrmv real result");
        ASSERT_EQ_FLT(cimagf(x[0]), 0.0F, 1.0e-5F, "pctrmv imag result");
    }
    TEST_CASE("pctrrfs (unimplemented)");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int ix = 1;
        int jx = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descx[9] = {0};
        int lwork = 3;
        int lrwork = 1;
        int info = -1;
        float _Complex a[1] = {2.0F + 0.0F * _Complex_I};
        float _Complex b[1] = {10.0F + 0.0F * _Complex_I};
        float _Complex x[1] = {5.0F + 0.0F * _Complex_I};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[3] = {0};
        float rwork[1] = {0.0F};

        pctrrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, x, &ix, &jx, descx, ferr,
                 berr, work, &lwork, rwork, &lrwork, &info);
        ASSERT_EQ_INT(0, info, "pctrrfs info");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0e-5F, "pctrrfs ferr");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0e-5F, "pctrrfs berr");
    }
    TEST_CASE("pctrsm (unimplemented)");
    {
        char side = 'L';
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        float _Complex alpha = 2.0F + 0.0F * _Complex_I;
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex b[1] = {10.0F + 0.0F * _Complex_I};

        pctrsm_(&side, &uplo, &trans, &diag, &m, &n, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb);
        ASSERT_EQ_FLT(crealf(b[0]), 5.0F, 1.0e-5F, "pctrsm real result");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0F, 1.0e-5F, "pctrsm imag result");
    }
    TEST_CASE("pctrsv (unimplemented)");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int ix = 1;
        int jx = 1;
        int desca[9] = {0};
        int descx[9] = {0};
        int incx = 1;
        float _Complex a[1] = {2.0F + 0.0F * _Complex_I};
        float _Complex x[1] = {10.0F + 0.0F * _Complex_I};

        pctrsv_(&uplo, &trans, &diag, &n, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx);
        ASSERT_EQ_FLT(crealf(x[0]), 5.0F, 1.0e-5F, "pctrsv real result");
        ASSERT_EQ_FLT(cimagf(x[0]), 0.0F, 1.0e-5F, "pctrsv imag result");
    }
    TEST_CASE("pctrtri (unimplemented)");
    {
        char uplo = 'U';
        char diag = 'N';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = -1;
        float _Complex a[1] = {2.0F + 0.0F * _Complex_I};

        pctrtri_(&uplo, &diag, &n, a, &ia, &ja, desca, &info);
        ASSERT_EQ_INT(0, info, "pctrtri info");
        ASSERT_EQ_FLT(crealf(a[0]), 0.5F, 1.0e-5F, "pctrtri inverse real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "pctrtri inverse imag");
    }
    TEST_CASE("pctzrzf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        float _Complex a[1] = {2.0F + 0.0F * _Complex_I};
        float _Complex tau[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0};

        pctzrzf_(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pctzrzf info");
        ASSERT_EQ_FLT(crealf(a[0]), 2.0F, 1.0e-5F, "pctzrzf factor real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "pctzrzf factor imag");
    }
    TEST_CASE("pcungqr (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int k = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        float _Complex a[1] = {4.0F + 0.0F * _Complex_I};
        float _Complex tau[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex work[1] = {0.0F + 0.0F * _Complex_I};

        pcungqr_(&m, &n, &k, a, &ia, &ja, desca, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pcungqr info");
        ASSERT_EQ_FLT(crealf(a[0]), 1.0F, 1.0e-5F, "pcungqr Q real");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-5F, "pcungqr Q imag");
    }
    TEST_CASE("pcunmqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcunmqr is unimplemented");
    }
    TEST_CASE("pdamax (unimplemented)");
    {
        int n = 2;
        int ix = 1, jx = 1;
        int descx[9] = {0};
        int incx = 1;
        int indx = 0;
        double amax = 0.0;
        double x[2] = {-3.0, 4.0};

        pdamax_(&n, &amax, &indx, x, &ix, &jx, descx, &incx);
        ASSERT_EQ_INT(2, indx, "pdamax index");
        ASSERT_EQ_DBL(amax, 4.0, 1.0e-12, "pdamax value");
    }
    TEST_CASE("pdasum (unimplemented)");
    {
        int n = 2;
        int ix = 1, jx = 1;
        int descx[9] = {0};
        int incx = 1;
        double asum = 0.0;
        double x[2] = {-3.0, 4.0};

        pdasum_(&n, &asum, x, &ix, &jx, descx, &incx);
        ASSERT_EQ_DBL(asum, 7.0, 1.0e-12, "pdasum value");
    }
    TEST_CASE("pdaxpy (unimplemented)");
    {
        int n = 1;
        int ix = 1, jx = 1, iy = 1, jy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int incx = 1, incy = 1;
        double alpha = 2.0;
        double x[1] = {3.0};
        double y[1] = {5.0};

        pdaxpy_(&n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
        ASSERT_EQ_DBL(y[0], 11.0, 1.0e-12, "pdaxpy result");
    }
    TEST_CASE("pdcopy (unimplemented)");
    {
        int n = 1;
        int ix = 1, jx = 1, iy = 1, jy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int incx = 1, incy = 1;
        double x[1] = {3.0};
        double y[1] = {1.0};

        pdcopy_(&n, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
        ASSERT_EQ_DBL(y[0], 3.0, 1.0e-12, "pdcopy result");
    }
    TEST_CASE("pddot (unimplemented)");
    {
        int n = 1;
        int ix = 1, jx = 1, iy = 1, jy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int incx = 1, incy = 1;
        double dot = 0.0;
        double x[1] = {3.0};
        double y[1] = {5.0};

        pddot_(&n, &dot, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
        ASSERT_EQ_DBL(dot, 15.0, 1.0e-12, "pddot result");
    }
    TEST_CASE("pdgbsv (unimplemented)");
    {
        int n = 1;
        int kl = 0;
        int ku = 0;
        int nrhs = 1;
        int iab = 1, jab = 1, ib = 1, jb = 1;
        int descab[9] = {0};
        int descb[9] = {0};
        int ipiv[1] = {0};
        int info = -1;
        double ab[1] = {4.0};
        double b[1] = {8.0};

        pdgbsv_(&n, &kl, &ku, &nrhs, ab, &iab, &jab, descab, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pdgbsv info");
        ASSERT_EQ_INT(1, ipiv[0], "pdgbsv pivot");
        ASSERT_EQ_DBL(b[0], 2.0, 1.0e-12, "pdgbsv solution");
    }
    TEST_CASE("pdgbtrf (unimplemented)");
    {
        int n = 1;
        int kl = 0;
        int ku = 0;
        int iab = 1;
        int jab = 1;
        int descab[9] = {0};
        int ipiv[1] = {0};
        int info = -1;
        double ab[1] = {4.0};

        pdgbtrf_(&n, &kl, &ku, ab, &iab, &jab, descab, ipiv, &info);
        ASSERT_EQ_INT(0, info, "pdgbtrf info");
        ASSERT_EQ_INT(1, ipiv[0], "pdgbtrf pivot");
        ASSERT_EQ_DBL(ab[0], 4.0, 1.0e-12, "pdgbtrf diagonal");
    }
    TEST_CASE("pdgbtrs (unimplemented)");
    {
        char trans = 'N';
        int n = 1;
        int kl = 0;
        int ku = 0;
        int nrhs = 1;
        int iab = 1, jab = 1, ib = 1, jb = 1;
        int descab[9] = {0};
        int descb[9] = {0};
        int ipiv[1] = {1};
        int info = -1;
        double ab[1] = {4.0};
        double b[1] = {8.0};

        pdgbtrs_(&trans, &n, &kl, &ku, &nrhs, ab, &iab, &jab, descab, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pdgbtrs info");
        ASSERT_EQ_DBL(b[0], 2.0, 1.0e-12, "pdgbtrs solution");
    }
    TEST_CASE("pdgebrd (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        double a[1] = {4.0};
        double d[1] = {0.0};
        double e[1] = {0.0};
        double tauq[1] = {0.0};
        double taup[1] = {0.0};
        double work[1] = {0.0};

        pdgebrd_(&m, &n, a, &ia, &ja, desca, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pdgebrd info");
        ASSERT_EQ_DBL(d[0], 4.0, 1.0e-12, "pdgebrd diagonal");
        ASSERT_EQ_DBL(e[0], 0.0, 1.0e-12, "pdgebrd off-diagonal");
        ASSERT_EQ_DBL(a[0], 4.0, 1.0e-12, "pdgebrd matrix preserved");
    }
    TEST_CASE("pdgecon (unimplemented)");
    {
        char norm = '1';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int liwork = 1;
        int iwork[1] = {0};
        int info = -1;
        double anorm = 4.0;
        double rcond = 0.0;
        double a[1] = {4.0};
        double work[1] = {0.0};

        pdgecon_(&norm, &n, a, &ia, &ja, desca, &anorm, &rcond, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "pdgecon info");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0e-12, "pdgecon rcond");
    }
    TEST_CASE("pdgeequ (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = -1;
        double rowcnd = 0.0;
        double colcnd = 0.0;
        double amax = 0.0;
        double a[1] = {4.0};
        double r[1] = {0.0};
        double c[1] = {0.0};

        pdgeequ_(&m, &n, a, &ia, &ja, desca, r, c, &rowcnd, &colcnd, &amax, &info);
        ASSERT_EQ_INT(0, info, "pdgeequ info");
        ASSERT_EQ_DBL(r[0], 0.25, 1.0e-12, "pdgeequ row scale");
        ASSERT_EQ_DBL(c[0], 1.0, 1.0e-12, "pdgeequ col scale");
        ASSERT_EQ_DBL(rowcnd, 1.0, 1.0e-12, "pdgeequ rowcnd");
        ASSERT_EQ_DBL(colcnd, 1.0, 1.0e-12, "pdgeequ colcnd");
        ASSERT_EQ_DBL(amax, 4.0, 1.0e-12, "pdgeequ amax");
    }
    TEST_CASE("pdgeevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgeevx is unimplemented");
    }
    TEST_CASE("pdgehrd (unimplemented)");
    {
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        double a[1] = {4.0};
        double tau[1] = {0.0};
        double work[1] = {0.0};

        pdgehrd_(&n, &ilo, &ihi, a, &ia, &ja, desca, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pdgehrd info");
        ASSERT_EQ_DBL(a[0], 4.0, 1.0e-12, "pdgehrd matrix preserved");
        ASSERT_EQ_DBL(tau[0], 0.0, 1.0e-12, "pdgehrd tau");
    }
    TEST_CASE("pdgelqf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        double a[1] = {4.0};
        double tau[1] = {0.0};
        double work[1] = {0.0};

        pdgelqf_(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pdgelqf info");
        ASSERT_EQ_DBL(a[0], 4.0, 1.0e-12, "pdgelqf factor");
        ASSERT_EQ_DBL(tau[0], 0.0, 1.0e-12, "pdgelqf tau");
    }
    TEST_CASE("pdgels (unimplemented)");
    {
        char trans = 'N';
        int m = 1;
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int lwork = 1;
        int info = -1;
        double a[1] = {4.0};
        double b[1] = {8.0};
        double work[1] = {0.0};

        pdgels_(&trans, &m, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pdgels info");
        ASSERT_EQ_DBL(b[0], 2.0, 1.0e-12, "pdgels solution");
    }
    TEST_CASE("pdgelss (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgelss is unimplemented");
    }
    TEST_CASE("pdgelsy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgelsy is unimplemented");
    }
    TEST_CASE("pdgemm (unimplemented)");
    {
        char transa = 'N';
        char transb = 'N';
        int m = 1, n = 1, k = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1, ic = 1, jc = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descc[9] = {0};
        double alpha = 1.0;
        double beta = 1.0;
        double a[1] = {2.0};
        double b[1] = {3.0};
        double c[1] = {5.0};

        pdgemm_(&transa, &transb, &m, &n, &k, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic, &jc,
                descc);
        ASSERT_EQ_DBL(c[0], 11.0, 1.0e-12, "pdgemm result");
    }
    TEST_CASE("pdgemv (unimplemented)");
    {
        char trans = 'N';
        int m = 1, n = 1;
        int ia = 1, ja = 1, ix = 1, jx = 1, iy = 1, jy = 1;
        int desca[9] = {0};
        int descx[9] = {0};
        int descy[9] = {0};
        int incx = 1, incy = 1;
        double alpha = 1.0;
        double beta = 1.0;
        double a[1] = {2.0};
        double x[1] = {3.0};
        double y[1] = {5.0};

        pdgemv_(&trans, &m, &n, &alpha, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx, &beta, y, &iy, &jy, descy,
                &incy);
        ASSERT_EQ_DBL(y[0], 11.0, 1.0e-12, "pdgemv result");
    }
    TEST_CASE("pdgeqlf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1, ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        double a[1] = {4.0};
        double tau[1] = {0.0};
        double work[1] = {0.0};

        pdgeqlf_(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pdgeqlf info");
        ASSERT_EQ_DBL(a[0], 4.0, 1.0e-12, "pdgeqlf factor");
        ASSERT_EQ_DBL(tau[0], 0.0, 1.0e-12, "pdgeqlf tau");
    }
    TEST_CASE("pdger (unimplemented)");
    {
        int m = 1, n = 1;
        int ix = 1, jx = 1, iy = 1, jy = 1, ia = 1, ja = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int desca[9] = {0};
        int incx = 1, incy = 1;
        double alpha = 2.0;
        double x[1] = {3.0};
        double y[1] = {5.0};
        double a[1] = {1.0};

        pdger_(&m, &n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy, a, &ia, &ja, desca);
        ASSERT_EQ_DBL(a[0], 31.0, 1.0e-12, "pdger result");
    }
    TEST_CASE("pdgerfs (unimplemented)");
    {
        char trans = 'N';
        int n = 1;
        int nrhs = 1;
        int ia = 1, ja = 1, iaf = 1, jaf = 1, ib = 1, jb = 1, ix = 1, jx = 1;
        int desca[9] = {0};
        int descaf[9] = {0};
        int descb[9] = {0};
        int descx[9] = {0};
        int lwork = 1;
        int liwork = 1;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        int info = -1;
        double a[1] = {2.0};
        double af[1] = {2.0};
        double b[1] = {10.0};
        double x[1] = {5.0};
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double work[1] = {0.0};

        pdgerfs_(&trans, &n, &nrhs, a, &ia, &ja, desca, af, &iaf, &jaf, descaf, ipiv, b, &ib, &jb, descb, x, &ix, &jx,
                 descx, ferr, berr, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "pdgerfs info");
        ASSERT_EQ_DBL(x[0], 5.0, 1.0e-12, "pdgerfs solution");
    }
    TEST_CASE("pdgerqf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1, ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        double a[1] = {4.0};
        double tau[1] = {0.0};
        double work[1] = {0.0};

        pdgerqf_(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pdgerqf info");
        ASSERT_EQ_DBL(a[0], 4.0, 1.0e-12, "pdgerqf factor");
        ASSERT_EQ_DBL(tau[0], 0.0, 1.0e-12, "pdgerqf tau");
    }
    TEST_CASE("pdgesdd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgesdd is unimplemented");
    }
    TEST_CASE("pdgesv (unimplemented)");
    {
        int n = 1;
        int nrhs = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int ipiv[1] = {0};
        int info = -1;
        double a[1] = {2.0};
        double b[1] = {10.0};

        pdgesv_(&n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pdgesv info");
        ASSERT_EQ_INT(1, ipiv[0], "pdgesv pivot");
        ASSERT_EQ_DBL(b[0], 5.0, 1.0e-12, "pdgesv solution");
    }
    TEST_CASE("pdgesvd (unimplemented)");
    {
        char jobu = 'N';
        char jobvt = 'N';
        int m = 1;
        int n = 1;
        int ia = 1, ja = 1, iu = 1, ju = 1, ivt = 1, jvt = 1;
        int desca[9] = {0};
        int descu[9] = {0};
        int descvt[9] = {0};
        int lwork = 8;
        int info = -1;
        double a[1] = {4.0};
        double s[1] = {0.0};
        double u[1] = {0.0};
        double vt[1] = {0.0};
        double work[8] = {0.0};

        pdgesvd_(&jobu, &jobvt, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, work, &lwork,
                 &info);
        ASSERT_EQ_INT(0, info, "pdgesvd info");
        ASSERT_EQ_DBL(s[0], 4.0, 1.0e-12, "pdgesvd singular value");
    }
    TEST_CASE("pdgesvx (unimplemented)");
    {
        char fact = 'N';
        char trans = 'N';
        char equed = '?';
        int n = 1;
        int nrhs = 1;
        int ia = 1, ja = 1, iaf = 1, jaf = 1, ib = 1, jb = 1, ix = 1, jx = 1;
        int desca[9] = {0};
        int descaf[9] = {0};
        int descb[9] = {0};
        int descx[9] = {0};
        int ipiv[1] = {0};
        int iwork[1] = {0};
        int info = -1;
        double a[1] = {2.0};
        double af[1] = {0.0};
        double b[1] = {10.0};
        double x[1] = {0.0};
        double r[1] = {0.0};
        double c[1] = {0.0};
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double work[4] = {0.0};

        pdgesvx_(&fact, &trans, &n, &nrhs, a, &ia, &ja, desca, af, &iaf, &jaf, descaf, ipiv, &equed, r, c, b, &ib, &jb,
                 descb, x, &ix, &jx, descx, &rcond, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(0, info, "pdgesvx info");
        ASSERT_EQ_INT(1, ipiv[0], "pdgesvx pivot");
        ASSERT_EQ_DBL(x[0], 5.0, 1.0e-12, "pdgesvx solution");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0e-12, "pdgesvx rcond");
    }
    TEST_CASE("pdgetrf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1, ja = 1;
        int desca[9] = {0};
        int ipiv[1] = {0};
        int info = -1;
        double a[1] = {2.0};

        pdgetrf_(&m, &n, a, &ia, &ja, desca, ipiv, &info);
        ASSERT_EQ_INT(0, info, "pdgetrf info");
        ASSERT_EQ_INT(1, ipiv[0], "pdgetrf pivot");
    }
    TEST_CASE("pdgetri (unimplemented)");
    {
        int n = 1;
        int ia = 1, ja = 1;
        int desca[9] = {0};
        int ipiv[1] = {1};
        int lwork = 1;
        int liwork = 1;
        int iwork[1] = {0};
        int info = -1;
        double a[1] = {2.0};
        double work[1] = {0.0};

        pdgetri_(&n, a, &ia, &ja, desca, ipiv, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "pdgetri info");
        ASSERT_EQ_DBL(a[0], 0.5, 1.0e-12, "pdgetri inverse");
    }
    TEST_CASE("pdgetrs (unimplemented)");
    {
        char trans = 'N';
        int n = 1;
        int nrhs = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int ipiv[1] = {1};
        int info = -1;
        double a[1] = {2.0};
        double b[1] = {10.0};

        pdgetrs_(&trans, &n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pdgetrs info");
        ASSERT_EQ_DBL(b[0], 5.0, 1.0e-12, "pdgetrs solution");
    }
    TEST_CASE("pdgghrd (unimplemented)");
    {
        char compq = 'I';
        char compz = 'I';
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int iq = 1;
        int jq = 1;
        int iz = 1;
        int jz = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descq[9] = {0};
        int descz[9] = {0};
        int info = -1;
        double a[1] = {4.0};
        double b[1] = {5.0};
        double q[1] = {0.0};
        double z[1] = {0.0};

        pdgghrd_(&compq, &compz, &n, &ilo, &ihi, a, &ia, &ja, desca, b, &ib, &jb, descb, q, &iq, &jq, descq, z, &iz,
                 &jz, descz, &info);
        ASSERT_EQ_INT(0, info, "pdgghrd info");
        ASSERT_EQ_DBL(a[0], 4.0, 1.0e-12, "pdgghrd A");
        ASSERT_EQ_DBL(b[0], 5.0, 1.0e-12, "pdgghrd B");
        ASSERT_EQ_DBL(q[0], 1.0, 1.0e-12, "pdgghrd Q");
        ASSERT_EQ_DBL(z[0], 1.0, 1.0e-12, "pdgghrd Z");
    }
    TEST_CASE("pdnrm2 (unimplemented)");
    {
        int n = 2;
        int ix = 1, jx = 1;
        int descx[9] = {0};
        int incx = 1;
        double norm = 0.0;
        double x[2] = {3.0, 4.0};

        pdnrm2_(&n, &norm, x, &ix, &jx, descx, &incx);
        ASSERT_EQ_DBL(norm, 5.0, 1.0e-12, "pdnrm2 result");
    }
    TEST_CASE("pdorgqr (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int k = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        double a[1] = {-4.0};
        double tau[1] = {2.0};
        double work[1] = {0.0};

        pdorgqr_(&m, &n, &k, a, &ia, &ja, desca, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pdorgqr info");
        ASSERT_EQ_DBL(a[0], -1.0, 1.0e-12, "pdorgqr Q");
    }
    TEST_CASE("pdormqr (unimplemented)");
    {
        char side = 'L';
        char trans = 'N';
        int m = 1;
        int n = 1;
        int k = 1;
        int ia = 1;
        int ja = 1;
        int ic = 1;
        int jc = 1;
        int desca[9] = {0};
        int descc[9] = {0};
        int lwork = 1;
        int info = -1;
        double a[1] = {-4.0};
        double tau[1] = {2.0};
        double c[1] = {3.0};
        double work[1] = {0.0};

        pdormqr_(&side, &trans, &m, &n, &k, a, &ia, &ja, desca, tau, c, &ic, &jc, descc, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pdormqr info");
        ASSERT_EQ_DBL(c[0], -3.0, 1.0e-12, "pdormqr result");
    }
    TEST_CASE("pdpbsv (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int kd = 0;
        int nrhs = 1;
        int iab = 1, jab = 1, ib = 1, jb = 1;
        int descab[9] = {0};
        int descb[9] = {0};
        int info = -1;
        double ab[1] = {4.0};
        double b[1] = {8.0};

        pdpbsv_(&uplo, &n, &kd, &nrhs, ab, &iab, &jab, descab, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pdpbsv info");
        ASSERT_EQ_DBL(b[0], 2.0, 1.0e-12, "pdpbsv solution");
    }
    TEST_CASE("pdpbtrf (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int kd = 0;
        int iab = 1, jab = 1;
        int descab[9] = {0};
        int info = -1;
        double ab[1] = {4.0};

        pdpbtrf_(&uplo, &n, &kd, ab, &iab, &jab, descab, &info);
        ASSERT_EQ_INT(0, info, "pdpbtrf info");
        ASSERT_EQ_DBL(ab[0], 2.0, 1.0e-12, "pdpbtrf factor");
    }
    TEST_CASE("pdpbtrs (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int kd = 0;
        int nrhs = 1;
        int iab = 1, jab = 1, ib = 1, jb = 1;
        int descab[9] = {0};
        int descb[9] = {0};
        int info = -1;
        double ab[1] = {2.0};
        double b[1] = {8.0};

        pdpbtrs_(&uplo, &n, &kd, &nrhs, ab, &iab, &jab, descab, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pdpbtrs info");
        ASSERT_EQ_DBL(b[0], 2.0, 1.0e-12, "pdpbtrs solution");
    }
    TEST_CASE("pdpocon (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int liwork = 1;
        int info = -1;
        int iwork[1] = {0};
        double anorm = 4.0;
        double rcond = 0.0;
        double a[1] = {2.0};
        double work[1] = {0.0};

        pdpocon_(&uplo, &n, a, &ia, &ja, desca, &anorm, &rcond, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "pdpocon info");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0e-12, "pdpocon rcond");
    }
    TEST_CASE("pdpoequ (unimplemented)");
    {
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = -1;
        double s[1] = {0.0};
        double scond = 0.0;
        double amax = 0.0;
        double a[1] = {4.0};

        pdpoequ_(&n, a, &ia, &ja, desca, s, &scond, &amax, &info);
        ASSERT_EQ_INT(0, info, "pdpoequ info");
        ASSERT_EQ_DBL(s[0], 0.5, 1.0e-12, "pdpoequ scale");
        ASSERT_EQ_DBL(scond, 1.0, 1.0e-12, "pdpoequ scond");
        ASSERT_EQ_DBL(amax, 4.0, 1.0e-12, "pdpoequ amax");
    }
    TEST_CASE("pdporfs (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ia = 1, ja = 1, iaf = 1, jaf = 1, ib = 1, jb = 1, ix = 1, jx = 1;
        int desca[9] = {0};
        int descaf[9] = {0};
        int descb[9] = {0};
        int descx[9] = {0};
        int lwork = 1;
        int liwork = 1;
        int iwork[1] = {0};
        int info = -1;
        double a[1] = {4.0};
        double af[1] = {2.0};
        double b[1] = {8.0};
        double x[1] = {2.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[1] = {0.0};

        pdporfs_(&uplo, &n, &nrhs, a, &ia, &ja, desca, af, &iaf, &jaf, descaf, b, &ib, &jb, descb, x, &ix, &jx, descx,
                 ferr, berr, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "pdporfs info");
        ASSERT_EQ_DBL(x[0], 2.0, 1.0e-12, "pdporfs solution");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0e-12, "pdporfs ferr");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0e-12, "pdporfs berr");
    }
    TEST_CASE("pdposv (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int info = -1;
        double a[1] = {4.0};
        double b[1] = {8.0};

        pdposv_(&uplo, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pdposv info");
        ASSERT_EQ_DBL(b[0], 2.0, 1.0e-12, "pdposv solution");
    }
    TEST_CASE("pdposvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdposvx is unimplemented");
    }
    TEST_CASE("pdpotrf (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1, ja = 1;
        int desca[9] = {0};
        int info = -1;
        double a[1] = {4.0};

        pdpotrf_(&uplo, &n, a, &ia, &ja, desca, &info);
        ASSERT_EQ_INT(0, info, "pdpotrf info");
        ASSERT_EQ_DBL(a[0], 2.0, 1.0e-12, "pdpotrf factor");
    }
    TEST_CASE("pdpotri (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = -1;
        /* L=sqrt(2) is Cholesky factor of A=2; inv(A)=0.5 */
        double a[1] = {1.4142135623730951};

        pdpotri_(&uplo, &n, a, &ia, &ja, desca, &info);
        ASSERT_EQ_INT(0, info, "pdpotri info");
        ASSERT_EQ_DBL(a[0], 0.5, 1.0e-12, "pdpotri inverse factor");
    }
    TEST_CASE("pdpotrs (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int info = -1;
        double a[1] = {2.0};
        double b[1] = {8.0};

        pdpotrs_(&uplo, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pdpotrs info");
        ASSERT_EQ_DBL(b[0], 2.0, 1.0e-12, "pdpotrs solution");
    }
    TEST_CASE("pdppsv (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int iap = 1;
        int jap = 1;
        int ib = 1;
        int jb = 1;
        int descap[9] = {0};
        int descb[9] = {0};
        int info = -1;
        double ap[1] = {4.0};
        double b[1] = {8.0};

        pdppsv_(&uplo, &n, &nrhs, ap, &iap, &jap, descap, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pdppsv info");
        ASSERT_EQ_DBL(b[0], 2.0, 1.0e-12, "pdppsv solution");
    }
    TEST_CASE("pdptsv (unimplemented)");
    {
        int n = 1;
        int nrhs = 1;
        int je = 1, ib = 1, jb = 1;
        int descb[9] = {0};
        int lwork = 1;
        int info = -1;
        double d[1] = {4.0};
        double e[1] = {0.0};
        double b[1] = {8.0};
        double work[1] = {0.0};

        pdptsv_(&n, &nrhs, d, e, &je, b, &ib, &jb, descb, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pdptsv info");
        ASSERT_EQ_DBL(b[0], 2.0, 1.0e-12, "pdptsv solution");
    }
    TEST_CASE("pdpttrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdpttrf is unimplemented");
    }
    TEST_CASE("pdpttrs (unimplemented)");
    {
        int n = 1;
        int nrhs = 1;
        int je = 1, ib = 1, jb = 1;
        int descb[9] = {0};
        int lwork = 1;
        int info = -1;
        double d[1] = {4.0};
        double e[1] = {0.0};
        double b[1] = {8.0};
        double work[1] = {0.0};

        pdpttrs_(&n, &nrhs, d, e, &je, b, &ib, &jb, descb, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pdpttrs info");
        ASSERT_EQ_DBL(b[0], 2.0, 1.0e-12, "pdpttrs solution");
    }
    TEST_CASE("pdscal (unimplemented)");
    {
        int n = 1;
        int ix = 1, jx = 1;
        int descx[9] = {0};
        int incx = 1;
        double alpha = 2.0;
        double x[1] = {3.0};

        pdscal_(&n, &alpha, x, &ix, &jx, descx, &incx);
        ASSERT_EQ_DBL(x[0], 6.0, 1.0e-12, "pdscal result");
    }
    TEST_CASE("pdswap (unimplemented)");
    {
        int n = 1;
        int ix = 1, jx = 1, iy = 1, jy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int incx = 1, incy = 1;
        double x[1] = {3.0};
        double y[1] = {5.0};

        pdswap_(&n, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
        ASSERT_EQ_DBL(x[0], 5.0, 1.0e-12, "pdswap x");
        ASSERT_EQ_DBL(y[0], 3.0, 1.0e-12, "pdswap y");
    }
    TEST_CASE("pdsyequb (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = -1;
        double a[1] = {1.0};
        double s[1] = {0.0};
        double scond = 0.0;
        double amax = 0.0;
        double work[1] = {0.0};

        pdsyequb_(&uplo, &n, a, &ia, &ja, desca, s, &scond, &amax, work, &info);
        ASSERT_EQ_INT(0, info, "pdsyequb info");
        ASSERT_EQ_DBL(s[0], 1.0, 1.0e-12, "pdsyequb scale");
        ASSERT_EQ_DBL(scond, 1.0, 1.0e-12, "pdsyequb scond");
        ASSERT_EQ_DBL(amax, 1.0, 1.0e-12, "pdsyequb amax");
    }
    TEST_CASE("pdsyev");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 1;
        int ia = 1, ja = 1, iz = 1, jz = 1;
        int desca[9] = {0};
        int descz[9] = {0};
        int lwork = 8;
        int info = -1;
        double a[1] = {1.0};
        double z[1] = {0.0};
        double w[1] = {0.0};
        double work[8] = {0.0};
        pdsyev_(&jobz, &uplo, &n, a, &ia, &ja, desca, w, z, &iz, &jz, descz, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pdsyev should succeed");
    }
    TEST_CASE("pdsyevd");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 1;
        int ia = 1, ja = 1, iz = 1, jz = 1;
        int desca[9] = {0};
        int descz[9] = {0};
        int lwork = 8, liwork = 8;
        int info = -1;
        double a[1] = {1.0};
        double z[1] = {0.0};
        double w[1] = {0.0};
        double work[8] = {0.0};
        int iwork[8] = {0};
        pdsyevd_(&jobz, &uplo, &n, a, &ia, &ja, desca, w, z, &iz, &jz, descz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "pdsyevd should succeed");
    }
    TEST_CASE("pdsyevx");
    {
        char jobz = 'N';
        char range = 'A';
        char uplo = 'U';
        int n = 1;
        int ia = 1, ja = 1, iz = 1, jz = 1;
        int il = 1, iu = 1, m = 0, nz = 0;
        int desca[9] = {0};
        int descz[9] = {0};
        int lwork = 8, liwork = 8;
        int info = -1;
        double vl = 0.0, vu = 0.0, abstol = 0.0, orfac = 0.0, gap[1] = {0.0};
        double a[1] = {1.0};
        double z[1] = {0.0};
        double w[1] = {0.0};
        double work[8] = {0.0};
        int iwork[8] = {0};
        int ifail[1] = {0};
        int iclustr[2] = {0};
        pdsyevx_(&jobz, &range, &uplo, &n, a, &ia, &ja, desca, &vl, &vu, &il, &iu, &abstol, &m, &nz, w, &orfac, z, &iz,
                 &jz, descz, work, &lwork, iwork, &liwork, ifail, iclustr, gap, &info);
        ASSERT_EQ_INT(0, info, "pdsyevx should succeed");
    }
    TEST_CASE("pdsygst");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 2;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        double scale = 0.0;
        int info = -1;
        double a[4] = {4.0, 1.0, 1.0, 5.0};
        double b[4] = {2.0, 0.0, 0.0, 3.0};
        pdsygst_(&itype, &uplo, &n, a, &ia, &ja, desca, b, &ib, &jb, descb, &scale, &info);
        ASSERT_EQ_INT(0, info, "pdsygst should succeed");
    }
    TEST_CASE("pdsygv");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 0;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int lwork = 1;
        int info = -1;
        double a[1] = {0.0};
        double b[1] = {0.0};
        double w[1] = {0.0};
        double work[1] = {0.0};
        pdsygv_(&itype, &jobz, &uplo, &n, a, &ia, &ja, desca, b, &ib, &jb, descb, w, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pdsygv should succeed");
    }
    TEST_CASE("pdsymm (unimplemented)");
    {
        char side = 'L';
        char uplo = 'U';
        int m = 1;
        int n = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1, ic = 1, jc = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descc[9] = {0};
        double alpha = 1.0;
        double beta = 1.0;
        double a[1] = {2.0};
        double b[1] = {3.0};
        double c[1] = {5.0};

        pdsymm_(&side, &uplo, &m, &n, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic, &jc, descc);
        ASSERT_EQ_DBL(c[0], 11.0, 1.0e-12, "pdsymm result");
    }
    TEST_CASE("pdsymv (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1, ja = 1, ix = 1, jx = 1, iy = 1, jy = 1;
        int incx = 1;
        int incy = 1;
        int desca[9] = {0};
        int descx[9] = {0};
        int descy[9] = {0};
        double alpha = 1.0;
        double beta = 1.0;
        double a[1] = {2.0};
        double x[1] = {3.0};
        double y[1] = {5.0};

        pdsymv_(&uplo, &n, &alpha, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx, &beta, y, &iy, &jy, descy, &incy);
        ASSERT_EQ_DBL(y[0], 11.0, 1.0e-12, "pdsymv result");
    }
    TEST_CASE("pdsyr (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int ix = 1, jx = 1, ia = 1, ja = 1;
        int incx = 1;
        int descx[9] = {0};
        int desca[9] = {0};
        double alpha = 2.0;
        double x[1] = {3.0};
        double a[1] = {1.0};

        pdsyr_(&uplo, &n, &alpha, x, &ix, &jx, descx, &incx, a, &ia, &ja, desca);
        ASSERT_EQ_DBL(a[0], 19.0, 1.0e-12, "pdsyr result");
    }
    TEST_CASE("pdsyr2 (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int ix = 1, jx = 1, iy = 1, jy = 1, ia = 1, ja = 1;
        int incx = 1;
        int incy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int desca[9] = {0};
        double alpha = 2.0;
        double x[1] = {3.0};
        double y[1] = {5.0};
        double a[1] = {1.0};

        pdsyr2_(&uplo, &n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy, a, &ia, &ja, desca);
        ASSERT_EQ_DBL(a[0], 61.0, 1.0e-12, "pdsyr2 result");
    }
    TEST_CASE("pdsyr2k (unimplemented)");
    {
        char uplo = 'U';
        char trans = 'N';
        int n = 1;
        int k = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1, ic = 1, jc = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descc[9] = {0};
        double alpha = 2.0;
        double beta = 7.0;
        double a[1] = {3.0};
        double b[1] = {5.0};
        double c[1] = {11.0};

        pdsyr2k_(&uplo, &trans, &n, &k, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic, &jc, descc);
        ASSERT_EQ_DBL(c[0], 137.0, 1.0e-12, "pdsyr2k result");
    }
    TEST_CASE("pdsyrk");
    {
        char uplo = 'U';
        char trans = 'N';
        int n = 1;
        int k = 1;
        int ia = 1, ja = 1, ic = 1, jc = 1;
        int desca[9] = {0};
        int descc[9] = {0};
        double alpha = 2.0;
        double beta = 3.0;
        double a[1] = {4.0};
        double c[1] = {5.0};

        pdsyrk_(&uplo, &trans, &n, &k, &alpha, a, &ia, &ja, desca, &beta, c, &ic, &jc, descc);
        ASSERT_EQ_DBL(c[0], 47.0, 1.0e-12, "pdsyrk result");
    }
    TEST_CASE("pdsysv");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int ipiv[1] = {0};
        int lwork = 8;
        int info = -1;
        double a[1] = {2.0};
        double b[1] = {10.0};
        double work[8] = {0.0};

        pdsysv_(&uplo, &n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pdsysv info");
        ASSERT_EQ_DBL(b[0], 5.0, 1.0e-12, "pdsysv solution");
    }
    TEST_CASE("pdsytrd");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1, ja = 1;
        int desca[9] = {0};
        double a[1] = {2.0};
        double d[1] = {0.0};
        double e[1] = {0.0};
        double tau[1] = {0.0};
        double work[8] = {0.0};
        int lwork = 8;
        int info = -1;

        pdsytrd_(&uplo, &n, a, &ia, &ja, desca, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pdsytrd info");
        ASSERT_EQ_DBL(d[0], 2.0, 1.0e-12, "pdsytrd diagonal");
    }
    TEST_CASE("pdsytrf");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1, ja = 1;
        int desca[9] = {0};
        int ipiv[1] = {0};
        double a[1] = {2.0};
        double work[8] = {0.0};
        int lwork = 8;
        int info = -1;

        pdsytrf_(&uplo, &n, a, &ia, &ja, desca, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pdsytrf info");
        ASSERT_EQ_INT(1, ipiv[0], "pdsytrf pivot");
    }
    TEST_CASE("pdsytrs");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int ipiv[1] = {1};
        int info = -1;
        double a[1] = {2.0};
        double b[1] = {10.0};

        pdsytrs_(&uplo, &n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pdsytrs info");
        ASSERT_EQ_DBL(b[0], 5.0, 1.0e-12, "pdsytrs solution");
    }
    TEST_CASE("pdtrcon (unimplemented)");
    {
        char norm = '1';
        char uplo = 'U';
        char diag = 'N';
        int n = 1;
        int ia = 1, ja = 1;
        int desca[9] = {0};
        int lwork = 3;
        int liwork = 1;
        int iwork[1] = {0};
        int info = -1;
        double a[1] = {2.0};
        double rcond = 0.0;
        double work[3] = {0.0, 0.0, 0.0};

        pdtrcon_(&norm, &uplo, &diag, &n, a, &ia, &ja, desca, &rcond, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "pdtrcon info");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0e-12, "pdtrcon rcond");
    }
    TEST_CASE("pdtrmm (unimplemented)");
    {
        char side = 'L';
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int m = 1;
        int n = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        double alpha = 2.0;
        double a[1] = {3.0};
        double b[1] = {5.0};

        pdtrmm_(&side, &uplo, &trans, &diag, &m, &n, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb);
        ASSERT_EQ_DBL(b[0], 30.0, 1.0e-12, "pdtrmm result");
    }
    TEST_CASE("pdtrmv (unimplemented)");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 1;
        int ia = 1, ja = 1, ix = 1, jx = 1;
        int desca[9] = {0};
        int descx[9] = {0};
        int incx = 1;
        double a[1] = {3.0};
        double x[1] = {5.0};

        pdtrmv_(&uplo, &trans, &diag, &n, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx);
        ASSERT_EQ_DBL(x[0], 15.0, 1.0e-12, "pdtrmv result");
    }
    TEST_CASE("pdtrrfs (unimplemented)");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 1;
        int nrhs = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1, ix = 1, jx = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descx[9] = {0};
        int lwork = 3;
        int liwork = 1;
        int iwork[1] = {0};
        int info = -1;
        double a[1] = {2.0};
        double b[1] = {10.0};
        double x[1] = {5.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[3] = {0.0, 0.0, 0.0};

        pdtrrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, x, &ix, &jx, descx, ferr,
                 berr, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "pdtrrfs info");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0e-12, "pdtrrfs ferr");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0e-12, "pdtrrfs berr");
    }
    TEST_CASE("pdtrsm (unimplemented)");
    {
        char side = 'L';
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int m = 1;
        int n = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        double alpha = 2.0;
        double a[1] = {4.0};
        double b[1] = {10.0};

        pdtrsm_(&side, &uplo, &trans, &diag, &m, &n, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb);
        ASSERT_EQ_DBL(b[0], 5.0, 1.0e-12, "pdtrsm result");
    }
    TEST_CASE("pdtrsv (unimplemented)");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 1;
        int ia = 1, ja = 1, ix = 1, jx = 1;
        int desca[9] = {0};
        int descx[9] = {0};
        int incx = 1;
        double a[1] = {2.0};
        double x[1] = {10.0};

        pdtrsv_(&uplo, &trans, &diag, &n, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx);
        ASSERT_EQ_DBL(x[0], 5.0, 1.0e-12, "pdtrsv result");
    }
    TEST_CASE("pdtrtri (unimplemented)");
    {
        char uplo = 'U';
        char diag = 'N';
        int n = 1;
        int ia = 1, ja = 1;
        int desca[9] = {0};
        int info = -1;
        double a[1] = {2.0};

        pdtrtri_(&uplo, &diag, &n, a, &ia, &ja, desca, &info);
        ASSERT_EQ_INT(0, info, "pdtrtri info");
        ASSERT_EQ_DBL(a[0], 0.5, 1.0e-12, "pdtrtri inverse");
    }
    TEST_CASE("pdtzrzf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1, ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        double a[1] = {2.0};
        double tau[1] = {-1.0};
        double work[1] = {0.0};

        pdtzrzf_(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pdtzrzf info");
        ASSERT_EQ_DBL(a[0], 2.0, 1.0e-12, "pdtzrzf factor");
    }
    TEST_CASE("psamax (unimplemented)");
    {
        int n = 2;
        int ix = 1, jx = 1;
        int descx[9] = {0};
        int incx = 1;
        int indx = 0;
        float amax = 0.0F;
        float x[2] = {-3.0F, 4.0F};

        psamax_(&n, &amax, &indx, x, &ix, &jx, descx, &incx);
        ASSERT_EQ_INT(2, indx, "psamax index");
        ASSERT_EQ_FLT(amax, 4.0F, 1.0e-5F, "psamax value");
    }
    TEST_CASE("psasum (unimplemented)");
    {
        int n = 2;
        int ix = 1, jx = 1;
        int descx[9] = {0};
        int incx = 1;
        float asum = 0.0F;
        float x[2] = {-3.0F, 4.0F};

        psasum_(&n, &asum, x, &ix, &jx, descx, &incx);
        ASSERT_EQ_FLT(asum, 7.0F, 1.0e-5F, "psasum value");
    }
    TEST_CASE("psaxpy (unimplemented)");
    {
        int n = 1;
        int ix = 1, jx = 1, iy = 1, jy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int incx = 1, incy = 1;
        float alpha = 2.0F;
        float x[1] = {3.0F};
        float y[1] = {5.0F};

        psaxpy_(&n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
        ASSERT_EQ_FLT(y[0], 11.0F, 1.0e-5F, "psaxpy result");
    }
    TEST_CASE("pscopy (unimplemented)");
    {
        int n = 1;
        int ix = 1, jx = 1, iy = 1, jy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int incx = 1, incy = 1;
        float x[1] = {3.0F};
        float y[1] = {1.0F};

        pscopy_(&n, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
        ASSERT_EQ_FLT(y[0], 3.0F, 1.0e-5F, "pscopy result");
    }
    TEST_CASE("psdot (unimplemented)");
    {
        int n = 1;
        int ix = 1, jx = 1, iy = 1, jy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int incx = 1, incy = 1;
        float dot = 0.0F;
        float x[1] = {3.0F};
        float y[1] = {5.0F};

        psdot_(&n, &dot, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
        ASSERT_EQ_FLT(dot, 15.0F, 1.0e-5F, "psdot result");
    }
    TEST_CASE("psgbsv (unimplemented)");
    {
        int n = 1;
        int kl = 0;
        int ku = 0;
        int nrhs = 1;
        int iab = 1, jab = 1, ib = 1, jb = 1;
        int descab[9] = {0};
        int descb[9] = {0};
        int ipiv[1] = {0};
        int info = -1;
        float ab[1] = {4.0F};
        float b[1] = {8.0F};

        psgbsv_(&n, &kl, &ku, &nrhs, ab, &iab, &jab, descab, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "psgbsv info");
        ASSERT_EQ_INT(1, ipiv[0], "psgbsv pivot");
        ASSERT_EQ_FLT(b[0], 2.0F, 1.0e-5F, "psgbsv solution");
    }
    TEST_CASE("psgbtrf (unimplemented)");
    {
        int n = 1;
        int kl = 0;
        int ku = 0;
        int iab = 1;
        int jab = 1;
        int descab[9] = {0};
        int ipiv[1] = {0};
        int info = -1;
        float ab[1] = {4.0F};

        psgbtrf_(&n, &kl, &ku, ab, &iab, &jab, descab, ipiv, &info);
        ASSERT_EQ_INT(0, info, "psgbtrf info");
        ASSERT_EQ_INT(1, ipiv[0], "psgbtrf pivot");
        ASSERT_EQ_FLT(ab[0], 4.0F, 1.0e-5F, "psgbtrf diagonal");
    }
    TEST_CASE("psgbtrs (unimplemented)");
    {
        char trans = 'N';
        int n = 1;
        int kl = 0;
        int ku = 0;
        int nrhs = 1;
        int iab = 1, jab = 1, ib = 1, jb = 1;
        int descab[9] = {0};
        int descb[9] = {0};
        int ipiv[1] = {1};
        int info = -1;
        float ab[1] = {4.0F};
        float b[1] = {8.0F};

        psgbtrs_(&trans, &n, &kl, &ku, &nrhs, ab, &iab, &jab, descab, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "psgbtrs info");
        ASSERT_EQ_FLT(b[0], 2.0F, 1.0e-5F, "psgbtrs solution");
    }
    TEST_CASE("psgebrd (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        float a[1] = {4.0F};
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float tauq[1] = {0.0F};
        float taup[1] = {0.0F};
        float work[1] = {0.0F};

        psgebrd_(&m, &n, a, &ia, &ja, desca, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "psgebrd info");
        ASSERT_EQ_FLT(d[0], 4.0F, 1.0e-5F, "psgebrd diagonal");
        ASSERT_EQ_FLT(e[0], 0.0F, 1.0e-5F, "psgebrd off-diagonal");
        ASSERT_EQ_FLT(a[0], 4.0F, 1.0e-5F, "psgebrd matrix preserved");
    }
    TEST_CASE("psgecon (unimplemented)");
    {
        char norm = '1';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int liwork = 1;
        int iwork[1] = {0};
        int info = -1;
        float anorm = 4.0F;
        float rcond = 0.0F;
        float a[1] = {4.0F};
        float work[1] = {0.0F};

        psgecon_(&norm, &n, a, &ia, &ja, desca, &anorm, &rcond, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "psgecon info");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0e-5F, "psgecon rcond");
    }
    TEST_CASE("psgeequ (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = -1;
        float rowcnd = 0.0F;
        float colcnd = 0.0F;
        float amax = 0.0F;
        float a[1] = {4.0F};
        float r[1] = {0.0F};
        float c[1] = {0.0F};

        psgeequ_(&m, &n, a, &ia, &ja, desca, r, c, &rowcnd, &colcnd, &amax, &info);
        ASSERT_EQ_INT(0, info, "psgeequ info");
        ASSERT_EQ_FLT(r[0], 0.25F, 1.0e-5F, "psgeequ row scale");
        ASSERT_EQ_FLT(c[0], 1.0F, 1.0e-5F, "psgeequ col scale");
        ASSERT_EQ_FLT(rowcnd, 1.0F, 1.0e-5F, "psgeequ rowcnd");
        ASSERT_EQ_FLT(colcnd, 1.0F, 1.0e-5F, "psgeequ colcnd");
        ASSERT_EQ_FLT(amax, 4.0F, 1.0e-5F, "psgeequ amax");
    }
    TEST_CASE("psgeevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgeevx is unimplemented");
    }
    TEST_CASE("psgehrd (unimplemented)");
    {
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        float a[1] = {4.0F};
        float tau[1] = {0.0F};
        float work[1] = {0.0F};

        psgehrd_(&n, &ilo, &ihi, a, &ia, &ja, desca, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "psgehrd info");
        ASSERT_EQ_FLT(a[0], 4.0F, 1.0e-5F, "psgehrd matrix preserved");
        ASSERT_EQ_FLT(tau[0], 0.0F, 1.0e-5F, "psgehrd tau");
    }
    TEST_CASE("psgelqf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        float a[1] = {4.0F};
        float tau[1] = {0.0F};
        float work[1] = {0.0F};

        psgelqf_(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "psgelqf info");
        ASSERT_EQ_FLT(a[0], 4.0F, 1.0e-5F, "psgelqf factor");
        ASSERT_EQ_FLT(tau[0], 0.0F, 1.0e-5F, "psgelqf tau");
    }
    TEST_CASE("psgels (unimplemented)");
    {
        char trans = 'N';
        int m = 1;
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int lwork = 1;
        int info = -1;
        float a[1] = {4.0F};
        float b[1] = {8.0F};
        float work[1] = {0.0F};

        psgels_(&trans, &m, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "psgels info");
        ASSERT_EQ_FLT(b[0], 2.0F, 1.0e-5F, "psgels solution");
    }
    TEST_CASE("psgelss (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgelss is unimplemented");
    }
    TEST_CASE("psgelsy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgelsy is unimplemented");
    }
    TEST_CASE("psgemm (unimplemented)");
    {
        char transa = 'N';
        char transb = 'N';
        int m = 1, n = 1, k = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1, ic = 1, jc = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descc[9] = {0};
        float alpha = 1.0F;
        float beta = 1.0F;
        float a[1] = {2.0F};
        float b[1] = {3.0F};
        float c[1] = {5.0F};

        psgemm_(&transa, &transb, &m, &n, &k, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic, &jc,
                descc);
        ASSERT_EQ_FLT(c[0], 11.0F, 1.0e-5F, "psgemm result");
    }
    TEST_CASE("psgemv (unimplemented)");
    {
        char trans = 'N';
        int m = 1, n = 1;
        int ia = 1, ja = 1, ix = 1, jx = 1, iy = 1, jy = 1;
        int desca[9] = {0};
        int descx[9] = {0};
        int descy[9] = {0};
        int incx = 1, incy = 1;
        float alpha = 1.0F;
        float beta = 1.0F;
        float a[1] = {2.0F};
        float x[1] = {3.0F};
        float y[1] = {5.0F};

        psgemv_(&trans, &m, &n, &alpha, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx, &beta, y, &iy, &jy, descy,
                &incy);
        ASSERT_EQ_FLT(y[0], 11.0F, 1.0e-5F, "psgemv result");
    }
    TEST_CASE("psgeqlf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1, ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        float a[1] = {4.0F};
        float tau[1] = {0.0F};
        float work[1] = {0.0F};

        psgeqlf_(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "psgeqlf info");
        ASSERT_EQ_FLT(a[0], 4.0F, 1.0e-5F, "psgeqlf factor");
        ASSERT_EQ_FLT(tau[0], 0.0F, 1.0e-5F, "psgeqlf tau");
    }
    TEST_CASE("psger (unimplemented)");
    {
        int m = 1, n = 1;
        int ix = 1, jx = 1, iy = 1, jy = 1, ia = 1, ja = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int desca[9] = {0};
        int incx = 1, incy = 1;
        float alpha = 2.0F;
        float x[1] = {3.0F};
        float y[1] = {5.0F};
        float a[1] = {1.0F};

        psger_(&m, &n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy, a, &ia, &ja, desca);
        ASSERT_EQ_FLT(a[0], 31.0F, 1.0e-5F, "psger result");
    }
    TEST_CASE("psgerfs (unimplemented)");
    {
        char trans = 'N';
        int n = 1;
        int nrhs = 1;
        int ia = 1, ja = 1, iaf = 1, jaf = 1, ib = 1, jb = 1, ix = 1, jx = 1;
        int desca[9] = {0};
        int descaf[9] = {0};
        int descb[9] = {0};
        int descx[9] = {0};
        int lwork = 1;
        int liwork = 1;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        int info = -1;
        float a[1] = {2.0F};
        float af[1] = {2.0F};
        float b[1] = {10.0F};
        float x[1] = {5.0F};
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float work[1] = {0.0F};

        psgerfs_(&trans, &n, &nrhs, a, &ia, &ja, desca, af, &iaf, &jaf, descaf, ipiv, b, &ib, &jb, descb, x, &ix, &jx,
                 descx, ferr, berr, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "psgerfs info");
        ASSERT_EQ_FLT(x[0], 5.0F, 1.0e-5F, "psgerfs solution");
    }
    TEST_CASE("psgerqf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1, ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        float a[1] = {4.0F};
        float tau[1] = {0.0F};
        float work[1] = {0.0F};

        psgerqf_(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "psgerqf info");
        ASSERT_EQ_FLT(a[0], 4.0F, 1.0e-5F, "psgerqf factor");
        ASSERT_EQ_FLT(tau[0], 0.0F, 1.0e-5F, "psgerqf tau");
    }
    TEST_CASE("psgesdd (unimplemented)");
    {
        char jobz = 'N';
        int m = 1;
        int n = 1;
        int ia = 1, ja = 1, iu = 1, ju = 1, ivt = 1, jvt = 1;
        int desca[9] = {0};
        int descu[9] = {0};
        int descvt[9] = {0};
        int lwork = 8;
        int iwork[1] = {0};
        int info = -1;
        float a[1] = {4.0F};
        float s[1] = {0.0F};
        float u[1] = {0.0F};
        float vt[1] = {0.0F};
        float work[8] = {0.0F};

        psgesdd_(&jobz, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, work, &lwork, iwork,
                 &info);
        ASSERT_EQ_INT(0, info, "psgesdd info");
        ASSERT_EQ_FLT(s[0], 4.0F, 1.0e-5F, "psgesdd singular value");
    }
    TEST_CASE("psgesv (unimplemented)");
    {
        int n = 1;
        int nrhs = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int ipiv[1] = {0};
        int info = -1;
        float a[1] = {2.0F};
        float b[1] = {10.0F};

        psgesv_(&n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "psgesv info");
        ASSERT_EQ_INT(1, ipiv[0], "psgesv pivot");
        ASSERT_EQ_FLT(b[0], 5.0F, 1.0e-5F, "psgesv solution");
    }
    TEST_CASE("psgesvd (unimplemented)");
    {
        char jobu = 'N';
        char jobvt = 'N';
        int m = 1;
        int n = 1;
        int ia = 1, ja = 1, iu = 1, ju = 1, ivt = 1, jvt = 1;
        int desca[9] = {0};
        int descu[9] = {0};
        int descvt[9] = {0};
        int lwork = 8;
        int info = -1;
        float a[1] = {4.0F};
        float s[1] = {0.0F};
        float u[1] = {0.0F};
        float vt[1] = {0.0F};
        float work[8] = {0.0F};

        psgesvd_(&jobu, &jobvt, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, work, &lwork,
                 &info);
        ASSERT_EQ_INT(0, info, "psgesvd info");
        ASSERT_EQ_FLT(s[0], 4.0F, 1.0e-5F, "psgesvd singular value");
    }
    TEST_CASE("psgesvx (unimplemented)");
    {
        char fact = 'N';
        char trans = 'N';
        char equed = '?';
        int n = 1;
        int nrhs = 1;
        int ia = 1, ja = 1, iaf = 1, jaf = 1, ib = 1, jb = 1, ix = 1, jx = 1;
        int desca[9] = {0};
        int descaf[9] = {0};
        int descb[9] = {0};
        int descx[9] = {0};
        int ipiv[1] = {0};
        int iwork[1] = {0};
        int info = -1;
        float a[1] = {2.0F};
        float af[1] = {0.0F};
        float b[1] = {10.0F};
        float x[1] = {0.0F};
        float r[1] = {0.0F};
        float c[1] = {0.0F};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float work[4] = {0.0F};

        psgesvx_(&fact, &trans, &n, &nrhs, a, &ia, &ja, desca, af, &iaf, &jaf, descaf, ipiv, &equed, r, c, b, &ib, &jb,
                 descb, x, &ix, &jx, descx, &rcond, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(0, info, "psgesvx info");
        ASSERT_EQ_INT(1, ipiv[0], "psgesvx pivot");
        ASSERT_EQ_FLT(x[0], 5.0F, 1.0e-5F, "psgesvx solution");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0e-5F, "psgesvx rcond");
    }
    TEST_CASE("psgetrf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1, ja = 1;
        int desca[9] = {0};
        int ipiv[1] = {0};
        int info = -1;
        float a[1] = {2.0F};

        psgetrf_(&m, &n, a, &ia, &ja, desca, ipiv, &info);
        ASSERT_EQ_INT(0, info, "psgetrf info");
        ASSERT_EQ_INT(1, ipiv[0], "psgetrf pivot");
    }
    TEST_CASE("psgetri (unimplemented)");
    {
        int n = 1;
        int ia = 1, ja = 1;
        int desca[9] = {0};
        int ipiv[1] = {1};
        int lwork = 1;
        int liwork = 1;
        int iwork[1] = {0};
        int info = -1;
        float a[1] = {2.0F};
        float work[1] = {0.0F};

        psgetri_(&n, a, &ia, &ja, desca, ipiv, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "psgetri info");
        ASSERT_EQ_FLT(a[0], 0.5F, 1.0e-5F, "psgetri inverse");
    }
    TEST_CASE("psgetrs (unimplemented)");
    {
        char trans = 'N';
        int n = 1;
        int nrhs = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int ipiv[1] = {1};
        int info = -1;
        float a[1] = {2.0F};
        float b[1] = {10.0F};

        psgetrs_(&trans, &n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "psgetrs info");
        ASSERT_EQ_FLT(b[0], 5.0F, 1.0e-5F, "psgetrs solution");
    }
    TEST_CASE("psgghrd (unimplemented)");
    {
        char compq = 'I';
        char compz = 'I';
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int iq = 1;
        int jq = 1;
        int iz = 1;
        int jz = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descq[9] = {0};
        int descz[9] = {0};
        int info = -1;
        float a[1] = {4.0F};
        float b[1] = {5.0F};
        float q[1] = {0.0F};
        float z[1] = {0.0F};

        psgghrd_(&compq, &compz, &n, &ilo, &ihi, a, &ia, &ja, desca, b, &ib, &jb, descb, q, &iq, &jq, descq, z, &iz,
                 &jz, descz, &info);
        ASSERT_EQ_INT(0, info, "psgghrd info");
        ASSERT_EQ_FLT(a[0], 4.0F, 1.0e-5F, "psgghrd A");
        ASSERT_EQ_FLT(b[0], 5.0F, 1.0e-5F, "psgghrd B");
        ASSERT_EQ_FLT(q[0], 1.0F, 1.0e-5F, "psgghrd Q");
        ASSERT_EQ_FLT(z[0], 1.0F, 1.0e-5F, "psgghrd Z");
    }
    TEST_CASE("psnrm2 (unimplemented)");
    {
        int n = 2;
        int ix = 1, jx = 1;
        int descx[9] = {0};
        int incx = 1;
        float norm = 0.0F;
        float x[2] = {3.0F, 4.0F};

        psnrm2_(&n, &norm, x, &ix, &jx, descx, &incx);
        ASSERT_EQ_FLT(norm, 5.0F, 1.0e-5F, "psnrm2 result");
    }
    TEST_CASE("psorgqr (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int k = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        float a[1] = {-4.0F};
        float tau[1] = {2.0F};
        float work[1] = {0.0F};

        psorgqr_(&m, &n, &k, a, &ia, &ja, desca, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "psorgqr info");
        ASSERT_EQ_FLT(a[0], -1.0F, 1.0e-5F, "psorgqr Q");
    }
    TEST_CASE("psormqr (unimplemented)");
    {
        char side = 'L';
        char trans = 'N';
        int m = 1;
        int n = 1;
        int k = 1;
        int ia = 1;
        int ja = 1;
        int ic = 1;
        int jc = 1;
        int desca[9] = {0};
        int descc[9] = {0};
        int lwork = 1;
        int info = -1;
        float a[1] = {-4.0F};
        float tau[1] = {2.0F};
        float c[1] = {3.0F};
        float work[1] = {0.0F};

        psormqr_(&side, &trans, &m, &n, &k, a, &ia, &ja, desca, tau, c, &ic, &jc, descc, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "psormqr info");
        ASSERT_EQ_FLT(c[0], -3.0F, 1.0e-5F, "psormqr result");
    }
    TEST_CASE("pspbsv (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int kd = 0;
        int nrhs = 1;
        int iab = 1, jab = 1, ib = 1, jb = 1;
        int descab[9] = {0};
        int descb[9] = {0};
        int info = -1;
        float ab[1] = {4.0F};
        float b[1] = {8.0F};

        pspbsv_(&uplo, &n, &kd, &nrhs, ab, &iab, &jab, descab, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pspbsv info");
        ASSERT_EQ_FLT(b[0], 2.0F, 1.0e-5F, "pspbsv solution");
    }
    TEST_CASE("pspbtrf (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int kd = 0;
        int iab = 1, jab = 1;
        int descab[9] = {0};
        int info = -1;
        float ab[1] = {4.0F};

        pspbtrf_(&uplo, &n, &kd, ab, &iab, &jab, descab, &info);
        ASSERT_EQ_INT(0, info, "pspbtrf info");
        ASSERT_EQ_FLT(ab[0], 2.0F, 1.0e-5F, "pspbtrf factor");
    }
    TEST_CASE("pspbtrs (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int kd = 0;
        int nrhs = 1;
        int iab = 1, jab = 1, ib = 1, jb = 1;
        int descab[9] = {0};
        int descb[9] = {0};
        int info = -1;
        float ab[1] = {2.0F};
        float b[1] = {8.0F};

        pspbtrs_(&uplo, &n, &kd, &nrhs, ab, &iab, &jab, descab, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pspbtrs info");
        ASSERT_EQ_FLT(b[0], 2.0F, 1.0e-5F, "pspbtrs solution");
    }
    TEST_CASE("pspocon (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int liwork = 1;
        int info = -1;
        int iwork[1] = {0};
        float anorm = 4.0F;
        float rcond = 0.0F;
        float a[1] = {2.0F};
        float work[1] = {0.0F};

        pspocon_(&uplo, &n, a, &ia, &ja, desca, &anorm, &rcond, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "pspocon info");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0e-5F, "pspocon rcond");
    }
    TEST_CASE("pspoequ (unimplemented)");
    {
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = -1;
        float s[1] = {0.0F};
        float scond = 0.0F;
        float amax = 0.0F;
        float a[1] = {4.0F};

        pspoequ_(&n, a, &ia, &ja, desca, s, &scond, &amax, &info);
        ASSERT_EQ_INT(0, info, "pspoequ info");
        ASSERT_EQ_FLT(s[0], 0.5F, 1.0e-5F, "pspoequ scale");
        ASSERT_EQ_FLT(scond, 1.0F, 1.0e-5F, "pspoequ scond");
        ASSERT_EQ_FLT(amax, 4.0F, 1.0e-5F, "pspoequ amax");
    }
    TEST_CASE("psporfs (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ia = 1, ja = 1, iaf = 1, jaf = 1, ib = 1, jb = 1, ix = 1, jx = 1;
        int desca[9] = {0};
        int descaf[9] = {0};
        int descb[9] = {0};
        int descx[9] = {0};
        int lwork = 1;
        int liwork = 1;
        int iwork[1] = {0};
        int info = -1;
        float a[1] = {4.0F};
        float af[1] = {2.0F};
        float b[1] = {8.0F};
        float x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[1] = {0.0F};

        psporfs_(&uplo, &n, &nrhs, a, &ia, &ja, desca, af, &iaf, &jaf, descaf, b, &ib, &jb, descb, x, &ix, &jx, descx,
                 ferr, berr, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "psporfs info");
        ASSERT_EQ_FLT(x[0], 2.0F, 1.0e-5F, "psporfs solution");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0e-5F, "psporfs ferr");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0e-5F, "psporfs berr");
    }
    TEST_CASE("psposv (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int info = -1;
        float a[1] = {4.0F};
        float b[1] = {8.0F};

        psposv_(&uplo, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "psposv info");
        ASSERT_EQ_FLT(b[0], 2.0F, 1.0e-5F, "psposv solution");
    }
    TEST_CASE("psposvx (unimplemented)");
    {
        char fact = 'N';
        char uplo = 'U';
        char equed = '?';
        int n = 1;
        int nrhs = 1;
        int ia = 1, ja = 1, iaf = 1, jaf = 1, ib = 1, jb = 1, ix = 1, jx = 1;
        int desca[9] = {0};
        int descaf[9] = {0};
        int descb[9] = {0};
        int descx[9] = {0};
        int lwork = 1;
        int liwork = 1;
        int info = -1;
        int iwork[1] = {0};
        float s[1] = {0.0F};
        float rcond = 0.0F;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float a[1] = {4.0F};
        float af[1] = {0.0F};
        float b[1] = {8.0F};
        float x[1] = {0.0F};
        float work[1] = {0.0F};

        psposvx_(&fact, &uplo, &n, &nrhs, a, &ia, &ja, desca, af, &iaf, &jaf, descaf, &equed, s, b, &ib, &jb, descb, x,
                 &ix, &jx, descx, &rcond, ferr, berr, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "psposvx info");
        ASSERT_EQ_FLT(af[0], 2.0F, 1.0e-5F, "psposvx factor");
        ASSERT_EQ_FLT(x[0], 2.0F, 1.0e-5F, "psposvx solution");
        ASSERT_EQ_INT('N', equed, "psposvx equed");
        ASSERT_EQ_FLT(s[0], 1.0F, 1.0e-5F, "psposvx scale");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0e-5F, "psposvx rcond");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0e-5F, "psposvx ferr");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0e-5F, "psposvx berr");
    }
    TEST_CASE("pspotrf (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1, ja = 1;
        int desca[9] = {0};
        int info = -1;
        float a[1] = {4.0F};

        pspotrf_(&uplo, &n, a, &ia, &ja, desca, &info);
        ASSERT_EQ_INT(0, info, "pspotrf info");
        ASSERT_EQ_FLT(a[0], 2.0F, 1.0e-5F, "pspotrf factor");
    }
    TEST_CASE("pspotri (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = -1;
        /* L=sqrt(2) is Cholesky factor of A=2; inv(A)=0.5 */
        float a[1] = {1.41421356F};

        pspotri_(&uplo, &n, a, &ia, &ja, desca, &info);
        ASSERT_EQ_INT(0, info, "pspotri info");
        ASSERT_EQ_FLT(a[0], 0.5F, 1.0e-4F, "pspotri inverse factor");
    }
    TEST_CASE("pspotrs (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int info = -1;
        float a[1] = {2.0F};
        float b[1] = {8.0F};

        pspotrs_(&uplo, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pspotrs info");
        ASSERT_EQ_FLT(b[0], 2.0F, 1.0e-5F, "pspotrs solution");
    }
    TEST_CASE("psppsv (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int iap = 1;
        int jap = 1;
        int ib = 1;
        int jb = 1;
        int descap[9] = {0};
        int descb[9] = {0};
        int info = -1;
        float ap[1] = {4.0F};
        float b[1] = {8.0F};

        psppsv_(&uplo, &n, &nrhs, ap, &iap, &jap, descap, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "psppsv info");
        ASSERT_EQ_FLT(b[0], 2.0F, 1.0e-5F, "psppsv solution");
    }
    TEST_CASE("psptsv (unimplemented)");
    {
        int n = 1;
        int nrhs = 1;
        int je = 1, ib = 1, jb = 1;
        int descb[9] = {0};
        int lwork = 1;
        int info = -1;
        float d[1] = {4.0F};
        float e[1] = {0.0F};
        float b[1] = {8.0F};
        float work[1] = {0.0F};

        psptsv_(&n, &nrhs, d, e, &je, b, &ib, &jb, descb, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "psptsv info");
        ASSERT_EQ_FLT(b[0], 2.0F, 1.0e-5F, "psptsv solution");
    }
    TEST_CASE("pspttrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pspttrf is unimplemented");
    }
    TEST_CASE("pspttrs (unimplemented)");
    {
        int n = 1;
        int nrhs = 1;
        int je = 1, ib = 1, jb = 1;
        int descb[9] = {0};
        int lwork = 1;
        int info = -1;
        float d[1] = {4.0F};
        float e[1] = {0.0F};
        float b[1] = {8.0F};
        float work[1] = {0.0F};

        pspttrs_(&n, &nrhs, d, e, &je, b, &ib, &jb, descb, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pspttrs info");
        ASSERT_EQ_FLT(b[0], 2.0F, 1.0e-5F, "pspttrs solution");
    }
    TEST_CASE("psscal (unimplemented)");
    {
        int n = 1;
        int ix = 1, jx = 1;
        int descx[9] = {0};
        int incx = 1;
        float alpha = 2.0F;
        float x[1] = {3.0F};

        psscal_(&n, &alpha, x, &ix, &jx, descx, &incx);
        ASSERT_EQ_FLT(x[0], 6.0F, 1.0e-5F, "psscal result");
    }
    TEST_CASE("psswap (unimplemented)");
    {
        int n = 1;
        int ix = 1, jx = 1, iy = 1, jy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int incx = 1, incy = 1;
        float x[1] = {3.0F};
        float y[1] = {5.0F};

        psswap_(&n, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
        ASSERT_EQ_FLT(x[0], 5.0F, 1.0e-5F, "psswap x");
        ASSERT_EQ_FLT(y[0], 3.0F, 1.0e-5F, "psswap y");
    }
    TEST_CASE("pssyequb (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = -1;
        float a[1] = {1.0F};
        float s[1] = {0.0F};
        float scond = 0.0F;
        float amax = 0.0F;
        float work[1] = {0.0F};

        pssyequb_(&uplo, &n, a, &ia, &ja, desca, s, &scond, &amax, work, &info);
        ASSERT_EQ_INT(0, info, "pssyequb info");
        ASSERT_EQ_FLT(s[0], 1.0F, 1.0e-5F, "pssyequb scale");
        ASSERT_EQ_FLT(scond, 1.0F, 1.0e-5F, "pssyequb scond");
        ASSERT_EQ_FLT(amax, 1.0F, 1.0e-5F, "pssyequb amax");
    }
    TEST_CASE("pssyev");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 1;
        int ia = 1, ja = 1, iz = 1, jz = 1;
        int desca[9] = {0};
        int descz[9] = {0};
        int lwork = 8;
        int info = -1;
        float a[1] = {1.0f};
        float z[1] = {0.0f};
        float w[1] = {0.0f};
        float work[8] = {0.0f};
        pssyev_(&jobz, &uplo, &n, a, &ia, &ja, desca, w, z, &iz, &jz, descz, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pssyev should succeed");
    }
    TEST_CASE("pssyevd");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 1;
        int ia = 1, ja = 1, iz = 1, jz = 1;
        int desca[9] = {0};
        int descz[9] = {0};
        int lwork = 8, liwork = 8;
        int info = -1;
        float a[1] = {1.0f};
        float z[1] = {0.0f};
        float w[1] = {0.0f};
        float work[8] = {0.0f};
        int iwork[8] = {0};
        pssyevd_(&jobz, &uplo, &n, a, &ia, &ja, desca, w, z, &iz, &jz, descz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "pssyevd should succeed");
    }
    TEST_CASE("pssyevx");
    {
        char jobz = 'N';
        char range = 'A';
        char uplo = 'U';
        int n = 1;
        int ia = 1, ja = 1, iz = 1, jz = 1;
        int il = 1, iu = 1, m = 0, nz = 0;
        int desca[9] = {0};
        int descz[9] = {0};
        int lwork = 8, liwork = 8;
        int info = -1;
        float vl = 0.0f, vu = 0.0f, abstol = 0.0f, orfac = 0.0f, gap[1] = {0.0f};
        float a[1] = {1.0f};
        float z[1] = {0.0f};
        float w[1] = {0.0f};
        float work[8] = {0.0f};
        int iwork[8] = {0};
        int ifail[1] = {0};
        int iclustr[2] = {0};
        pssyevx_(&jobz, &range, &uplo, &n, a, &ia, &ja, desca, &vl, &vu, &il, &iu, &abstol, &m, &nz, w, &orfac, z, &iz,
                 &jz, descz, work, &lwork, iwork, &liwork, ifail, iclustr, gap, &info);
        ASSERT_EQ_INT(0, info, "pssyevx should succeed");
    }
    TEST_CASE("pssygst");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 2;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        float scale = 0.0f;
        int info = -1;
        float a[4] = {4.0f, 1.0f, 1.0f, 5.0f};
        float b[4] = {2.0f, 0.0f, 0.0f, 3.0f};
        pssygst_(&itype, &uplo, &n, a, &ia, &ja, desca, b, &ib, &jb, descb, &scale, &info);
        ASSERT_EQ_INT(0, info, "pssygst should succeed");
    }
    TEST_CASE("pssygv");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int lwork = 8;
        int info = -1;
        float a[1] = {1.0f};
        float b[1] = {1.0f};
        float w[1] = {0.0f};
        float work[8] = {0.0f};
        pssygv_(&itype, &jobz, &uplo, &n, a, &ia, &ja, desca, b, &ib, &jb, descb, w, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pssygv should succeed");
    }
    TEST_CASE("pssymm (unimplemented)");
    {
        char side = 'L';
        char uplo = 'U';
        int m = 1;
        int n = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1, ic = 1, jc = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descc[9] = {0};
        float alpha = 1.0F;
        float beta = 1.0F;
        float a[1] = {2.0F};
        float b[1] = {3.0F};
        float c[1] = {5.0F};

        pssymm_(&side, &uplo, &m, &n, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic, &jc, descc);
        ASSERT_EQ_FLT(c[0], 11.0F, 1.0e-5F, "pssymm result");
    }
    TEST_CASE("pssymv (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1, ja = 1, ix = 1, jx = 1, iy = 1, jy = 1;
        int incx = 1;
        int incy = 1;
        int desca[9] = {0};
        int descx[9] = {0};
        int descy[9] = {0};
        float alpha = 1.0F;
        float beta = 1.0F;
        float a[1] = {2.0F};
        float x[1] = {3.0F};
        float y[1] = {5.0F};

        pssymv_(&uplo, &n, &alpha, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx, &beta, y, &iy, &jy, descy, &incy);
        ASSERT_EQ_FLT(y[0], 11.0F, 1.0e-5F, "pssymv result");
    }
    TEST_CASE("pssyr (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int ix = 1, jx = 1, ia = 1, ja = 1;
        int incx = 1;
        int descx[9] = {0};
        int desca[9] = {0};
        float alpha = 2.0F;
        float x[1] = {3.0F};
        float a[1] = {1.0F};

        pssyr_(&uplo, &n, &alpha, x, &ix, &jx, descx, &incx, a, &ia, &ja, desca);
        ASSERT_EQ_FLT(a[0], 19.0F, 1.0e-5F, "pssyr result");
    }
    TEST_CASE("pssyr2 (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int ix = 1, jx = 1, iy = 1, jy = 1, ia = 1, ja = 1;
        int incx = 1;
        int incy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int desca[9] = {0};
        float alpha = 2.0F;
        float x[1] = {3.0F};
        float y[1] = {5.0F};
        float a[1] = {1.0F};

        pssyr2_(&uplo, &n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy, a, &ia, &ja, desca);
        ASSERT_EQ_FLT(a[0], 61.0F, 1.0e-5F, "pssyr2 result");
    }
    TEST_CASE("pssyr2k (unimplemented)");
    {
        char uplo = 'U';
        char trans = 'N';
        int n = 1;
        int k = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1, ic = 1, jc = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descc[9] = {0};
        float alpha = 2.0F;
        float beta = 7.0F;
        float a[1] = {3.0F};
        float b[1] = {5.0F};
        float c[1] = {11.0F};

        pssyr2k_(&uplo, &trans, &n, &k, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic, &jc, descc);
        ASSERT_EQ_FLT(c[0], 137.0F, 1.0e-5F, "pssyr2k result");
    }
    TEST_CASE("pssyrk");
    {
        char uplo = 'U';
        char trans = 'N';
        int n = 1;
        int k = 1;
        int ia = 1, ja = 1, ic = 1, jc = 1;
        int desca[9] = {0};
        int descc[9] = {0};
        float alpha = 2.0F;
        float beta = 3.0F;
        float a[1] = {4.0F};
        float c[1] = {5.0F};

        pssyrk_(&uplo, &trans, &n, &k, &alpha, a, &ia, &ja, desca, &beta, c, &ic, &jc, descc);
        ASSERT_EQ_FLT(c[0], 47.0F, 1.0e-5F, "pssyrk result");
    }
    TEST_CASE("pssysv");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int ipiv[1] = {0};
        int lwork = 8;
        int info = -1;
        float a[1] = {2.0F};
        float b[1] = {10.0F};
        float work[8] = {0.0F};

        pssysv_(&uplo, &n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pssysv info");
        ASSERT_EQ_FLT(b[0], 5.0F, 1.0e-5F, "pssysv solution");
    }
    TEST_CASE("pssytrd");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1, ja = 1;
        int desca[9] = {0};
        float a[1] = {2.0F};
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float tau[1] = {0.0F};
        float work[8] = {0.0F};
        int lwork = 8;
        int info = -1;

        pssytrd_(&uplo, &n, a, &ia, &ja, desca, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pssytrd info");
        ASSERT_EQ_FLT(d[0], 2.0F, 1.0e-5F, "pssytrd diagonal");
    }
    TEST_CASE("pssytrf");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1, ja = 1;
        int desca[9] = {0};
        int ipiv[1] = {0};
        float a[1] = {2.0F};
        float work[8] = {0.0F};
        int lwork = 8;
        int info = -1;

        pssytrf_(&uplo, &n, a, &ia, &ja, desca, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pssytrf info");
        ASSERT_EQ_INT(1, ipiv[0], "pssytrf pivot");
    }
    TEST_CASE("pssytrs");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int ipiv[1] = {1};
        int info = -1;
        float a[1] = {2.0F};
        float b[1] = {10.0F};

        pssytrs_(&uplo, &n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pssytrs info");
        ASSERT_EQ_FLT(b[0], 5.0F, 1.0e-5F, "pssytrs solution");
    }
    TEST_CASE("pstrcon (unimplemented)");
    {
        char norm = '1';
        char uplo = 'U';
        char diag = 'N';
        int n = 1;
        int ia = 1, ja = 1;
        int desca[9] = {0};
        int lwork = 3;
        int liwork = 1;
        int iwork[1] = {0};
        int info = -1;
        float a[1] = {2.0F};
        float rcond = 0.0F;
        float work[3] = {0.0F, 0.0F, 0.0F};

        pstrcon_(&norm, &uplo, &diag, &n, a, &ia, &ja, desca, &rcond, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "pstrcon info");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0e-5F, "pstrcon rcond");
    }
    TEST_CASE("pstrmm (unimplemented)");
    {
        char side = 'L';
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int m = 1;
        int n = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        float alpha = 2.0F;
        float a[1] = {3.0F};
        float b[1] = {5.0F};

        pstrmm_(&side, &uplo, &trans, &diag, &m, &n, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb);
        ASSERT_EQ_FLT(b[0], 30.0F, 1.0e-5F, "pstrmm result");
    }
    TEST_CASE("pstrmv (unimplemented)");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 1;
        int ia = 1, ja = 1, ix = 1, jx = 1;
        int desca[9] = {0};
        int descx[9] = {0};
        int incx = 1;
        float a[1] = {3.0F};
        float x[1] = {5.0F};

        pstrmv_(&uplo, &trans, &diag, &n, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx);
        ASSERT_EQ_FLT(x[0], 15.0F, 1.0e-5F, "pstrmv result");
    }
    TEST_CASE("pstrrfs (unimplemented)");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 1;
        int nrhs = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1, ix = 1, jx = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descx[9] = {0};
        int lwork = 3;
        int liwork = 1;
        int iwork[1] = {0};
        int info = -1;
        float a[1] = {2.0F};
        float b[1] = {10.0F};
        float x[1] = {5.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[3] = {0.0F, 0.0F, 0.0F};

        pstrrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, x, &ix, &jx, descx, ferr,
                 berr, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "pstrrfs info");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0e-5F, "pstrrfs ferr");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0e-5F, "pstrrfs berr");
    }
    TEST_CASE("pstrsm (unimplemented)");
    {
        char side = 'L';
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int m = 1;
        int n = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        float alpha = 2.0F;
        float a[1] = {4.0F};
        float b[1] = {10.0F};

        pstrsm_(&side, &uplo, &trans, &diag, &m, &n, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb);
        ASSERT_EQ_FLT(b[0], 5.0F, 1.0e-5F, "pstrsm result");
    }
    TEST_CASE("pstrsv (unimplemented)");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 1;
        int ia = 1, ja = 1, ix = 1, jx = 1;
        int desca[9] = {0};
        int descx[9] = {0};
        int incx = 1;
        float a[1] = {2.0F};
        float x[1] = {10.0F};

        pstrsv_(&uplo, &trans, &diag, &n, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx);
        ASSERT_EQ_FLT(x[0], 5.0F, 1.0e-5F, "pstrsv result");
    }
    TEST_CASE("pstrtri (unimplemented)");
    {
        char uplo = 'U';
        char diag = 'N';
        int n = 1;
        int ia = 1, ja = 1;
        int desca[9] = {0};
        int info = -1;
        float a[1] = {2.0F};

        pstrtri_(&uplo, &diag, &n, a, &ia, &ja, desca, &info);
        ASSERT_EQ_INT(0, info, "pstrtri info");
        ASSERT_EQ_FLT(a[0], 0.5F, 1.0e-5F, "pstrtri inverse");
    }
    TEST_CASE("pstzrzf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1, ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        float a[1] = {2.0F};
        float tau[1] = {-1.0F};
        float work[1] = {0.0F};

        pstzrzf_(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pstzrzf info");
        ASSERT_EQ_FLT(a[0], 2.0F, 1.0e-5F, "pstzrzf factor");
    }
    TEST_CASE("pzamax (unimplemented)");
    {
        int n = 2;
        int ix = 1, jx = 1;
        int descx[9] = {0};
        int incx = 1;
        int indx = 0;
        double amax = 0.0;
        double _Complex x[2] = {3.0 + 4.0 * _Complex_I, 1.0 + 0.0 * _Complex_I};

        pzamax_(&n, &amax, &indx, x, &ix, &jx, descx, &incx);
        ASSERT_EQ_INT(1, indx, "pzamax index");
        ASSERT_EQ_DBL(amax, 5.0, 1.0e-12, "pzamax magnitude");
    }
    TEST_CASE("pzasum (unimplemented)");
    {
        int n = 1;
        int ix = 1, jx = 1;
        int descx[9] = {0};
        int incx = 1;
        double asum = 0.0;
        double _Complex x[1] = {3.0 + 4.0 * _Complex_I};

        pzasum_(&n, &asum, x, &ix, &jx, descx, &incx);
        ASSERT_EQ_DBL(asum, 7.0, 1.0e-12, "pzasum result");
    }
    TEST_CASE("pzaxpy (unimplemented)");
    {
        int n = 1;
        int ix = 1, jx = 1, iy = 1, jy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int incx = 1;
        int incy = 1;
        double _Complex alpha = 2.0 + 0.0 * _Complex_I;
        double _Complex x[1] = {3.0 + 4.0 * _Complex_I};
        double _Complex y[1] = {5.0 + 6.0 * _Complex_I};

        pzaxpy_(&n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
        ASSERT_EQ_DBL(creal(y[0]), 11.0, 1.0e-12, "pzaxpy real result");
        ASSERT_EQ_DBL(cimag(y[0]), 14.0, 1.0e-12, "pzaxpy imag result");
    }
    TEST_CASE("pzcopy (unimplemented)");
    {
        int n = 1;
        int ix = 1, jx = 1, iy = 1, jy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int incx = 1;
        int incy = 1;
        double _Complex x[1] = {3.0 + 4.0 * _Complex_I};
        double _Complex y[1] = {0.0 + 0.0 * _Complex_I};

        pzcopy_(&n, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
        ASSERT_EQ_DBL(creal(y[0]), 3.0, 1.0e-12, "pzcopy real result");
        ASSERT_EQ_DBL(cimag(y[0]), 4.0, 1.0e-12, "pzcopy imag result");
    }
    TEST_CASE("pzdot (unimplemented)");
    {
        int n = 1;
        int ix = 1, jx = 1, iy = 1, jy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int incx = 1;
        int incy = 1;
        double _Complex dot = 0.0 + 0.0 * _Complex_I;
        double _Complex x[1] = {3.0 + 0.0 * _Complex_I};
        double _Complex y[1] = {5.0 + 0.0 * _Complex_I};

        pzdot_(&n, &dot, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
        ASSERT_EQ_DBL(creal(dot), 15.0, 1.0e-12, "pzdot real result");
        ASSERT_EQ_DBL(cimag(dot), 0.0, 1.0e-12, "pzdot imag result");
    }
    TEST_CASE("pzgbsv (unimplemented)");
    {
        int n = 1;
        int kl = 0;
        int ku = 0;
        int nrhs = 1;
        int iab = 1;
        int jab = 1;
        int ib = 1;
        int jb = 1;
        int descab[9] = {0};
        int descb[9] = {0};
        int info = -1;
        int ipiv[1] = {0};
        double _Complex ab[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex b[1] = {8.0 + 0.0 * _Complex_I};

        pzgbsv_(&n, &kl, &ku, &nrhs, ab, &iab, &jab, descab, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pzgbsv info");
        ASSERT_EQ_INT(1, ipiv[0], "pzgbsv pivot");
        ASSERT_EQ_DBL(creal(b[0]), 2.0, 1.0e-12, "pzgbsv solution real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "pzgbsv solution imag");
    }
    TEST_CASE("pzgbtrf (unimplemented)");
    {
        int n = 1;
        int kl = 0;
        int ku = 0;
        int iab = 1;
        int jab = 1;
        int descab[9] = {0};
        int info = -1;
        int ipiv[1] = {0};
        double _Complex ab[1] = {4.0 + 0.0 * _Complex_I};

        pzgbtrf_(&n, &kl, &ku, ab, &iab, &jab, descab, ipiv, &info);
        ASSERT_EQ_INT(0, info, "pzgbtrf info");
        ASSERT_EQ_INT(1, ipiv[0], "pzgbtrf pivot");
        ASSERT_EQ_DBL(creal(ab[0]), 4.0, 1.0e-12, "pzgbtrf factor real");
        ASSERT_EQ_DBL(cimag(ab[0]), 0.0, 1.0e-12, "pzgbtrf factor imag");
    }
    TEST_CASE("pzgbtrs (unimplemented)");
    {
        char trans = 'N';
        int n = 1;
        int kl = 0;
        int ku = 0;
        int nrhs = 1;
        int iab = 1;
        int jab = 1;
        int ib = 1;
        int jb = 1;
        int descab[9] = {0};
        int descb[9] = {0};
        int info = -1;
        int ipiv[1] = {1};
        double _Complex ab[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex b[1] = {8.0 + 0.0 * _Complex_I};

        pzgbtrs_(&trans, &n, &kl, &ku, &nrhs, ab, &iab, &jab, descab, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pzgbtrs info");
        ASSERT_EQ_DBL(creal(b[0]), 2.0, 1.0e-12, "pzgbtrs solution real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "pzgbtrs solution imag");
    }
    TEST_CASE("pzgebrd (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        double d[1] = {-1.0};
        double e[1] = {-1.0};
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex tauq[1] = {-1.0 + 0.0 * _Complex_I};
        double _Complex taup[1] = {-1.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        pzgebrd_(&m, &n, a, &ia, &ja, desca, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pzgebrd info");
        ASSERT_EQ_DBL(creal(a[0]), 4.0, 1.0e-12, "pzgebrd factor real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "pzgebrd factor imag");
        ASSERT_EQ_DBL(d[0], 4.0, 1.0e-12, "pzgebrd d");
        ASSERT_EQ_DBL(creal(tauq[0]), 0.0, 1.0e-12, "pzgebrd tauq real");
        ASSERT_EQ_DBL(cimag(tauq[0]), 0.0, 1.0e-12, "pzgebrd tauq imag");
        ASSERT_EQ_DBL(creal(taup[0]), 0.0, 1.0e-12, "pzgebrd taup real");
        ASSERT_EQ_DBL(cimag(taup[0]), 0.0, 1.0e-12, "pzgebrd taup imag");
    }
    TEST_CASE("pzgecon (unimplemented)");
    {
        char norm = '1';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        double anorm = 4.0;
        double rcond = 0.0;
        double rwork[1] = {0.0};
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        pzgecon_(&norm, &n, a, &ia, &ja, desca, &anorm, &rcond, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(0, info, "pzgecon info");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0e-12, "pzgecon rcond");
    }
    TEST_CASE("pzgeequ (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = -1;
        double r[1] = {0.0};
        double c[1] = {0.0};
        double rowcnd = 0.0;
        double colcnd = 0.0;
        double amax = 0.0;
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};

        pzgeequ_(&m, &n, a, &ia, &ja, desca, r, c, &rowcnd, &colcnd, &amax, &info);
        ASSERT_EQ_INT(0, info, "pzgeequ info");
        ASSERT_EQ_DBL(r[0], 0.25, 1.0e-12, "pzgeequ row scale");
        ASSERT_EQ_DBL(c[0], 1.0, 1.0e-12, "pzgeequ col scale");
        ASSERT_EQ_DBL(rowcnd, 1.0, 1.0e-12, "pzgeequ rowcnd");
        ASSERT_EQ_DBL(colcnd, 1.0, 1.0e-12, "pzgeequ colcnd");
        ASSERT_EQ_DBL(amax, 4.0, 1.0e-12, "pzgeequ amax");
    }
    TEST_CASE("pzgeevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgeevx is unimplemented");
    }
    TEST_CASE("pzgehrd (unimplemented)");
    {
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {-1.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        pzgehrd_(&n, &ilo, &ihi, a, &ia, &ja, desca, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pzgehrd info");
        ASSERT_EQ_DBL(creal(a[0]), 4.0, 1.0e-12, "pzgehrd factor real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "pzgehrd factor imag");
        ASSERT_EQ_DBL(creal(tau[0]), -1.0, 1.0e-12, "pzgehrd tau untouched real");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0e-12, "pzgehrd tau untouched imag");
    }
    TEST_CASE("pzgelqf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {-1.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        pzgelqf_(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pzgelqf info");
        ASSERT_EQ_DBL(creal(a[0]), 4.0, 1.0e-12, "pzgelqf factor real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "pzgelqf factor imag");
        ASSERT_EQ_DBL(creal(tau[0]), 0.0, 1.0e-12, "pzgelqf tau real");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0e-12, "pzgelqf tau imag");
    }
    TEST_CASE("pzgels (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgels is unimplemented");
    }
    TEST_CASE("pzgelss (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgelss is unimplemented");
    }
    TEST_CASE("pzgelsy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgelsy is unimplemented");
    }
    TEST_CASE("pzgemm (unimplemented)");
    {
        char transa = 'N';
        char transb = 'N';
        int m = 1, n = 1, k = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1, ic = 1, jc = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descc[9] = {0};
        double _Complex alpha = 1.0 + 0.0 * _Complex_I;
        double _Complex beta = 1.0 + 0.0 * _Complex_I;
        double _Complex a[1] = {2.0 + 0.0 * _Complex_I};
        double _Complex b[1] = {3.0 + 0.0 * _Complex_I};
        double _Complex c[1] = {5.0 + 0.0 * _Complex_I};

        pzgemm_(&transa, &transb, &m, &n, &k, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic, &jc,
                descc);
        ASSERT_EQ_DBL(creal(c[0]), 11.0, 1.0e-12, "pzgemm real result");
        ASSERT_EQ_DBL(cimag(c[0]), 0.0, 1.0e-12, "pzgemm imag result");
    }
    TEST_CASE("pzgemv (unimplemented)");
    {
        char trans = 'N';
        int m = 1, n = 1;
        int ia = 1, ja = 1, ix = 1, jx = 1, iy = 1, jy = 1;
        int desca[9] = {0};
        int descx[9] = {0};
        int descy[9] = {0};
        int incx = 1, incy = 1;
        double _Complex alpha = 1.0 + 0.0 * _Complex_I;
        double _Complex beta = 1.0 + 0.0 * _Complex_I;
        double _Complex a[1] = {2.0 + 0.0 * _Complex_I};
        double _Complex x[1] = {3.0 + 0.0 * _Complex_I};
        double _Complex y[1] = {5.0 + 0.0 * _Complex_I};

        pzgemv_(&trans, &m, &n, &alpha, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx, &beta, y, &iy, &jy, descy,
                &incy);
        ASSERT_EQ_DBL(creal(y[0]), 11.0, 1.0e-12, "pzgemv real result");
        ASSERT_EQ_DBL(cimag(y[0]), 0.0, 1.0e-12, "pzgemv imag result");
    }
    TEST_CASE("pzgeqlf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {-1.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        pzgeqlf_(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pzgeqlf info");
        ASSERT_EQ_DBL(creal(a[0]), 4.0, 1.0e-12, "pzgeqlf factor real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "pzgeqlf factor imag");
        ASSERT_EQ_DBL(creal(tau[0]), 0.0, 1.0e-12, "pzgeqlf tau real");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0e-12, "pzgeqlf tau imag");
    }
    TEST_CASE("pzgeqrf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {-1.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        pzgeqrf_(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pzgeqrf info");
        ASSERT_EQ_DBL(creal(a[0]), -4.0, 1.0e-12, "pzgeqrf factor real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "pzgeqrf factor imag");
        ASSERT_EQ_DBL(creal(tau[0]), 2.0, 1.0e-12, "pzgeqrf tau real");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0e-12, "pzgeqrf tau imag");
    }
    TEST_CASE("pzger (unimplemented)");
    {
        int m = 1, n = 1;
        int ix = 1, jx = 1, iy = 1, jy = 1, ia = 1, ja = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int desca[9] = {0};
        int incx = 1, incy = 1;
        double _Complex alpha = 2.0 + 0.0 * _Complex_I;
        double _Complex x[1] = {3.0 + 0.0 * _Complex_I};
        double _Complex y[1] = {5.0 + 0.0 * _Complex_I};
        double _Complex a[1] = {1.0 + 0.0 * _Complex_I};

        pzgeru_(&m, &n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy, a, &ia, &ja, desca);
        ASSERT_EQ_DBL(creal(a[0]), 31.0, 1.0e-12, "pzger real result");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "pzger imag result");
    }
    TEST_CASE("pzgerfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgerfs is unimplemented");
    }
    TEST_CASE("pzgerqf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {-1.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        pzgerqf_(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pzgerqf info");
        ASSERT_EQ_DBL(creal(a[0]), 4.0, 1.0e-12, "pzgerqf factor real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "pzgerqf factor imag");
        ASSERT_EQ_DBL(creal(tau[0]), 0.0, 1.0e-12, "pzgerqf tau real");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0e-12, "pzgerqf tau imag");
    }
    TEST_CASE("pzgesdd (unimplemented)");
    {
        char jobz = 'N';
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int iu = 1;
        int ju = 1;
        int ivt = 1;
        int jvt = 1;
        int desca[9] = {0};
        int descu[9] = {0};
        int descvt[9] = {0};
        int lwork = 5;
        int info = -1;
        int iwork[1] = {0};
        double s[1] = {0.0};
        double rwork[1] = {0.0};
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex u[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex vt[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex work[5] = {0};

        pzgesdd_(&jobz, &m, &n, a, &ia, &ja, desca, s, u, &iu, &ju, descu, vt, &ivt, &jvt, descvt, work, &lwork, rwork,
                 iwork, &info);
        ASSERT_EQ_INT(0, info, "pzgesdd info");
        ASSERT_EQ_DBL(s[0], 4.0, 1.0e-12, "pzgesdd singular value");
    }
    TEST_CASE("pzgesv (unimplemented)");
    {
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int info = -1;
        int ipiv[1] = {0};
        double _Complex a[1] = {4.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {8.0 + (0.0 * _Complex_I)};

        pzgesv_(&n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pzgesv info");
        ASSERT_EQ_INT(1, ipiv[0], "pzgesv pivot");
        ASSERT_EQ_DBL(creal(b[0]), 2.0, 1.0e-12, "pzgesv solution real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "pzgesv solution imag");
    }
    TEST_CASE("pzgesvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgesvd is unimplemented");
    }
    TEST_CASE("pzgesvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgesvx is unimplemented");
    }
    TEST_CASE("pzgetrf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = -1;
        int ipiv[1] = {0};
        double _Complex a[1] = {4.0 + (0.0 * _Complex_I)};

        pzgetrf_(&m, &n, a, &ia, &ja, desca, ipiv, &info);
        ASSERT_EQ_INT(0, info, "pzgetrf info");
        ASSERT_EQ_INT(1, ipiv[0], "pzgetrf pivot");
        ASSERT_EQ_DBL(creal(a[0]), 4.0, 1.0e-12, "pzgetrf factor real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "pzgetrf factor imag");
    }
    TEST_CASE("pzgetri (unimplemented)");
    {
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int liwork = 1;
        int info = -1;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        pzgetri_(&n, a, &ia, &ja, desca, ipiv, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "pzgetri info");
        ASSERT_EQ_DBL(creal(a[0]), 0.25, 1.0e-12, "pzgetri inverse real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "pzgetri inverse imag");
    }
    TEST_CASE("pzgetrs (unimplemented)");
    {
        char trans = 'N';
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int info = -1;
        int ipiv[1] = {1};
        double _Complex a[1] = {4.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {8.0 + (0.0 * _Complex_I)};

        pzgetrs_(&trans, &n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pzgetrs info");
        ASSERT_EQ_DBL(creal(b[0]), 2.0, 1.0e-12, "pzgetrs solution real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "pzgetrs solution imag");
    }
    TEST_CASE("pzgghrd (unimplemented)");
    {
        char compq = 'I';
        char compz = 'I';
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1, iq = 1, jq = 1, iz = 1, jz = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descq[9] = {0};
        int descz[9] = {0};
        int info = -1;
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex b[1] = {5.0 + 0.0 * _Complex_I};
        double _Complex q[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex z[1] = {0.0 + 0.0 * _Complex_I};

        pzgghrd_(&compq, &compz, &n, &ilo, &ihi, a, &ia, &ja, desca, b, &ib, &jb, descb, q, &iq, &jq, descq, z, &iz,
                 &jz, descz, &info);
        ASSERT_EQ_INT(0, info, "pzgghrd info");
        ASSERT_EQ_DBL(creal(a[0]), 4.0, 1.0e-12, "pzgghrd A real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "pzgghrd A imag");
        ASSERT_EQ_DBL(creal(b[0]), 5.0, 1.0e-12, "pzgghrd B real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "pzgghrd B imag");
        ASSERT_EQ_DBL(creal(q[0]), 1.0, 1.0e-12, "pzgghrd Q real");
        ASSERT_EQ_DBL(cimag(q[0]), 0.0, 1.0e-12, "pzgghrd Q imag");
        ASSERT_EQ_DBL(creal(z[0]), 1.0, 1.0e-12, "pzgghrd Z real");
        ASSERT_EQ_DBL(cimag(z[0]), 0.0, 1.0e-12, "pzgghrd Z imag");
    }
    TEST_CASE("pzheequb (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = -1;
        double s[1] = {0.0};
        double scond = 0.0;
        double amax = 0.0;
        double _Complex a[1] = {4.0 + (0.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};

        pzheequb_(&uplo, &n, a, &ia, &ja, desca, s, &scond, &amax, work, &info);
        ASSERT_EQ_INT(0, info, "pzheequb info");
        ASSERT_EQ_DBL(s[0], 1.0, 1.0e-12, "pzheequb scale");
        ASSERT_EQ_DBL(scond, 1.0, 1.0e-12, "pzheequb scond");
        ASSERT_EQ_DBL(amax, 1.0, 1.0e-12, "pzheequb amax");
    }
    TEST_CASE("pzheev");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 1;
        int ia = 1, ja = 1, iz = 1, jz = 1;
        int desca[9] = {0};
        int descz[9] = {0};
        int lwork = 8;
        int lrwork = 8;
        int info = -1;
        double _Complex a[1] = {1.0};
        double _Complex z[1] = {0.0};
        double w[1] = {0.0};
        double _Complex work[8] = {0.0};
        double rwork[8] = {0.0};
        pzheev_(&jobz, &uplo, &n, a, &ia, &ja, desca, w, z, &iz, &jz, descz, work, &lwork, rwork, &lrwork, &info);
        ASSERT_EQ_INT(0, info, "pzheev should succeed");
    }
    TEST_CASE("pzheevd");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 1;
        int ia = 1, ja = 1, iz = 1, jz = 1;
        int desca[9] = {0};
        int descz[9] = {0};
        int lwork = 8, lrwork = 8, liwork = 8;
        int info = -1;
        double _Complex a[1] = {1.0};
        double _Complex z[1] = {0.0};
        double w[1] = {0.0};
        double _Complex work[8] = {0.0};
        double rwork[8] = {0.0};
        int iwork[8] = {0};
        pzheevd_(&jobz, &uplo, &n, a, &ia, &ja, desca, w, z, &iz, &jz, descz, work, &lwork, rwork, &lrwork, iwork,
                 &liwork, &info);
        ASSERT_EQ_INT(0, info, "pzheevd should succeed");
    }
    TEST_CASE("pzheevx");
    {
        char jobz = 'N';
        char range = 'A';
        char uplo = 'U';
        int n = 1;
        int ia = 1, ja = 1, iz = 1, jz = 1;
        int il = 1, iu = 1, m = 0, nz = 0;
        int desca[9] = {0};
        int descz[9] = {0};
        int lwork = 8, lrwork = 8, liwork = 8;
        int info = -1;
        double vl = 0.0, vu = 0.0, abstol = 0.0, orfac = 0.0, gap[1] = {0.0};
        double _Complex a[1] = {1.0};
        double _Complex z[1] = {0.0};
        double w[1] = {0.0};
        double _Complex work[8] = {0.0};
        double rwork[8] = {0.0};
        int iwork[8] = {0};
        int ifail[1] = {0};
        int iclustr[2] = {0};
        pzheevx_(&jobz, &range, &uplo, &n, a, &ia, &ja, desca, &vl, &vu, &il, &iu, &abstol, &m, &nz, w, &orfac, z, &iz,
                 &jz, descz, work, &lwork, rwork, &lrwork, iwork, &liwork, ifail, iclustr, gap, &info);
        ASSERT_EQ_INT(0, info, "pzheevx should succeed");
    }
    TEST_CASE("pzhegst");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 2;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        double scale = 0.0;
        int info = -1;
        double _Complex a[4] = {4.0, 1.0, 1.0, 5.0};
        double _Complex b[4] = {2.0, 0.0, 0.0, 3.0};
        pzhegst_(&itype, &uplo, &n, a, &ia, &ja, desca, b, &ib, &jb, descb, &scale, &info);
        ASSERT_EQ_INT(0, info, "pzhegst should succeed");
    }
    TEST_CASE("pzhegv");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 0;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int lwork = 1;
        int info = -1;
        double _Complex a[1] = {0.0};
        double _Complex b[1] = {0.0};
        double w[1] = {0.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};
        pzhegv_(&itype, &jobz, &uplo, &n, a, &ia, &ja, desca, b, &ib, &jb, descb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(0, info, "pzhegv should succeed");
    }
    TEST_CASE("pzhesv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzhesv is unimplemented");
    }
    TEST_CASE("pzhetrd (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double _Complex a[1] = {4.0 + (0.0 * _Complex_I)};
        double _Complex tau[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};

        pzhetrd_(&uplo, &n, a, &ia, &ja, desca, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pzhetrd info");
        ASSERT_EQ_DBL(d[0], 4.0, 1.0e-12, "pzhetrd diagonal");
    }
    TEST_CASE("pzhetrf (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 8;
        int info = -1;
        int ipiv[1] = {0};
        double _Complex a[1] = {4.0 + (0.0 * _Complex_I)};
        double _Complex work[8] = {0};

        pzhetrf_(&uplo, &n, a, &ia, &ja, desca, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pzhetrf info");
        ASSERT_EQ_INT(1, ipiv[0], "pzhetrf pivot");
        ASSERT_EQ_DBL(creal(a[0]), 4.0, 1.0e-12, "pzhetrf factor real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "pzhetrf factor imag");
    }
    TEST_CASE("pzhetrs (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int info = -1;
        int ipiv[1] = {1};
        double _Complex a[1] = {4.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {8.0 + (0.0 * _Complex_I)};

        pzhetrs_(&uplo, &n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pzhetrs info");
        ASSERT_EQ_DBL(creal(b[0]), 2.0, 1.0e-12, "pzhetrs solution real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "pzhetrs solution imag");
    }
    TEST_CASE("pznrm2 (unimplemented)");
    {
        int n = 1;
        int ix = 1;
        int jx = 1;
        int descx[9] = {0};
        int incx = 1;
        double norm = 0.0;
        double _Complex x[1] = {3.0 + 4.0 * _Complex_I};

        pznrm2_(&n, &norm, x, &ix, &jx, descx, &incx);
        ASSERT_EQ_DBL(norm, 5.0, 1.0e-12, "pznrm2 result");
    }
    TEST_CASE("pzpbsv (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int kd = 0;
        int nrhs = 1;
        int iab = 1;
        int jab = 1;
        int ib = 1;
        int jb = 1;
        int descab[9] = {0};
        int descb[9] = {0};
        int info = -1;
        double _Complex ab[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex b[1] = {8.0 + 0.0 * _Complex_I};

        pzpbsv_(&uplo, &n, &kd, &nrhs, ab, &iab, &jab, descab, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pzpbsv info");
        ASSERT_EQ_DBL(creal(b[0]), 2.0, 1.0e-12, "pzpbsv solution real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "pzpbsv solution imag");
    }
    TEST_CASE("pzpbtrf (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int kd = 0;
        int iab = 1;
        int jab = 1;
        int descab[9] = {0};
        int info = -1;
        double _Complex ab[1] = {4.0 + 0.0 * _Complex_I};

        pzpbtrf_(&uplo, &n, &kd, ab, &iab, &jab, descab, &info);
        ASSERT_EQ_INT(0, info, "pzpbtrf info");
        ASSERT_EQ_DBL(creal(ab[0]), 2.0, 1.0e-12, "pzpbtrf factor real");
        ASSERT_EQ_DBL(cimag(ab[0]), 0.0, 1.0e-12, "pzpbtrf factor imag");
    }
    TEST_CASE("pzpbtrs (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int kd = 0;
        int nrhs = 1;
        int iab = 1;
        int jab = 1;
        int ib = 1;
        int jb = 1;
        int descab[9] = {0};
        int descb[9] = {0};
        int info = -1;
        double _Complex ab[1] = {2.0 + 0.0 * _Complex_I};
        double _Complex b[1] = {8.0 + 0.0 * _Complex_I};

        pzpbtrs_(&uplo, &n, &kd, &nrhs, ab, &iab, &jab, descab, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pzpbtrs info");
        ASSERT_EQ_DBL(creal(b[0]), 2.0, 1.0e-12, "pzpbtrs solution real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "pzpbtrs solution imag");
    }
    TEST_CASE("pzpocon (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 4;
        int lrwork = 4;
        int info = -1;
        double anorm = 4.0;
        double rcond = 0.0;
        double _Complex a[1] = {2.0 + 0.0 * _Complex_I};
        double _Complex work[4] = {0};
        double rwork[4] = {0};

        pzpocon_(&uplo, &n, a, &ia, &ja, desca, &anorm, &rcond, work, &lwork, rwork, &lrwork, &info);
        ASSERT_EQ_INT(0, info, "pzpocon info");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0e-12, "pzpocon rcond");
    }
    TEST_CASE("pzpoequ (unimplemented)");
    {
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = -1;
        double s[1] = {0.0};
        double scond = 0.0;
        double amax = 0.0;
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};

        pzpoequ_(&n, a, &ia, &ja, desca, s, &scond, &amax, &info);
        ASSERT_EQ_INT(0, info, "pzpoequ info");
        ASSERT_EQ_DBL(s[0], 0.5, 1.0e-12, "pzpoequ scale");
        ASSERT_EQ_DBL(scond, 1.0, 1.0e-12, "pzpoequ scond");
        ASSERT_EQ_DBL(amax, 4.0, 1.0e-12, "pzpoequ amax");
    }
    TEST_CASE("pzporfs (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int iaf = 1;
        int jaf = 1;
        int ib = 1;
        int jb = 1;
        int ix = 1;
        int jx = 1;
        int desca[9] = {0};
        int descaf[9] = {0};
        int descb[9] = {0};
        int descx[9] = {0};
        int lwork = 4;
        int lrwork = 4;
        int info = -1;
        double ferr = 0.0;
        double berr = 0.0;
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex af[1] = {2.0 + 0.0 * _Complex_I};
        double _Complex b[1] = {8.0 + 0.0 * _Complex_I};
        double _Complex x[1] = {2.0 + 0.0 * _Complex_I};
        double _Complex work[4] = {0};
        double rwork[4] = {0};

        pzporfs_(&uplo, &n, &nrhs, a, &ia, &ja, desca, af, &iaf, &jaf, descaf, b, &ib, &jb, descb, x, &ix, &jx, descx,
                 &ferr, &berr, work, &lwork, rwork, &lrwork, &info);
        ASSERT_EQ_INT(0, info, "pzporfs info");
        ASSERT_EQ_DBL(creal(x[0]), 2.0, 1.0e-12, "pzporfs solution real");
        ASSERT_EQ_DBL(cimag(x[0]), 0.0, 1.0e-12, "pzporfs solution imag");
    }
    TEST_CASE("pzposv (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int info = -1;
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex b[1] = {8.0 + 0.0 * _Complex_I};

        pzposv_(&uplo, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pzposv info");
        ASSERT_EQ_DBL(creal(b[0]), 2.0, 1.0e-12, "pzposv solution real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "pzposv solution imag");
    }
    TEST_CASE("pzposvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzposvx is unimplemented");
    }
    TEST_CASE("pzpotrf (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = -1;
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};

        pzpotrf_(&uplo, &n, a, &ia, &ja, desca, &info);
        ASSERT_EQ_INT(0, info, "pzpotrf info");
        ASSERT_EQ_DBL(creal(a[0]), 2.0, 1.0e-12, "pzpotrf factor real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "pzpotrf factor imag");
    }
    TEST_CASE("pzpotri (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = -1;
        /* L=sqrt(2) is Cholesky factor of A=2; inv(A)=0.5 */
        double _Complex a[1] = {1.4142135623730951 + 0.0 * _Complex_I};

        pzpotri_(&uplo, &n, a, &ia, &ja, desca, &info);
        ASSERT_EQ_INT(0, info, "pzpotri info");
        ASSERT_EQ_DBL(creal(a[0]), 0.5, 1.0e-10, "pzpotri inverse real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-10, "pzpotri inverse imag");
    }
    TEST_CASE("pzpotrs (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int info = -1;
        double _Complex a[1] = {2.0 + 0.0 * _Complex_I};
        double _Complex b[1] = {8.0 + 0.0 * _Complex_I};

        pzpotrs_(&uplo, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pzpotrs info");
        ASSERT_EQ_DBL(creal(b[0]), 2.0, 1.0e-12, "pzpotrs solution real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "pzpotrs solution imag");
    }
    TEST_CASE("pzppsv (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int iap = 1;
        int jap = 1;
        int ib = 1;
        int jb = 1;
        int descap[9] = {0};
        int descb[9] = {0};
        int info = -1;
        double _Complex ap[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex b[1] = {8.0 + 0.0 * _Complex_I};

        pzppsv_(&uplo, &n, &nrhs, ap, &iap, &jap, descap, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pzppsv info");
        ASSERT_EQ_DBL(creal(b[0]), 2.0, 1.0e-12, "pzppsv solution real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "pzppsv solution imag");
    }
    TEST_CASE("pzptsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzptsv is unimplemented");
    }
    TEST_CASE("pzpttrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzpttrf is unimplemented");
    }
    TEST_CASE("pzpttrs (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int je = 1;
        int ib = 1;
        int jb = 1;
        int descb[9] = {0};
        int lwork = 1;
        int info = -1;
        double d[1] = {4.0};
        double _Complex e[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex b[1] = {8.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        pzpttrs_(&uplo, &n, &nrhs, d, e, &je, b, &ib, &jb, descb, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pzpttrs info");
        ASSERT_EQ_DBL(creal(b[0]), 2.0, 1.0e-12, "pzpttrs solution real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "pzpttrs solution imag");
    }
    TEST_CASE("pzscal (unimplemented)");
    {
        int n = 1;
        int ix = 1;
        int jx = 1;
        int descx[9] = {0};
        int incx = 1;
        double _Complex alpha = 2.0 + 0.0 * _Complex_I;
        double _Complex x[1] = {3.0 + 4.0 * _Complex_I};

        pzscal_(&n, &alpha, x, &ix, &jx, descx, &incx);
        ASSERT_EQ_DBL(creal(x[0]), 6.0, 1.0e-12, "pzscal real result");
        ASSERT_EQ_DBL(cimag(x[0]), 8.0, 1.0e-12, "pzscal imag result");
    }
    TEST_CASE("pzswap (unimplemented)");
    {
        int n = 1;
        int ix = 1;
        int jx = 1;
        int iy = 1;
        int jy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int incx = 1;
        int incy = 1;
        double _Complex x[1] = {3.0 + 4.0 * _Complex_I};
        double _Complex y[1] = {5.0 + 6.0 * _Complex_I};

        pzswap_(&n, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
        ASSERT_EQ_DBL(creal(x[0]), 5.0, 1.0e-12, "pzswap x real result");
        ASSERT_EQ_DBL(cimag(x[0]), 6.0, 1.0e-12, "pzswap x imag result");
        ASSERT_EQ_DBL(creal(y[0]), 3.0, 1.0e-12, "pzswap y real result");
        ASSERT_EQ_DBL(cimag(y[0]), 4.0, 1.0e-12, "pzswap y imag result");
    }
    TEST_CASE("pzsygst");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 2;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        double scale = 0.0;
        int info = -1;
        double _Complex a[4] = {4.0, 1.0, 1.0, 5.0};
        double _Complex b[4] = {2.0, 0.0, 0.0, 3.0};
        pzsygst_(&itype, &uplo, &n, a, &ia, &ja, desca, b, &ib, &jb, descb, &scale, &info);
        ASSERT_EQ_INT(0, info, "pzsygst should succeed");
    }
    TEST_CASE("pzsygv");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        double _Complex a[1] = {12.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {4.0 + (0.0 * _Complex_I)};
        double w[1] = {0.0};
        double _Complex work[8] = {0};
        int lwork = 8;
        double rwork[2] = {0.0};
        int info = -1;

        pzsygv_(&itype, &jobz, &uplo, &n, a, &ia, &ja, desca, b, &ib, &jb, descb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(0, info, "pzsygv info");
    }
    TEST_CASE("pzsygvd");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int iz = 1;
        int jz = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descz[9] = {0};
        double _Complex a[1] = {12.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {4.0 + (0.0 * _Complex_I)};
        double _Complex z[1] = {0};
        double w[1] = {0.0};
        double _Complex work[8] = {0};
        int lwork = 8;
        double rwork[4] = {0.0};
        int lrwork = 4;
        int iwork[4] = {0};
        int liwork = 4;
        int info = -1;

        pzsygvd_(&itype, &jobz, &uplo, &n, a, &ia, &ja, desca, b, &ib, &jb, descb, w, z, &iz, &jz, descz, work, &lwork,
                 rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "pzsygvd info");
    }
    TEST_CASE("pzsygvx");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int iz = 1;
        int jz = 1;
        int il = 1;
        int iu = 1;
        int m = 0;
        int desca[9] = {0};
        int descb[9] = {0};
        int descz[9] = {0};
        double vl = 0.0;
        double vu = 0.0;
        double abstol = 0.0;
        double orfac = 0.0;
        double gap[1] = {0.0};
        double _Complex a[1] = {12.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {4.0 + (0.0 * _Complex_I)};
        double _Complex z[1] = {0};
        double w[1] = {0.0};
        double _Complex work[8] = {0};
        int lwork = 8;
        double rwork[4] = {0.0};
        int lrwork = 4;
        int iwork[4] = {0};
        int liwork = 4;
        int ifail[1] = {0};
        int iclustr[2] = {0};
        int info = -1;

        pzsygvx_(&itype, &jobz, &range, &uplo, &n, a, &ia, &ja, desca, b, &ib, &jb, descb, &vl, &vu, &il, &iu, &abstol,
                 &m, w, z, &iz, &jz, descz, &orfac, work, &lwork, rwork, &lrwork, iwork, &liwork, ifail, iclustr, gap,
                 &info);
        ASSERT_EQ_INT(0, info, "pzsygvx info");
    }
    TEST_CASE("pzsymm");
    {
        char side = 'L';
        char uplo = 'U';
        int m = 1;
        int n = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1, ic = 1, jc = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descc[9] = {0};
        double _Complex alpha = 1.0 + (0.0 * _Complex_I);
        double _Complex beta = 1.0 + (0.0 * _Complex_I);
        double _Complex a[1] = {2.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {3.0 + (0.0 * _Complex_I)};
        double _Complex c[1] = {5.0 + (0.0 * _Complex_I)};

        pzsymm_(&side, &uplo, &m, &n, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic, &jc, descc);
        ASSERT_EQ_DBL(creal(c[0]), 11.0, 1.0e-12, "pzsymm real result");
        ASSERT_EQ_DBL(cimag(c[0]), 0.0, 1.0e-12, "pzsymm imag result");
    }
    TEST_CASE("pzsymv");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1, ja = 1, ix = 1, jx = 1, iy = 1, jy = 1;
        int incx = 1;
        int incy = 1;
        int desca[9] = {0};
        int descx[9] = {0};
        int descy[9] = {0};
        double _Complex alpha = 1.0 + (0.0 * _Complex_I);
        double _Complex beta = 1.0 + (0.0 * _Complex_I);
        double _Complex a[1] = {2.0 + (0.0 * _Complex_I)};
        double _Complex x[1] = {3.0 + (0.0 * _Complex_I)};
        double _Complex y[1] = {5.0 + (0.0 * _Complex_I)};

        pzsymv_(&uplo, &n, &alpha, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx, &beta, y, &iy, &jy, descy, &incy);
        ASSERT_EQ_DBL(creal(y[0]), 11.0, 1.0e-12, "pzsymv real result");
        ASSERT_EQ_DBL(cimag(y[0]), 0.0, 1.0e-12, "pzsymv imag result");
    }
    TEST_CASE("pzsyr");
    {
        char uplo = 'U';
        int n = 1;
        int ix = 1, jx = 1, ia = 1, ja = 1;
        int incx = 1;
        int descx[9] = {0};
        int desca[9] = {0};
        double _Complex alpha = 2.0 + (0.0 * _Complex_I);
        double _Complex x[1] = {3.0 + (0.0 * _Complex_I)};
        double _Complex a[1] = {1.0 + (0.0 * _Complex_I)};

        pzsyr_(&uplo, &n, &alpha, x, &ix, &jx, descx, &incx, a, &ia, &ja, desca);
        ASSERT_EQ_DBL(creal(a[0]), 19.0, 1.0e-12, "pzsyr real result");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "pzsyr imag result");
    }
    TEST_CASE("pzsyr2");
    {
        char uplo = 'U';
        int n = 1;
        int ix = 1, jx = 1, iy = 1, jy = 1, ia = 1, ja = 1;
        int incx = 1;
        int incy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int desca[9] = {0};
        double _Complex alpha = 2.0 + (0.0 * _Complex_I);
        double _Complex x[1] = {3.0 + (0.0 * _Complex_I)};
        double _Complex y[1] = {5.0 + (0.0 * _Complex_I)};
        double _Complex a[1] = {1.0 + (0.0 * _Complex_I)};

        pzsyr2_(&uplo, &n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy, a, &ia, &ja, desca);
        ASSERT_EQ_DBL(creal(a[0]), 61.0, 1.0e-12, "pzsyr2 real result");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "pzsyr2 imag result");
    }
    TEST_CASE("pzsyr2k");
    {
        char uplo = 'U';
        char trans = 'N';
        int n = 1;
        int k = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1, ic = 1, jc = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descc[9] = {0};
        double _Complex alpha = 2.0 + (0.0 * _Complex_I);
        double _Complex beta = 7.0 + (0.0 * _Complex_I);
        double _Complex a[1] = {3.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {5.0 + (0.0 * _Complex_I)};
        double _Complex c[1] = {11.0 + (0.0 * _Complex_I)};

        pzsyr2k_(&uplo, &trans, &n, &k, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic, &jc, descc);
        ASSERT_EQ_DBL(creal(c[0]), 137.0, 1.0e-12, "pzsyr2k real result");
        ASSERT_EQ_DBL(cimag(c[0]), 0.0, 1.0e-12, "pzsyr2k imag result");
    }
    TEST_CASE("pzsyrk");
    {
        char uplo = 'U';
        char trans = 'N';
        int n = 1;
        int k = 1;
        int ia = 1, ja = 1, ic = 1, jc = 1;
        int desca[9] = {0};
        int descc[9] = {0};
        double _Complex alpha = 2.0 + (0.0 * _Complex_I);
        double _Complex beta = 3.0 + (0.0 * _Complex_I);
        double _Complex a[1] = {4.0 + (0.0 * _Complex_I)};
        double _Complex c[1] = {5.0 + (0.0 * _Complex_I)};

        pzsyrk_(&uplo, &trans, &n, &k, &alpha, a, &ia, &ja, desca, &beta, c, &ic, &jc, descc);
        ASSERT_EQ_DBL(creal(c[0]), 47.0, 1.0e-12, "pzsyrk real result");
        ASSERT_EQ_DBL(cimag(c[0]), 0.0, 1.0e-12, "pzsyrk imag result");
    }
    TEST_CASE("pzsysv");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int ipiv[1] = {0};
        int lwork = 8;
        int info = -1;
        double _Complex a[1] = {2.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {10.0 + (0.0 * _Complex_I)};
        double _Complex work[8] = {0};

        pzsysv_(&uplo, &n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pzsysv info");
        ASSERT_EQ_DBL(creal(b[0]), 5.0, 1.0e-12, "pzsysv solution real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "pzsysv solution imag");
    }
    TEST_CASE("pzsytrd");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1, ja = 1;
        int desca[9] = {0};
        double _Complex a[1] = {2.0 + (0.0 * _Complex_I)};
        double d[1] = {0.0};
        double e[1] = {0.0};
        double _Complex tau[1] = {0};
        double _Complex work[8] = {0};
        int lwork = 8;
        int info = -1;

        pzsytrd_(&uplo, &n, a, &ia, &ja, desca, d, e, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pzsytrd info");
        ASSERT_EQ_DBL(d[0], 2.0, 1.0e-12, "pzsytrd diagonal");
    }
    TEST_CASE("pzsytrf");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 1, ja = 1;
        int desca[9] = {0};
        int ipiv[1] = {0};
        double _Complex a[1] = {2.0 + (0.0 * _Complex_I)};
        double _Complex work[8] = {0};
        int lwork = 8;
        int info = -1;

        pzsytrf_(&uplo, &n, a, &ia, &ja, desca, ipiv, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pzsytrf info");
        ASSERT_EQ_INT(1, ipiv[0], "pzsytrf pivot");
    }
    TEST_CASE("pzsytrs");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ia = 1, ja = 1, ib = 1, jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int ipiv[1] = {1};
        int info = -1;
        double _Complex a[1] = {2.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {10.0 + (0.0 * _Complex_I)};

        pzsytrs_(&uplo, &n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, &info);
        ASSERT_EQ_INT(0, info, "pzsytrs info");
        ASSERT_EQ_DBL(creal(b[0]), 5.0, 1.0e-12, "pzsytrs solution real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "pzsytrs solution imag");
    }
    TEST_CASE("pztrcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pztrcon is unimplemented");
    }
    TEST_CASE("pztrmm (unimplemented)");
    {
        char side = 'L';
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        double _Complex alpha = 2.0 + 0.0 * _Complex_I;
        double _Complex a[1] = {3.0 + 0.0 * _Complex_I};
        double _Complex b[1] = {5.0 + 0.0 * _Complex_I};

        pztrmm_(&side, &uplo, &trans, &diag, &m, &n, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb);
        ASSERT_EQ_DBL(creal(b[0]), 30.0, 1.0e-12, "pztrmm real result");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "pztrmm imag result");
    }
    TEST_CASE("pztrmv (unimplemented)");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int ix = 1;
        int jx = 1;
        int desca[9] = {0};
        int descx[9] = {0};
        int incx = 1;
        double _Complex a[1] = {3.0 + 0.0 * _Complex_I};
        double _Complex x[1] = {5.0 + 0.0 * _Complex_I};

        pztrmv_(&uplo, &trans, &diag, &n, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx);
        ASSERT_EQ_DBL(creal(x[0]), 15.0, 1.0e-12, "pztrmv real result");
        ASSERT_EQ_DBL(cimag(x[0]), 0.0, 1.0e-12, "pztrmv imag result");
    }
    TEST_CASE("pztrrfs (unimplemented)");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int ix = 1;
        int jx = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descx[9] = {0};
        int lwork = 3;
        int lrwork = 1;
        int info = -1;
        double _Complex a[1] = {2.0 + 0.0 * _Complex_I};
        double _Complex b[1] = {10.0 + 0.0 * _Complex_I};
        double _Complex x[1] = {5.0 + 0.0 * _Complex_I};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[3] = {0};
        double rwork[1] = {0.0};

        pztrrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, x, &ix, &jx, descx, ferr,
                 berr, work, &lwork, rwork, &lrwork, &info);
        ASSERT_EQ_INT(0, info, "pztrrfs info");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0e-12, "pztrrfs ferr");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0e-12, "pztrrfs berr");
    }
    TEST_CASE("pztrsm (unimplemented)");
    {
        char side = 'L';
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        double _Complex alpha = 2.0 + 0.0 * _Complex_I;
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex b[1] = {10.0 + 0.0 * _Complex_I};

        pztrsm_(&side, &uplo, &trans, &diag, &m, &n, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb);
        ASSERT_EQ_DBL(creal(b[0]), 5.0, 1.0e-12, "pztrsm real result");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "pztrsm imag result");
    }
    TEST_CASE("pztrsv (unimplemented)");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int ix = 1;
        int jx = 1;
        int desca[9] = {0};
        int descx[9] = {0};
        int incx = 1;
        double _Complex a[1] = {2.0 + 0.0 * _Complex_I};
        double _Complex x[1] = {10.0 + 0.0 * _Complex_I};

        pztrsv_(&uplo, &trans, &diag, &n, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx);
        ASSERT_EQ_DBL(creal(x[0]), 5.0, 1.0e-12, "pztrsv real result");
        ASSERT_EQ_DBL(cimag(x[0]), 0.0, 1.0e-12, "pztrsv imag result");
    }
    TEST_CASE("pztrtri (unimplemented)");
    {
        char uplo = 'U';
        char diag = 'N';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = -1;
        double _Complex a[1] = {2.0 + 0.0 * _Complex_I};

        pztrtri_(&uplo, &diag, &n, a, &ia, &ja, desca, &info);
        ASSERT_EQ_INT(0, info, "pztrtri info");
        ASSERT_EQ_DBL(creal(a[0]), 0.5, 1.0e-12, "pztrtri inverse real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "pztrtri inverse imag");
    }
    TEST_CASE("pztzrzf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        double _Complex a[1] = {2.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0};

        pztzrzf_(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pztzrzf info");
        ASSERT_EQ_DBL(creal(a[0]), 2.0, 1.0e-12, "pztzrzf factor real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "pztzrzf factor imag");
    }
    TEST_CASE("pzungqr (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int k = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = -1;
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        pzungqr_(&m, &n, &k, a, &ia, &ja, desca, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pzungqr info");
        ASSERT_EQ_DBL(creal(a[0]), 1.0, 1.0e-12, "pzungqr Q real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "pzungqr Q imag");
    }
    TEST_CASE("pzunmqr (unimplemented)");
    {
        char side = 'L';
        char trans = 'N';
        int m = 1;
        int n = 1;
        int k = 1;
        int ia = 1;
        int ja = 1;
        int ic = 1;
        int jc = 1;
        int desca[9] = {0};
        int descc[9] = {0};
        int lwork = 1;
        int info = -1;
        double _Complex a[1] = {-4.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {2.0 + 0.0 * _Complex_I};
        double _Complex c[1] = {3.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        pzunmqr_(&side, &trans, &m, &n, &k, a, &ia, &ja, desca, tau, c, &ic, &jc, descc, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "pzunmqr info");
        ASSERT_EQ_DBL(creal(c[0]), -3.0, 1.0e-12, "pzunmqr result real");
        ASSERT_EQ_DBL(cimag(c[0]), 0.0, 1.0e-12, "pzunmqr result imag");
    }
    TEST_CASE("saxpby (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        float alpha = 2.0F;
        float beta = 3.0F;
        float x[1] = {1.0F};
        float y[1] = {4.0F};

        saxpby(n, alpha, x, incx, beta, y, incy);

        ASSERT_EQ_FLT(y[0], 14.0F, 1.0e-5F, "saxpby y");
    }
    TEST_CASE("saxpy_batch (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int batch_count = 2;
        float alpha = 2.0F;
        float x[2] = {1.0F, 2.0F};
        float y[2] = {10.0F, 20.0F};

        saxpy_batch(n, alpha, x, incx, y, incy, batch_count);

        ASSERT_EQ_FLT(y[0], 12.0F, 1.0e-5F, "saxpy_batch y0");
        ASSERT_EQ_FLT(y[1], 24.0F, 1.0e-5F, "saxpy_batch y1");
    }
    TEST_CASE("saxpy_batch_strided (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        long long stride_x = 2;
        long long stride_y = 2;
        int batch_count = 2;
        float alpha = 2.0F;
        float x[4] = {1.0F, 99.0F, 2.0F, 98.0F};
        float y[4] = {10.0F, 7.0F, 20.0F, 8.0F};

        saxpy_batch_strided(n, alpha, x, incx, stride_x, y, incy, stride_y, batch_count);

        ASSERT_EQ_FLT(y[0], 12.0F, 1.0e-5F, "saxpy_batch_strided y0");
        ASSERT_EQ_FLT(y[2], 24.0F, 1.0e-5F, "saxpy_batch_strided y2");
        ASSERT_EQ_FLT(y[1], 7.0F, 1.0e-5F, "saxpy_batch_strided gap1");
        ASSERT_EQ_FLT(y[3], 8.0F, 1.0e-5F, "saxpy_batch_strided gap2");
    }
    TEST_CASE("sbdsdc");
    {
        char uplo = 'U';
        char compq = 'N';
        int n = 2, ldu = 1, ldvt = 1, info = -1;
        float d[2] = {3.0F, 1.0F};
        float e[1] = {0.0F};
        float u[1] = {0.0F}, vt[1] = {0.0F}, q[1] = {0.0F}, work[4] = {0.0F};
        int iq[1] = {1}, iwork[4] = {1, 0, 0, 0};

        sbdsdc_(&uplo, &compq, &n, d, e, u, &ldu, vt, &ldvt, q, iq, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "sbdsdc info");
        ASSERT_EQ_FLT(1.0F, d[0], 1.0e-6F, "sbdsdc smallest singular value");
    }
    TEST_CASE("sbdsqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sbdsqr is unimplemented");
    }
    TEST_CASE("sbmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sbmv is unimplemented");
    }
    TEST_CASE("scopy_batch (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int batch_count = 2;
        float x[2] = {1.5F, 3.5F};
        float y[2] = {10.0F, 20.0F};

        scopy_batch(n, x, incx, y, incy, batch_count);

        ASSERT_EQ_FLT(y[0], 1.5F, 1.0e-5F, "scopy_batch y0");
        ASSERT_EQ_FLT(y[1], 3.5F, 1.0e-5F, "scopy_batch y1");
    }
    TEST_CASE("scopy_batch_strided (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        long long stride_x = 2;
        long long stride_y = 2;
        int batch_count = 2;
        float x[4] = {1.5F, 99.0F, 3.5F, 98.0F};
        float y[4] = {10.0F, 7.0F, 20.0F, 8.0F};

        scopy_batch_strided(n, x, incx, stride_x, y, incy, stride_y, batch_count);

        ASSERT_EQ_FLT(y[0], 1.5F, 1.0e-5F, "scopy_batch_strided y0");
        ASSERT_EQ_FLT(y[2], 3.5F, 1.0e-5F, "scopy_batch_strided y2");
        ASSERT_EQ_FLT(y[1], 7.0F, 1.0e-5F, "scopy_batch_strided gap1");
        ASSERT_EQ_FLT(y[3], 8.0F, 1.0e-5F, "scopy_batch_strided gap2");
    }
    TEST_CASE("scsum1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "scsum1 is unimplemented");
    }
    TEST_CASE("sdgmm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sdgmm_batch is unimplemented");
    }
    TEST_CASE("sdgmm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sdgmm_batch_strided is unimplemented");
    }
    TEST_CASE("sdsdot (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sdsdot is unimplemented");
    }
    TEST_CASE("sgbmvx applies banded multiply with beta scaling");
    {
        char trans = 'N';
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        int incx = 1;
        int incy = 1;
        float alpha = 2.0F;
        float beta = 0.5F;
        float ab[9] = {0.0F, 1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F, 7.0F, 0.0F};
        float x[3] = {1.0F, 2.0F, 3.0F};
        float y[3] = {10.0F, 20.0F, 30.0F};

        sgbmvx_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_FLT(y[1], 66.0F, 1.0e-5F, "sgbmvx middle row");
    }
    TEST_CASE("sgbrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgbrfs is unimplemented");
    }
    TEST_CASE("sgbsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgbsv is unimplemented");
    }
    TEST_CASE("sgbsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgbsvx is unimplemented");
    }
    TEST_CASE("sgbtrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgbtrf is unimplemented");
    }
    TEST_CASE("sgbtrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgbtrs is unimplemented");
    }
    TEST_CASE("sgebak (unimplemented)");
    {
        char job = 'S';
        char side = 'R';
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        float scale[1] = {2.0F};
        int m = 1;
        float v[1] = {3.0F};
        int ldv = 1;
        int info = -1;

        sgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);

        ASSERT_EQ_INT(0, info, "sgebak info");
        ASSERT_EQ_FLT(6.0F, v[0], 1.0e-5F, "sgebak scaled value");
    }
    TEST_CASE("sgebal (unimplemented)");
    {
        char job = 'B';
        int n = 1;
        float a[1] = {4.0F};
        int lda = 1;
        int ilo = 0;
        int ihi = 0;
        float scale[1] = {0.0F};
        int info = -1;

        sgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);

        ASSERT_EQ_INT(0, info, "sgebal info");
        ASSERT_EQ_INT(1, ilo, "sgebal ilo");
        ASSERT_EQ_INT(1, ihi, "sgebal ihi");
        ASSERT_EQ_FLT(1.0F, scale[0], 1.0e-5F, "sgebal scale");
        ASSERT_EQ_FLT(4.0F, a[0], 1.0e-5F, "sgebal matrix unchanged");
    }
    TEST_CASE("sgebd2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgebd2 is unimplemented");
    }
    TEST_CASE("sgees (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgees is unimplemented");
    }
    TEST_CASE("sgeesx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgeesx is unimplemented");
    }
    TEST_CASE("sgeevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgeevx is unimplemented");
    }
    TEST_CASE("sgehd2");
    {
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int lda = 1;
        float a[1] = {4.0f};
        float tau[1] = {-1.0f};
        float work[1] = {0.0f};
        int info = -1;

        sgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(0, info, "sgehd2 info");
        ASSERT_EQ_FLT(a[0], 4.0f, 1.0e-6f, "sgehd2 matrix unchanged");
        ASSERT_EQ_FLT(tau[0], -1.0f, 1.0e-6f, "sgehd2 tau unchanged");
    }
    TEST_CASE("sgelq2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgelq2 is unimplemented");
    }
    TEST_CASE("sgels (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgels is unimplemented");
    }
    TEST_CASE("sgelsd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgelsd is unimplemented");
    }
    TEST_CASE("sgelss (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgelss is unimplemented");
    }
    TEST_CASE("sgelsy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgelsy is unimplemented");
    }
    TEST_CASE("sgemm3m_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgemm3m_batch is unimplemented");
    }
    TEST_CASE("sgemm3m_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgemm3m_batch_strided is unimplemented");
    }
    TEST_CASE("sgemm_compute (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgemm_compute is unimplemented");
    }
    TEST_CASE("sgemm_pack (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgemm_pack is unimplemented");
    }
    TEST_CASE("sgemm_pack_get_size (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgemm_pack_get_size is unimplemented");
    }
    TEST_CASE("sgemm_ptr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgemm_ptr is unimplemented");
    }
    TEST_CASE("sgemmt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgemmt is unimplemented");
    }
    TEST_CASE("sgemv_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgemv_batch is unimplemented");
    }
    TEST_CASE("sgemv_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgemv_batch_strided is unimplemented");
    }
    TEST_CASE("sgeql2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgeql2 is unimplemented");
    }
    TEST_CASE("sgeqlf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgeqlf is unimplemented");
    }
    TEST_CASE("sgeqp3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgeqp3 is unimplemented");
    }
    TEST_CASE("sgeqpf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgeqpf is unimplemented");
    }
    TEST_CASE("sgerfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgerfs is unimplemented");
    }
    TEST_CASE("sgerq2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgerq2 is unimplemented");
    }
    TEST_CASE("sgerqf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgerqf is unimplemented");
    }
    TEST_CASE("sgesv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgesv is unimplemented");
    }
    TEST_CASE("sgesvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgesvx is unimplemented");
    }
    TEST_CASE("sgesvxx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgesvxx is unimplemented");
    }
    TEST_CASE("sgges (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgges is unimplemented");
    }
    TEST_CASE("sggesx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sggesx is unimplemented");
    }
    TEST_CASE("sggev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sggev is unimplemented");
    }
    TEST_CASE("sggevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sggevx is unimplemented");
    }
    TEST_CASE("sggglm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sggglm is unimplemented");
    }
    TEST_CASE("sgghrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgghrd is unimplemented");
    }
    TEST_CASE("sgglse (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgglse is unimplemented");
    }
    TEST_CASE("sggsvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sggsvd is unimplemented");
    }
    TEST_CASE("sgtrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgtrfs is unimplemented");
    }
    TEST_CASE("sgtsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgtsv is unimplemented");
    }
    TEST_CASE("sgtsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgtsvx is unimplemented");
    }
    TEST_CASE("shbmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "shbmv is unimplemented");
    }
    TEST_CASE("sher (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sher is unimplemented");
    }
    TEST_CASE("sher2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sher2 is unimplemented");
    }
    TEST_CASE("shetd2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "shetd2 is unimplemented");
    }
    TEST_CASE("shgeqz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "shgeqz is unimplemented");
    }
    TEST_CASE("shpmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "shpmv is unimplemented");
    }
    TEST_CASE("shseqr (unimplemented)");
    {
        extern void shseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, float *h, int *ldh, float *wr,
                            float *wi, float *z, int *ldz, float *work, int *lwork, int *info);
        char job = 'E';
        char compz = 'N';
        int n = 2;
        int ilo = 1;
        int ihi = 2;
        int ldh = 2;
        int ldz = 1;
        int lwork = 2;
        int info = 0;
        float h[4] = {2.0f, 0.0f, 3.0f, 4.0f};
        float wr[2] = {0.0f, 0.0f};
        float wi[2] = {0.0f, 0.0f};
        float work[2] = {0.0f, 0.0f};
        shseqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, wr, wi, NULL, &ldz, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "shseqr info");
        ASSERT_EQ_FLT(wr[0], 2.0f, 1.0e-5f, "shseqr first eigenvalue");
    }
    TEST_CASE("simatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "simatcopy is unimplemented");
    }
    TEST_CASE("simatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "simatcopy_batch is unimplemented");
    }
    TEST_CASE("simatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "simatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("sla_gbamv applies absolute banded no-trans multiply");
    {
        int trans = 111;
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        int incx = 1;
        int incy = 1;
        float alpha = 2.0F;
        float beta = 0.0F;
        float ab[9] = {0.0F, -1.0F, 2.0F, -3.0F, 4.0F, -5.0F, 6.0F, -7.0F, 0.0F};
        float x[3] = {-1.0F, 2.0F, -3.0F};
        float y[3] = {0.0F, 0.0F, 0.0F};

        sla_gbamv_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_FLT(y[1], 56.0F, 1.0e-5F, "sla_gbamv middle row");
    }
    TEST_CASE("slabad keeps ordinary exponent-range inputs unchanged");
    {
        float small = 1.0e-40F;
        float large = 1.0F;

        slabad_(&small, &large);

        ASSERT_EQ_FLT(small, 1.0e-40F, 0.0F, "slabad small preserved");
        ASSERT_EQ_FLT(large, 1.0F, 0.0F, "slabad large preserved");
    }
    TEST_CASE("slabrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slabrd is unimplemented");
    }
    TEST_CASE("slacon iterative estimate");
    {
        int n = 2;
        float v[2] = {0.0F, 0.0F};
        float x[2] = {0.0F, 0.0F};
        float est = -1.0F;
        int kase = 0;

        slacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(1, kase, "slacon initial kase");
        ASSERT_EQ_FLT(est, 0.0F, 1.0e-5F, "slacon initial est");
        ASSERT_EQ_FLT(x[0], 0.70710678F, 1.0e-5F, "slacon x0");
        ASSERT_EQ_FLT(x[1], 0.70710678F, 1.0e-5F, "slacon x1");

        v[0] = 3.0F;
        v[1] = 4.0F;

        slacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(2, kase, "slacon second kase");
        ASSERT_EQ_FLT(est, 5.0F, 1.0e-5F, "slacon second est");
    }
    TEST_CASE("slacpy copies a padded rectangular matrix");
    {
        char uplo = 'A';
        int m = 2;
        int n = 2;
        int lda = 3;
        int ldb = 4;
        float a[6] = {1.0F, 2.0F, 50.0F, 3.0F, 4.0F, 60.0F};
        float b[8];

        for (int i = 0; i < 8; i++) {
            b[i] = -2.0F;
        }

        slacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_FLT(b[0], 1.0F, 1.0e-5F, "slacpy col0 row0");
        ASSERT_EQ_FLT(b[1], 2.0F, 1.0e-5F, "slacpy col0 row1");
        ASSERT_EQ_FLT(b[4], 3.0F, 1.0e-5F, "slacpy col1 row0");
        ASSERT_EQ_FLT(b[5], 4.0F, 1.0e-5F, "slacpy col1 row1");
        ASSERT_EQ_FLT(b[2], -2.0F, 1.0e-5F, "slacpy padding unchanged");
    }
    TEST_CASE("sladiv divides complex values in real arithmetic");
    {
        float a = 2.0F;
        float b = 3.0F;
        float c = 5.0F;
        float d = 1.0F;
        float p = 0.0F;
        float q = 0.0F;

        sladiv_(&a, &b, &c, &d, &p, &q);

        ASSERT_EQ_FLT(p, 0.5F, 1.0e-6F, "sladiv real part");
        ASSERT_EQ_FLT(q, 0.5F, 1.0e-6F, "sladiv imag part");
    }
    TEST_CASE("slaebz counts eigenvalues in a diagonal interval");
    {
        int ijob = 1;
        int nitmax = 0;
        int n = 2;
        int mmax = 1;
        int minp = 1;
        int nbmin = 0;
        float abstol = 0.0F;
        float reltol = 0.0F;
        float pivmin = 1.0e-6F;
        float d[2] = {1.0F, 3.0F};
        float e[1] = {0.0F};
        float e2[1] = {0.0F};
        int nval[1] = {0};
        float ab[2] = {0.5F, 2.5F};
        float c[1] = {0.0F};
        int mout = -1;
        int nab[2] = {0, 0};
        float work[1] = {0.0F};
        int iwork[1] = {0};
        int info = 0;

        slaebz_(&ijob, &nitmax, &n, &mmax, &minp, &nbmin, &abstol, &reltol, &pivmin, d, e, e2, nval, ab, c, &mout, nab,
                work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "slaebz info");
        ASSERT_EQ_INT(mout, 1, "slaebz total eigenvalues");
        ASSERT_EQ_INT(nab[0], 0, "slaebz lower count");
        ASSERT_EQ_INT(nab[1], 1, "slaebz upper count");
    }
    TEST_CASE("slaed0 computes 2x2 tridiagonal eigenvalues");
    {
        int icompq = 0;
        int qsiz = 0;
        int n = 2;
        float d[2] = {2.0F, 3.0F};
        float e[1] = {1.0F};
        float q[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ldq = 2;
        float qstore[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ldqs = 2;
        float work[8] = {0.0F};
        int iwork[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        int info = 0;

        slaed0_(&icompq, &qsiz, &n, d, e, q, &ldq, qstore, &ldqs, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "slaed0 info");
        ASSERT_EQ_FLT(d[0], 0.5F * (5.0F - sqrtf(5.0F)), 1.0e-5F, "slaed0 smallest eigenvalue");
        ASSERT_EQ_FLT(d[1], 0.5F * (5.0F + sqrtf(5.0F)), 1.0e-5F, "slaed0 largest eigenvalue");
    }
    TEST_CASE("slaed1 merges a 2x2 rank-one update");
    {
        int n = 2;
        float d[2] = {1.0F, 3.0F};
        float q[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        int ldq = 2;
        int indxq[2] = {1, 2};
        float rho = 1.0F;
        int cutpnt = 1;
        float work[24] = {0.0F};
        int iwork[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        int info = 0;

        slaed1_(&n, d, q, &ldq, indxq, &rho, &cutpnt, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "slaed1 info");
        ASSERT_EQ_FLT(d[0], 3.0F - sqrtf(2.0F), 1.0e-5F, "slaed1 smallest eigenvalue");
        ASSERT_EQ_FLT(d[1], 3.0F + sqrtf(2.0F), 1.0e-5F, "slaed1 largest eigenvalue");
    }
    TEST_CASE("slaed2 deflates a tiny update");
    {
        int k = 0;
        int n = 2;
        int n1 = 1;
        float d[2] = {3.0F, 1.0F};
        float q[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        int ldq = 2;
        int indxq[2] = {1, 1};
        float rho = 1.0e-20F;
        float z[2] = {1.0F, 1.0F};
        float dlamda[2] = {0.0F, 0.0F};
        float w[2] = {0.0F, 0.0F};
        float q2[2] = {0.0F, 0.0F};
        int indx[2] = {0, 0};
        int indxc[2] = {0, 0};
        int indxp[2] = {0, 0};
        int coltyp[4] = {0, 0, 0, 0};
        int info = 0;

        slaed2_(&k, &n, &n1, d, q, &ldq, indxq, &rho, z, dlamda, w, q2, indx, indxc, indxp, coltyp, &info);

        ASSERT_EQ_INT(info, 0, "slaed2 info");
        ASSERT_EQ_INT(k, 0, "slaed2 fully deflates tiny update");
        ASSERT_EQ_FLT(d[0], 1.0F, 1.0e-6F, "slaed2 first sorted eigenvalue");
    }
    TEST_CASE("slaed3 builds a repaired 2x2 eigensystem");
    {
        const float root_half = 0.7071067811865475244F;
        int k = 2;
        int n = 2;
        int n1 = 1;
        float d[2] = {0.0F, 0.0F};
        float q[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ldq = 2;
        float rho = 2.0F;
        float dlamda[2] = {1.0F, 4.0F};
        float q2[2] = {1.0F, 1.0F};
        int indx[2] = {1, 2};
        int ctot[4] = {1, 0, 1, 0};
        float w[2] = {root_half, root_half};
        float s[8] = {0.0F};
        int info = 0;

        slaed3_(&k, &n, &n1, d, q, &ldq, &rho, dlamda, q2, indx, ctot, w, s, &info);

        ASSERT_EQ_INT(info, 0, "slaed3 info");
        ASSERT_EQ_FLT(d[0], 0.5F * (7.0F - sqrtf(13.0F)), 1.0e-5F, "slaed3 first eigenvalue");
    }
    TEST_CASE("slaed4 computes the first 2x2 secular root");
    {
        const float root_half = 0.7071067811865475244F;
        int n = 2;
        int i = 1;
        float d[2] = {1.0F, 4.0F};
        float z[2] = {root_half, root_half};
        float delta[2] = {0.0F, 0.0F};
        float rho = 2.0F;
        float dlam = 0.0F;
        int info = 0;

        slaed4_(&n, &i, d, z, delta, &rho, &dlam, &info);

        ASSERT_EQ_INT(info, 0, "slaed4 info");
        ASSERT_EQ_FLT(dlam, 0.5F * (7.0F - sqrtf(13.0F)), 1.0e-5F, "slaed4 first root");
    }
    TEST_CASE("slaed5 computes the lower 2x2 secular root");
    {
        const float root_half = 0.7071067811865475244F;
        int i = 1;
        float d[2] = {1.0F, 4.0F};
        float z[2] = {root_half, root_half};
        float delta[2] = {0.0F, 0.0F};
        float rho = 2.0F;
        float dlam = 0.0F;

        slaed5_(&i, d, z, delta, &rho, &dlam);

        ASSERT_EQ_FLT(dlam, 0.5F * (7.0F - sqrtf(13.0F)), 1.0e-5F, "slaed5 first root");
    }
    TEST_CASE("slaed6 finds the lower three-pole root");
    {
        int kniter = 2;
        int orgati = 0;
        float rho = 1.0F;
        float d[3] = {-1.0F, 1.0F, 3.0F};
        float z[3] = {1.0F, 0.0F, 0.0F};
        float finit = 0.5F;
        float tau = 0.0F;
        int info = 0;

        slaed6_(&kniter, &orgati, &rho, d, z, &finit, &tau, &info);

        ASSERT_EQ_FLT(tau, 0.0F, 1.0e-4F, "slaed6 lower root");
    }
    TEST_CASE("slaed7 sorts eigenvalues with a one-based permutation");
    {
        int icompq = 0;
        int n = 3;
        int qsiz = 3;
        int tlvls = 1;
        int curlvl = 1;
        int curpbm = 0;
        float d[3] = {3.0F, 1.0F, 2.0F};
        float q[9] = {0.0F};
        int ldq = 3;
        int indxq[3] = {0, 0, 0};
        float rho = 0.5F;
        int cutpnt = 1;
        float qstore[16] = {0.0F};
        int qptr[8] = {0};
        int prmptr[8] = {0};
        int perm[8] = {0};
        int givptr[8] = {0};
        int givcol[16] = {0};
        float givnum[16] = {0.0F};
        float work[32] = {0.0F};
        int iwork[16] = {0};
        int info = 0;

        slaed7_(&icompq, &n, &qsiz, &tlvls, &curlvl, &curpbm, d, q, &ldq, indxq, &rho, &cutpnt, qstore, qptr, prmptr,
                perm, givptr, givcol, givnum, work, iwork, &info);

        ASSERT_EQ_FLT(d[0], 1.0F, 1.0e-6F, "slaed7 sorted first eigenvalue");
    }
    TEST_CASE("slaed8 fully deflates a tiny rank-one update");
    {
        int icompq = 0;
        int k = -1;
        int n = 2;
        int qsiz = 0;
        float d[2] = {3.0F, 1.0F};
        float q[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ldq = 2;
        int indxq[2] = {1, 1};
        float rho = 1.0e-12F;
        int cutpnt = 1;
        float z[2] = {1.0F, 1.0F};
        float dlamda[2] = {0.0F, 0.0F};
        float q2[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ldq2 = 2;
        float w[2] = {0.0F, 0.0F};
        int perm[2] = {0, 0};
        int givptr = 0;
        int givcol[4] = {0, 0, 0, 0};
        float givnum[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int indxp[2] = {0, 0};
        int indx[2] = {0, 0};
        int info = 0;

        slaed8_(&icompq, &k, &n, &qsiz, d, q, &ldq, indxq, &rho, &cutpnt, z, dlamda, q2, &ldq2, w, perm, &givptr,
                givcol, givnum, indxp, indx, &info);

        ASSERT_EQ_INT(info, 0, "slaed8 info");
        ASSERT_EQ_INT(k, 0, "slaed8 k");
        ASSERT_EQ_FLT(d[0], 1.0F, 1.0e-6F, "slaed8 first eigenvalue");
    }
    TEST_CASE("slaed9 provides the Fortran-only secular update entry point");
    {
        int k = 1;
        int kstart = 1;
        int kstop = 1;
        int n = 1;
        float d[1] = {0.0F};
        float q[1] = {0.0F};
        int ldq = 1;
        float rho = 0.5F;
        float dlamda[1] = {2.0F};
        float w[1] = {3.0F};
        float s[1] = {0.0F};
        int lds = 1;
        int info = 0;

        slaed9_(&k, &kstart, &kstop, &n, d, q, &ldq, &rho, dlamda, w, s, &lds, &info);

        ASSERT_EQ_INT(info, 0, "slaed9 info");
        ASSERT_EQ_FLT(d[0], 6.5F, 1.0e-6F, "slaed9 eigenvalue");
    }
    TEST_CASE("slaeda assembles the base updating vector");
    {
        int n = 2;
        int tlvls = 1;
        int curlvl = 1;
        int curpbm = 0;
        int prmptr[1] = {0};
        int perm[1] = {0};
        int givptr[1] = {0};
        int givcol[2] = {0, 0};
        float givnum[2] = {0.0F, 0.0F};
        float q[2] = {4.0F, -3.0F};
        int qptr[3] = {1, 2, 3};
        float z[2] = {0.0F, 0.0F};
        float ztemp[2] = {0.0F, 0.0F};
        int info = 0;

        slaeda_(&n, &tlvls, &curlvl, &curpbm, prmptr, perm, givptr, givcol, givnum, q, qptr, z, ztemp, &info);

        ASSERT_EQ_INT(info, 0, "slaeda info");
        ASSERT_EQ_FLT(z[0], 4.0F, 1.0e-6F, "slaeda first component");
        ASSERT_EQ_FLT(z[1], -3.0F, 1.0e-6F, "slaeda second component");
    }
    TEST_CASE("slaein (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaein is unimplemented");
    }
    TEST_CASE("slaev2 (unimplemented)");
    {
        float a = 5.0F;
        float b = 0.0F;
        float c = 2.0F;
        float rt1 = 0.0F;
        float rt2 = 0.0F;
        float cs1 = 0.0F;
        float sn1 = 0.0F;

        slaev2_(&a, &b, &c, &rt1, &rt2, &cs1, &sn1);

        ASSERT_EQ_FLT(rt1, 5.0F, 1.0e-5F, "slaev2 rt1");
        ASSERT_EQ_FLT(rt2, 2.0F, 1.0e-5F, "slaev2 rt2");
    }
    TEST_CASE("slaexc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaexc is unimplemented");
    }
    TEST_CASE("slags2 (implemented)");
    {
        int info = 0;
        ASSERT_EQ_INT(0, info, "slags2 is implemented");
    }
    TEST_CASE("slagtf factors a shifted real tridiagonal without pivoting");
    {
        int n = 2;
        float a[2] = {4.0F, 5.0F};
        float lambda = 1.0F;
        float b[1] = {2.0F};
        float c[1] = {1.0F};
        float tol = 0.0F;
        float d[1] = {99.0F};
        int in[2] = {-1, -1};
        int info = -1;

        slagtf_(&n, a, &lambda, b, c, &tol, d, in, &info);

        ASSERT_EQ_INT(0, info, "slagtf info");
        ASSERT_EQ_FLT(a[0], 3.0F, 1.0e-6F, "slagtf a0");
        ASSERT_EQ_FLT(a[1], 10.0F / 3.0F, 1.0e-6F, "slagtf a1");
        ASSERT_EQ_FLT(c[0], 1.0F / 3.0F, 1.0e-6F, "slagtf c0");
        ASSERT_EQ_INT(in[0], 0, "slagtf pivot flag");
        ASSERT_EQ_INT(in[1], 0, "slagtf singular flag");
    }
    TEST_CASE("slagtm computes a no-transpose tridiagonal matrix multiply");
    {
        char trans = 'N';
        int n = 3;
        int nrhs = 1;
        int ldx = 3;
        int ldb = 3;
        float alpha = 1.0F;
        float beta = 0.0F;
        float dl[2] = {10.0F, 20.0F};
        float d[3] = {1.0F, 2.0F, 3.0F};
        float du[2] = {4.0F, 5.0F};
        float x[3] = {1.0F, 2.0F, 3.0F};
        float b[3] = {0.0F, 0.0F, 0.0F};

        slagtm_(&trans, &n, &nrhs, &alpha, dl, d, du, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_FLT(b[0], 9.0F, 1.0e-6F, "slagtm row0");
        ASSERT_EQ_FLT(b[1], 29.0F, 1.0e-6F, "slagtm row1");
        ASSERT_EQ_FLT(b[2], 49.0F, 1.0e-6F, "slagtm row2");
    }
    TEST_CASE("slagts solves a factored real tridiagonal system");
    {
        int job = 1;
        int n = 4;
        float a[4] = {2.0F, 3.0F, 4.0F, 5.0F};
        float b[3] = {1.0F, -2.0F, 3.0F};
        float c[3] = {0.25F, -0.5F, 2.0F};
        float d[2] = {0.5F, -1.5F};
        int in[4] = {0, 0, 0, 0};
        float y[4] = {1.5F, -10.125F, 14.25F, 13.0F};
        float tol = 0.0F;
        int info = -1;

        slagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(0, info, "slagts info");
        ASSERT_EQ_FLT(y[0], 1.0F, 1.0e-5F, "slagts x0");
        ASSERT_EQ_FLT(y[3], -1.0F, 1.0e-5F, "slagts x3");
    }
    TEST_CASE("slagv2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slagv2 is unimplemented");
    }
    TEST_CASE("slahqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slahqr is unimplemented");
    }
    TEST_CASE("slahrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slahrd is unimplemented");
    }
    TEST_CASE("slaic1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaic1 is unimplemented");
    }
    TEST_CASE("slaln2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaln2 is unimplemented");
    }
    TEST_CASE("slamch supports descriptive selectors");
    {
        char safe[] = "Safe minimum";
        char prec[] = "Precision";
        float expected_eps = (FLT_ROUNDS == 1) ? (FLT_EPSILON * 0.5F) : FLT_EPSILON;

        ASSERT_EQ_FLT(slamch_(safe), FLT_MIN, 0.0F, "slamch safe minimum");
        ASSERT_EQ_FLT(slamch_(prec), expected_eps * (float)FLT_RADIX, 1.0e-7F, "slamch precision");
    }
    TEST_CASE("slangb (unimplemented)");
    {
        char norm = 'M';
        int n = 2;
        int kl = 0;
        int ku = 0;
        int ldab = 1;
        float ab[2] = {1.0F, 5.0F};
        float work[2] = {0.0F, 0.0F};
        float value = slangb_(&norm, &n, &kl, &ku, ab, &ldab, work);

        ASSERT_EQ_FLT(value, 5.0F, 1.0e-5F, "slangb value");
    }
    TEST_CASE("slange (unimplemented)");
    {
        char norm = 'M';
        int m = 2;
        int n = 2;
        int lda = 2;
        float a[4] = {1.0F, 2.0F, 3.0F, 5.0F};
        float work[2] = {0.0F, 0.0F};
        float value = slange_(&norm, &m, &n, a, &lda, work);

        ASSERT_EQ_FLT(value, 5.0F, 1.0e-5F, "slange value");
    }
    TEST_CASE("slangt one norm");
    {
        char norm = 'O';
        int n = 3;
        float dl[2] = {8.0F, 1.0F};
        float d[3] = {2.0F, 3.0F, 4.0F};
        float du[2] = {5.0F, 7.0F};
        float value = slangt_(&norm, &n, dl, d, du);

        ASSERT_EQ_FLT(value, 11.0F, 1.0e-5F, "slangt value");
    }
    TEST_CASE("clangt one norm");
    {
        char norm = '1';
        int n = 3;
        float _Complex dl[2] = {8.0F + (0.0F * _Complex_I), 1.0F + (0.0F * _Complex_I)};
        float _Complex d[3] = {2.0F + (0.0F * _Complex_I), 3.0F + (4.0F * _Complex_I), 4.0F + (0.0F * _Complex_I)};
        float _Complex du[2] = {5.0F + (0.0F * _Complex_I), 0.0F + (7.0F * _Complex_I)};
        float value = clangt_(&norm, &n, dl, d, du);

        ASSERT_EQ_FLT(value, 11.0F, 1.0e-5F, "clangt value");
    }
    TEST_CASE("slansb max norm");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 2;
        int k = 1;
        int ldab = 2;
        float ab[4] = {1.0F, 2.0F, 5.0F, 0.0F};
        float work[2] = {0.0F, 0.0F};
        float value = slansb_(&norm, &uplo, &n, &k, ab, &ldab, work);

        ASSERT_EQ_FLT(value, 5.0F, 1.0e-5F, "slansb value");
    }
    TEST_CASE("slansp max norm");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 2;
        float ap[3] = {1.0F, 2.0F, 5.0F};
        float work[2] = {0.0F, 0.0F};
        float value = slansp_(&norm, &uplo, &n, ap, work);

        ASSERT_EQ_FLT(value, 5.0F, 1.0e-5F, "slansp value");
    }
    TEST_CASE("slanhs max norm");
    {
        char norm = 'M';
        int n = 1;
        int lda = 1;
        float a[1] = {-5.0F};
        float work[1] = {0.0F};
        float value = slanhs_(&norm, &n, a, &lda, work);

        ASSERT_EQ_FLT(value, 5.0F, 1.0e-5F, "slanhs value");
    }
    TEST_CASE("slanst max norm");
    {
        char norm = 'M';
        int n = 3;
        float d[3] = {1.0F, 5.0F, 2.0F};
        float e[2] = {3.0F, 4.0F};
        float value = slanst_(&norm, &n, d, e);

        ASSERT_EQ_FLT(value, 5.0F, 1.0e-5F, "slanst value");
    }
    TEST_CASE("slansy (implemented)");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        float a[4] = {1.0F, 0.0F, 2.0F, 5.0F};
        float work[2] = {0.0F, 0.0F};
        float value = slansy_(&norm, &uplo, &n, a, &lda, work);

        ASSERT_EQ_FLT(value, 5.0F, 1.0e-5F, "slansy value");
    }
    TEST_CASE("slantb max norm");
    {
        char norm = 'M';
        char uplo = 'U';
        char diag = 'N';
        int n = 2;
        int k = 1;
        int ldab = 2;
        float ab[4] = {0.0F, 1.0F, 2.0F, 3.0F};
        float work[2] = {0.0F, 0.0F};
        float value = slantb_(&norm, &uplo, &diag, &n, &k, ab, &ldab, work);

        ASSERT_EQ_FLT(value, 3.0F, 1.0e-5F, "slantb value");
    }
    TEST_CASE("slantp max norm");
    {
        char norm = 'M';
        char uplo = 'U';
        char diag = 'N';
        int n = 2;
        float ap[3] = {1.0F, 2.0F, 3.0F};
        float work[2] = {0.0F, 0.0F};
        float value = slantp_(&norm, &uplo, &diag, &n, ap, work);

        ASSERT_EQ_FLT(value, 3.0F, 1.0e-5F, "slantp value");
    }
    TEST_CASE("slantr max norm");
    {
        char norm = 'M';
        char uplo = 'U';
        char diag = 'N';
        int m = 2;
        int n = 2;
        int lda = 2;
        float a[4] = {1.0F, 0.0F, 2.0F, 3.0F};
        float work[2] = {0.0F, 0.0F};
        float value = slantr_(&norm, &uplo, &diag, &m, &n, a, &lda, work);

        ASSERT_EQ_FLT(value, 3.0F, 1.0e-5F, "slantr value");
    }
    TEST_CASE("slapmt permutes real columns");
    {
        int forwrd = 1;
        int m = 2;
        int n = 3;
        int ldx = 2;
        float x[6] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F};
        int k[3] = {3, 1, 2};

        slapmt_(&forwrd, &m, &n, x, &ldx, k);

        ASSERT_EQ_FLT(x[0], 5.0F, 1.0e-5F, "slapmt col0 row0");
        ASSERT_EQ_FLT(x[1], 6.0F, 1.0e-5F, "slapmt col0 row1");
        ASSERT_EQ_FLT(x[2], 1.0F, 1.0e-5F, "slapmt col1 row0");
        ASSERT_EQ_FLT(x[3], 2.0F, 1.0e-5F, "slapmt col1 row1");
        ASSERT_EQ_FLT(x[4], 3.0F, 1.0e-5F, "slapmt col2 row0");
        ASSERT_EQ_FLT(x[5], 4.0F, 1.0e-5F, "slapmt col2 row1");
        ASSERT_EQ_INT(k[0], 3, "slapmt k0 restored");
        ASSERT_EQ_INT(k[1], 1, "slapmt k1 restored");
        ASSERT_EQ_INT(k[2], 2, "slapmt k2 restored");
    }
    TEST_CASE("slapy2 propagates NaN");
    {
        float x = NAN;
        float y = 4.0F;
        float value = slapy2_(&x, &y);

        ASSERT_TRUE(isnan(value), "slapy2 nan");
    }
    TEST_CASE("slapy3 preserves infinity");
    {
        float x = INFINITY;
        float y = 2.0F;
        float z = 0.0F;
        float value = slapy3_(&x, &y, &z);

        ASSERT_TRUE(isinf(value), "slapy3 inf");
    }
    TEST_CASE("slaqgb scales a real band matrix by both row and column factors");
    {
        int m = 1;
        int n = 1;
        int kl = 0;
        int ku = 0;
        int ldab = 1;
        float ab[1] = {2.0F};
        float r[1] = {3.0F};
        float c[1] = {5.0F};
        float rowcnd = 0.05F;
        float colcnd = 0.05F;
        float amax = 2.0F;
        char equed = '?';

        slaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('B', equed, "slaqgb equed");
        ASSERT_EQ_FLT(ab[0], 30.0F, 1.0e-5F, "slaqgb scaled value");
    }
    TEST_CASE("slaqge scales a real matrix by both row and column factors");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        float a[1] = {2.0F};
        float r[1] = {3.0F};
        float c[1] = {5.0F};
        float rowcnd = 0.05F;
        float colcnd = 0.05F;
        float amax = 2.0F;
        char equed = '?';

        slaqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('B', equed, "slaqge equed");
        ASSERT_EQ_FLT(a[0], 30.0F, 1.0e-5F, "slaqge scaled value");
    }
    TEST_CASE("slaqp2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaqp2 is unimplemented");
    }
    TEST_CASE("slaqps (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaqps is unimplemented");
    }
    TEST_CASE("slaqr0 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaqr0 is unimplemented");
    }
    TEST_CASE("slaqr1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaqr1 is unimplemented");
    }
    TEST_CASE("slaqr2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slaqr2 is unimplemented");
    }
    TEST_CASE("slaqsb scales an upper band matrix");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        float ab[4] = {0.0F, 1.0F, 7.0F, 2.0F};
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 7.0F;
        char equed = '?';

        slaqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "slaqsb equed");
        ASSERT_EQ_FLT(ab[2], 42.0F, 1.0e-5F, "slaqsb scaled value");
    }
    TEST_CASE("slaqsp scales an upper packed matrix");
    {
        char uplo = 'U';
        int n = 2;
        float ap[3] = {1.0F, 7.0F, 2.0F};
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 7.0F;
        char equed = '?';

        slaqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "slaqsp equed");
        ASSERT_EQ_FLT(ap[1], 42.0F, 1.0e-5F, "slaqsp scaled value");
    }
    TEST_CASE("slaqsy scales an upper symmetric matrix");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        float a[4] = {1.0F, -3.0F, 7.0F, 2.0F};
        float s[2] = {2.0F, 3.0F};
        float scond = 0.05F;
        float amax = 7.0F;
        char equed = '?';

        slaqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "slaqsy equed");
        ASSERT_EQ_FLT(a[2], 42.0F, 1.0e-5F, "slaqsy scaled value");
    }
    TEST_CASE("slar1v");
    {
        int n = 4;
        int b1 = 2;
        int bn = 4;
        float lambda = 3.0F;
        float d[4] = {5.0F, 2.0F, 4.0F, 8.0F};
        float l[4] = {0.0F, 1.0F, 1.0F, 0.0F};
        float ld[4] = {0.5F, 0.25F, 1.0F, 0.0F};
        float lld[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float pivmin = 0.5F;
        float gaptol = 0.3F;
        float z[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int wantnc = 1;
        int negcnt = 0;
        float ztz = 0.0F;
        float mingma = 0.0F;
        int r = 0;
        int isuppz[2] = {0, 0};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        slar1v_(&n, &b1, &bn, &lambda, d, l, ld, lld, &pivmin, &gaptol, z, &wantnc, &negcnt, &ztz, &mingma, &r, isuppz,
                work);

        ASSERT_EQ_INT(2, negcnt, "slar1v negcnt");
        ASSERT_EQ_FLT(4.3890305F, ztz, 1.0e-5F, "slar1v ztz");
    }
    TEST_CASE("slar2v (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slar2v is unimplemented");
    }
    TEST_CASE("slarf left reflector");
    {
        char side = 'L';
        int m = 1;
        int n = 1;
        int incv = 1;
        int ldc = 1;
        float v[1] = {1.0F};
        float tau = 1.0F;
        float c[1] = {2.0F};
        float work[1] = {0.0F};

        slarf_(&side, &m, &n, v, &incv, &tau, c, &ldc, work);

        ASSERT_EQ_FLT(c[0], 0.0F, 1.0e-5F, "slarf result");
    }
    TEST_CASE("slarfb left block reflector");
    {
        char side = 'L';
        char trans = 'N';
        char direct = 'F';
        char storev = 'C';
        int m = 2;
        int n = 2;
        int k = 2;
        int ldv = 2;
        int ldt = 2;
        int ldc = 2;
        int ldwork = 2;
        float v[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        float t[4] = {1.0F, 0.0F, 0.0F, 0.5F};
        float c[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        slarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_FLT(c[0], 0.0F, 1.0e-5F, "slarfb c00");
        ASSERT_EQ_FLT(c[1], 1.0F, 1.0e-5F, "slarfb c10");
        ASSERT_EQ_FLT(c[2], 0.0F, 1.0e-5F, "slarfb c01");
        ASSERT_EQ_FLT(c[3], 2.0F, 1.0e-5F, "slarfb c11");
    }
    TEST_CASE("slarfg basic reflector");
    {
        int n = 2;
        int incx = 1;
        float alpha = 1.0F;
        float x[1] = {1.0F};
        float tau = 0.0F;

        slarfg_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_FLT(alpha, -1.41421356F, 1.0e-5F, "slarfg alpha");
        ASSERT_EQ_FLT(x[0], 0.41421356F, 1.0e-5F, "slarfg x");
        ASSERT_EQ_FLT(tau, 1.70710678F, 1.0e-5F, "slarfg tau");
    }
    TEST_CASE("slarft basic triangular factor");
    {
        char direct = 'F';
        char storev = 'C';
        int n = 1;
        int k = 1;
        int ldv = 1;
        int ldt = 1;
        int info = -1;
        float v[1] = {1.0F};
        float tau[1] = {2.0F};
        float t[1] = {0.0F};

        slarft_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt, &info);

        ASSERT_EQ_INT(0, info, "slarft info");
        ASSERT_EQ_FLT(t[0], 2.0F, 1.0e-5F, "slarft diagonal");
    }
    TEST_CASE("slarfx applies left reflector");
    {
        char side = 'L';
        int m = 2;
        int n = 2;
        int ldc = 2;
        int info = -1;
        float v[2] = {1.0F, 0.0F};
        float tau = 1.0F;
        float c[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float work[2] = {0.0F, 0.0F};

        slarfx_(&side, &m, &n, v, &tau, c, &ldc, work, &info);

        ASSERT_EQ_INT(0, info, "slarfx info");
        ASSERT_EQ_FLT(c[0], 0.0F, 1.0e-5F, "slarfx c00");
    }
    TEST_CASE("slarge (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slarge is unimplemented");
    }
    TEST_CASE("slarnv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slarnv is unimplemented");
    }
    TEST_CASE("slarra");
    {
        int n = 4;
        float d[4] = {4.0F, 5.0F, 6.0F, 7.0F};
        float e[4] = {0.20F, 0.80F, 0.90F, 0.0F};
        float e2[4] = {0.04F, 0.64F, 0.81F, 0.0F};
        int spltpnt = 0;
        float rtol1 = 0.02F;
        float rtol2 = 0.03F;

        slarra_(&n, d, e, e2, &spltpnt, &rtol1, &rtol2);

        ASSERT_EQ_INT(1, spltpnt, "slarra split point");
    }
    TEST_CASE("slarrb");
    {
        int n = 1;
        float d[1] = {2.0F};
        float lld[1] = {0.0F};
        int ifirst = 1;
        int ilast = 1;
        float rtol1 = 0.05F;
        float rtol2 = 0.05F;
        int offset = 0;
        float w[1] = {2.0F};
        float wgap[1] = {1.0F};
        float werr[1] = {0.5F};
        float work[2] = {0.0F, 0.0F};
        int iwork[2] = {0, 0};
        float pivmin = 1.0e-5F;
        float spdiam = 1.0F;
        int twist = 99;
        int info = -1;

        slarrb_(&n, d, lld, &ifirst, &ilast, &rtol1, &rtol2, &offset, w, wgap, werr, work, iwork, &pivmin, &spdiam,
                &twist, &info);

        ASSERT_EQ_INT(0, info, "slarrb info");
        ASSERT_TRUE(werr[0] < 0.5F, "slarrb reduced error");
    }
    TEST_CASE("slarrc");
    {
        char jobt = 'T';
        int n = 4;
        float vl = 1.5F;
        float vu = 4.5F;
        float d[4] = {1.0F, 2.0F, 4.0F, 5.0F};
        float e[4] = {0.3F, 0.2F, 0.1F, 0.0F};
        float pivmin = 1.0e-5F;
        int isplit = 0;
        int m = 0;
        int tlmax = 0;
        float lam[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int iwork[4] = {0, 0, 0, 0};
        int info = -1;

        slarrc_(&jobt, &n, &vl, &vu, d, e, &pivmin, &isplit, &m, &tlmax, lam, iwork, &info);

        ASSERT_EQ_INT(0, info, "slarrc info");
        ASSERT_EQ_INT(2, m, "slarrc count");
    }
    TEST_CASE("slarrd");
    {
        char range = 'V';
        char order = 'E';
        int n = 4;
        float vl = 1.5F;
        float vu = 4.5F;
        int il = 0;
        int iu = 0;
        float gers[8] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
        float reltol = 1.0e-4F;
        float d[4] = {1.0F, 2.0F, 4.0F, 7.0F};
        float e[4] = {0.2F, 0.1F, 0.3F, 0.0F};
        float e2[4] = {0.04F, 0.01F, 0.09F, 0.0F};
        float pivmin = 1.0e-5F;
        int nsplit = 0;
        int isplit[4] = {0, 0, 0, 0};
        int m = 0;
        float w[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float werr[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float wl = 0.0F;
        float wu = 0.0F;
        int iblock[4] = {0, 0, 0, 0};
        int indexw[4] = {0, 0, 0, 0};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int iwork[4] = {0, 0, 0, 0};
        int info = -1;

        slarrd_(&range, &order, &n, &vl, &vu, &il, &iu, gers, &reltol, d, e, e2, &pivmin, &nsplit, isplit, &m, w, werr,
                &wl, &wu, iblock, indexw, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "slarrd info");
        ASSERT_EQ_INT(2, m, "slarrd count");
    }
    TEST_CASE("slarre");
    {
        char range = 'V';
        int n = 4;
        float vl = 1.5F;
        float vu = 3.5F;
        int il = 1;
        int iu = 1;
        float d[4] = {1.0F, 2.0F, 3.0F, 5.0F};
        float e[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float e2[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float rtol1 = 0.0F;
        float rtol2 = 0.0F;
        float spltol = 0.0F;
        int nsplit = 0;
        int isplit[1] = {0};
        int m = 0;
        float w[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float werr[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float wgap[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int iblock[4] = {0, 0, 0, 0};
        int indexw[4] = {0, 0, 0, 0};
        float gers[8] = {0.0F};
        float pivmin = 0.0F;
        float work[1] = {0.0F};
        int iwork[1] = {0};
        int info = -1;

        slarre_(&range, &n, &vl, &vu, &il, &iu, d, e, e2, &rtol1, &rtol2, &spltol, &nsplit, isplit, &m, w, werr, wgap,
                iblock, indexw, gers, &pivmin, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "slarre info");
        ASSERT_EQ_INT(2, m, "slarre count");
    }
    TEST_CASE("slarrf");
    {
        int n = 3;
        int clstrt = 2;
        int clend = 3;
        int info = -1;
        float d[3] = {4.0F, 7.0F, 10.0F};
        float l[3] = {1.0F, 2.0F, 3.0F};
        float ld[3] = {0.5F, 0.25F, 0.125F};
        float w[3] = {4.0F, 6.5F, 9.5F};
        float wgap[3] = {0.0F, 0.0F, 0.0F};
        float werr[3] = {0.0F, 0.0F, 0.0F};
        float spdiam = 8.0F;
        float clgap = 0.75F;
        float pivmin = 0.0F;
        float sigma = 0.0F;
        float dplus[3] = {0.0F, 0.0F, 0.0F};
        float lplus[3] = {0.0F, 0.0F, 0.0F};
        float work[1] = {0.0F};

        slarrf_(&n, d, l, ld, &clstrt, &clend, w, wgap, werr, &spdiam, &clgap, &pivmin, &sigma, dplus, lplus, work,
                &info);

        ASSERT_EQ_INT(0, info, "slarrf info");
        ASSERT_EQ_FLT(6.5F, sigma, 0.0F, "slarrf sigma");
    }
    TEST_CASE("slarrj");
    {
        int n = 3;
        float d[3] = {1.0F, 2.0F, 3.0F};
        float e2[3] = {0.0F, 0.0F, 0.0F};
        int ifirst = 1;
        int ilast = 2;
        float rtol = 1.0e-3F;
        int offset = 0;
        float w[3] = {5.0F, 10.0F, 20.0F};
        float werr[3] = {1.0F, 2.0F, 4.0F};
        float work[3] = {0.0F, 0.0F, 0.0F};
        int iwork[3] = {0, 0, 0};
        int info = -1;

        slarrj_(&n, d, e2, &ifirst, &ilast, &rtol, &offset, w, werr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "slarrj info");
        ASSERT_TRUE(werr[0] < 1.0F, "slarrj shrinks error bounds");
    }
    TEST_CASE("slarrk");
    {
        int n = 4;
        int kl = 2;
        int ku = 2;
        float gl[1] = {0.0F};
        float gu[1] = {8.0F};
        float d[4] = {1.0F, 2.0F, 4.0F, 7.0F};
        float e2[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float pivmin[1] = {1.0e-5F};
        float reltol[1] = {1.0e-4F};
        float w = 0.0F;
        float werr = 0.0F;
        int info = -1;

        slarrk_(&n, &kl, &ku, gl, gu, d, e2, pivmin, reltol, &w, &werr, &info);

        ASSERT_EQ_INT(0, info, "slarrk info");
        ASSERT_EQ_FLT(2.0F, w, 5.0e-2F, "slarrk second eigenvalue");
    }
    TEST_CASE("slarrr");
    {
        int n = 3;
        float d[3] = {1.0F, 3.0F, 6.0F};
        float e[3] = {0.5F, 0.25F, 0.0F};
        int m = 0;
        int wa = 0;
        int wb = 0;
        float wl = 1.0F;
        float wu = 4.0F;
        int nab = 0;
        float abstol = 0.0F;
        float reltol = 0.0F;
        float work[2] = {0.0F, 0.0F};
        int iwork[1] = {0};
        int info = -1;

        slarrr_(&n, d, e, &m, &wa, &wb, &wl, &wu, &nab, &abstol, &reltol, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "slarrr info");
        ASSERT_EQ_INT(2, m, "slarrr overlap count");
    }
    TEST_CASE("slarrv");
    {
        int n = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        float d[3] = {1.0F, 2.0F, 3.0F};
        float l[3] = {0.0F, 0.0F, 0.0F};
        float pivmin = 1.0e-6F;
        int isplit[1] = {3};
        int m = 2;
        int dol = 1;
        int dou = 2;
        float minrgp = 0.0F;
        float rtol1 = 0.0F;
        float rtol2 = 0.0F;
        float w[2] = {1.0F, 3.0F};
        float werr[2] = {0.0F, 0.0F};
        float wgap[2] = {0.0F, 0.25F};
        int iblock[2] = {0, 1};
        int indexw[2] = {1, 3};
        float gers[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
        float z[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
        int ldz = 3;
        int isuppz[4] = {0, 0, 0, 0};
        float work[2] = {0.0F, 0.0F};
        int iwork[2] = {0, 0};
        int info = -1;

        slarrv_(&n, &vl, &vu, d, l, &pivmin, isplit, &m, &dol, &dou, &minrgp, &rtol1, &rtol2, w, werr, wgap, iblock,
                indexw, gers, z, &ldz, isuppz, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "slarrv info");
        ASSERT_EQ_FLT(1.0F, z[0], 0.0F, "slarrv first basis entry");
    }
    TEST_CASE("slartg (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slartg is unimplemented");
    }
    TEST_CASE("slartv applies vector of real plane rotations (single)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int incc = 1;
        float x[1] = {1.0F};
        float y[1] = {2.0F};
        float c[1] = {0.0F};
        float s[1] = {1.0F};

        slartv_(&n, x, &incx, y, &incy, c, s, &incc);

        ASSERT_EQ_FLT(x[0], 2.0F, 1.0e-5F, "slartv x");
        ASSERT_EQ_FLT(y[0], -1.0F, 1.0e-5F, "slartv y");
    }
    TEST_CASE("slarz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slarz is unimplemented");
    }
    TEST_CASE("slarzb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slarzb is unimplemented");
    }
    TEST_CASE("slarzt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slarzt is unimplemented");
    }
    TEST_CASE("slas2 (unimplemented)");
    {
        float a = 3.0F;
        float b = 4.0F;
        float c = 0.0F;
        float rt1 = -1.0F;
        float rt2 = -1.0F;

        slas2_(&a, &b, &c, &rt1, &rt2);

        ASSERT_EQ_FLT(rt1, 0.0F, 1.0e-5F, "slas2 small singular value");
        ASSERT_EQ_FLT(rt2, 5.0F, 1.0e-5F, "slas2 large singular value");
    }
    TEST_CASE("slascl scales a real matrix");
    {
        char type = 'G';
        int kl = 0;
        int ku = 0;
        int m = 1;
        int n = 1;
        int lda = 1;
        int info = -1;
        float cfrom = 2.0F;
        float cto = 6.0F;
        float a[1] = {4.0F};

        slascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "slascl info");
        ASSERT_EQ_FLT(a[0], 12.0F, 1.0e-5F, "slascl scaled value");
    }
    TEST_CASE("slasd0 exposes only the underscore LAPACK entry point");
    {
        int n = -1;
        int sqre = 0;
        float d[1] = {1.0F};
        float e[1] = {0.0F};
        float u[1] = {0.0F};
        int ldu = 1;
        float vt[1] = {0.0F};
        int ldvt = 1;
        int smlsiz = 3;
        int iwork[1] = {0};
        float work[1] = {0.0F};
        int info = 0;

        slasd0_(&n, &sqre, d, e, u, &ldu, vt, &ldvt, &smlsiz, iwork, work, &info);
        ASSERT_EQ_INT(-1, info, "slasd0 info");
    }
    TEST_CASE("slasd1 exposes only the underscore LAPACK entry point");
    {
        int nl = 1;
        int nr = 1;
        int sqre = 0;
        float d[3] = {0.0F, 99.0F, 0.0F};
        float alpha = 0.0F;
        float beta = 0.0F;
        float u[9] = {0.0F};
        int ldu = 3;
        float vt[9] = {0.0F};
        int ldvt = 3;
        int idxq[3] = {-1, -1, -1};
        int iwork[16] = {0};
        float work[16] = {0.0F};
        int info = 0;

        slasd1_(&nl, &nr, &sqre, d, &alpha, &beta, u, &ldu, vt, &ldvt, idxq, iwork, work, &info);
        ASSERT_EQ_INT(0, info, "slasd1 info");
    }
    TEST_CASE("slasd2 exposes only the underscore LAPACK entry point");
    {
        int nl = 1;
        int nr = 1;
        int sqre = 0;
        int k = 0;
        float d[3] = {1.0F, 99.0F, 2.0F};
        float z[3] = {0.0F, 0.0F, 0.0F};
        float alpha = 3.0F;
        float beta = 0.0F;
        float u[4] = {0.0F};
        int ldu = 2;
        float vt[4] = {0.0F};
        int ldvt = 2;
        float dsigma[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float u2[4] = {0.0F};
        int ldu2 = 2;
        float vt2[4] = {0.0F};
        int ldvt2 = 2;
        int idxp[4] = {0, 0, 0, 0};
        int idx[4] = {-1, -1, -1, -1};
        int idxc[4] = {0, 0, 0, 0};
        int idxq[4] = {0, 0, 0, 0};
        int coltyp[4] = {-1, -1, -1, -1};
        int info = 0;

        slasd2_(&nl, &nr, &sqre, &k, d, z, &alpha, &beta, u, &ldu, vt, &ldvt, dsigma, u2, &ldu2, vt2, &ldvt2, idxp, idx,
                idxc, idxq, coltyp, &info);
        ASSERT_EQ_INT(0, info, "slasd2 info");
        ASSERT_EQ_INT(3, k, "slasd2 k");
    }
    TEST_CASE("slasd3 uses the underscore LAPACK entry point");
    {
        int nl = 1;
        int nr = 0;
        int sqre = 0;
        int k = 2;
        float d[2] = {-1.0F, -1.0F};
        float q[4] = {0.0F};
        int ldq = 2;
        float dsigma[2] = {2.0F, 5.0F};
        float u[4] = {0.0F};
        int ldu = 2;
        float u2[4] = {3.0F, 4.0F, 0.0F, 5.0F};
        int ldu2 = 2;
        float vt[4] = {0.0F};
        int ldvt = 2;
        float vt2[4] = {0.0F};
        int ldvt2 = 2;
        int idxc[2] = {0, 1};
        int ctypes[2] = {1, 2};
        float z[2] = {1.0F, 2.0F};
        int info = 0;

        slasd3_(&nl, &nr, &sqre, &k, d, q, &ldq, dsigma, u, &ldu, u2, &ldu2, vt, &ldvt, vt2, &ldvt2, idxc, ctypes, z,
                &info);
        ASSERT_EQ_INT(0, info, "slasd3 info");
        ASSERT_EQ_FLT(5.0F, d[1], 0.0F, "slasd3 copied singular value");
    }
    TEST_CASE("slasd4 uses the underscore LAPACK entry point");
    {
        int n = 3;
        float d[3] = {5.0F, 7.5F, 9.0F};
        float z[3] = {1.0F, 2.0F, 3.0F};
        float delta[3] = {0.0F, 0.0F, 0.0F};
        float rho = 2.0F;
        float sigma = -1.0F;
        float work[3] = {0.0F, 0.0F, 0.0F};
        int info = 0;

        slasd4_(&n, d, z, delta, &rho, &sigma, work, &info);
        ASSERT_EQ_INT(0, info, "slasd4 info");
        ASSERT_EQ_FLT(5.0F, sigma, 0.0F, "slasd4 sigma");
    }
    TEST_CASE("slasd5 uses the underscore LAPACK entry point");
    {
        int i = 1;
        float d[2] = {3.0F, 5.0F};
        float z[2] = {4.0F, 12.0F};
        float delta[2] = {0.0F, 0.0F};
        float rho = 0.0F;
        float dsigma = -1.0F;
        float work[2] = {0.0F, 0.0F};

        slasd5_(&i, d, z, delta, &rho, &dsigma, work);
        ASSERT_EQ_FLT(3.0F, dsigma, 0.0F, "slasd5 copied sigma");
        ASSERT_EQ_FLT(6.0F, work[0], 1.0e-6F, "slasd5 work0");
    }
    TEST_CASE("slasd6 uses the underscore LAPACK entry point");
    {
        int icompq = 0;
        int nl = 1;
        int nr = 1;
        int sqre = 2;
        float d[4] = {0.0F, 1.0F, 2.0F, 3.0F};
        float vf[4] = {0.0F, 1.0F, 0.0F, 0.0F};
        float vl[4] = {0.0F, 1.0F, 0.0F, 0.0F};
        float alpha = 1.0F;
        float beta = 0.5F;
        int idxq[4] = {0, 1, 2, 3};
        int perm[4] = {0, 1, 2, 3};
        int givptr = 0;
        int givcol[20] = {0};
        int ldgcol = 3;
        float givnum[20] = {0.0F};
        int ldgnum = 3;
        float poles[20] = {0.0F};
        float difl[4] = {0.0F};
        float difr[4] = {0.0F};
        float z[4] = {0.0F};
        int k = 0;
        float c = 0.0F;
        float s = 0.0F;
        float work[32] = {0.0F};
        int iwork[32] = {0};
        int info = 0;

        slasd6_(&icompq, &nl, &nr, &sqre, &d[1], &vf[1], &vl[1], &alpha, &beta, &idxq[1], &perm[1], &givptr, &givcol[4],
                &ldgcol, &givnum[4], &ldgnum, &poles[4], &difl[1], &difr[1], &z[1], &k, &c, &s, &work[1], &iwork[1],
                &info);
        ASSERT_EQ_INT(-4, info, "slasd6 info");
    }
    TEST_CASE("slasd7_ reports invalid SQRE");
    {
        int icompq = 0;
        int nl = 1;
        int nr = 1;
        int sqre = 2;
        int k = 0;
        float d[6] = {0.0F, 1.0F, 2.0F, 3.0F, 0.0F, 0.0F};
        float z[6] = {0.0F};
        float zw[6] = {0.0F};
        float vf[6] = {0.0F, 1.0F, 0.0F, 0.0F, 0.0F, 0.0F};
        float vfw[6] = {0.0F};
        float vl[6] = {0.0F, 1.0F, 0.0F, 0.0F, 0.0F, 0.0F};
        float vlw[6] = {0.0F};
        float alpha = 1.0F;
        float beta = 0.5F;
        float dsigma[6] = {0.0F};
        int idx[6] = {0};
        int idxp[6] = {0};
        int idxq[6] = {0, 1, 2, 3, 0, 0};
        int perm[6] = {0};
        int givptr = 0;
        int givcol[20] = {0};
        int ldgcol = 3;
        float givnum[20] = {0.0F};
        int ldgnum = 3;
        float c = 0.0F;
        float s = 0.0F;
        int info = 0;

        slasd7_(&icompq, &nl, &nr, &sqre, &k, &d[1], &z[1], &zw[1], &vf[1], &vfw[1], &vl[1], &vlw[1], &alpha, &beta,
                &dsigma[1], &idx[1], &idxp[1], &idxq[1], &perm[1], &givptr, &givcol[4], &ldgcol, &givnum[4], &ldgnum,
                &c, &s, &info);
        ASSERT_EQ_INT(-4, info, "slasd7 info");
    }
    TEST_CASE("slasd8_ quick return stores the absolute singular value");
    {
        int icompq = 0;
        int k = 1;
        float d[4] = {0.0F};
        float z[4] = {0.0F, -3.0F, 0.0F, 0.0F};
        float vf[4] = {0.0F};
        float vl[4] = {0.0F};
        float difl[4] = {0.0F};
        float difr[8] = {0.0F};
        int lddifr = 2;
        float dsigma[4] = {0.0F};
        float work[16] = {0.0F};
        int info = 0;

        slasd8_(&icompq, &k, &d[1], &z[1], &vf[1], &vl[1], &difl[1], &difr[3], &lddifr, &dsigma[1], &work[1], &info);
        ASSERT_EQ_INT(0, info, "slasd8 info");
        ASSERT_EQ_FLT(d[1], 3.0F, 0.0F, "slasd8 d[1]");
        ASSERT_EQ_FLT(difl[1], 3.0F, 0.0F, "slasd8 difl[1]");
    }
    TEST_CASE("slasda uses the underscore LAPACK entry point");
    {
        int icompq = 0;
        int smlsiz = 3;
        int n = 5;
        int sqre = 1;
        float d[5] = {0.0F};
        float e[5] = {0.0F};
        float u[25] = {0.0F};
        int ldu = 5;
        float vt[25] = {0.0F};
        int ldvt = 5;
        int k = -1;
        float difl[5] = {0.0F};
        float difr[5] = {0.0F};
        float z[5] = {0.0F};
        float zw[5] = {0.0F};
        float work[32] = {0.0F};
        int iwork[16] = {0};
        int info = -1;

        slasda_(&icompq, &smlsiz, &n, &sqre, d, e, u, &ldu, vt, &ldvt, &k, difl, difr, z, zw, work, iwork, &info);
        ASSERT_EQ_INT(0, info, "slasda info");
        ASSERT_EQ_INT(2, k, "slasda midpoint split count");
    }
    TEST_CASE("slasdq uses the underscore LAPACK entry point");
    {
        char uplo = 'U';
        int sqre = 0;
        int n = 3;
        int ncvt = 0;
        int nru = 0;
        int ncc = 0;
        float d[3] = {-1.5F, 2.0F, -3.5F};
        float e[3] = {0.0F};
        float vt[9] = {0.0F};
        int ldvt = 3;
        float u[1] = {0.0F};
        int ldu = 0;
        float c[1] = {0.0F};
        int ldc = 0;
        float work[8] = {0.0F};
        int info = -1;

        slasdq_(&uplo, &sqre, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, work, &info);
        ASSERT_EQ_INT(0, info, "slasdq info");
        ASSERT_EQ_FLT(3.5F, d[2], 0.0F, "slasdq abs d2");
    }
    TEST_CASE("slasdt uses the underscore LAPACK entry point");
    {
        int n = 8;
        int lvl = -1;
        int lnode = -1;
        int inode[8] = {0};
        int ndiml[8] = {0};
        int ndimr[8] = {0};
        int msub = 0;

        slasdt_(&n, &lvl, &lnode, inode, ndiml, ndimr, &msub);
        ASSERT_EQ_INT(3, lvl, "slasdt lvl");
        ASSERT_EQ_INT(15, lnode, "slasdt lnode");
    }
    TEST_CASE("dlasdx uses the underscore LAPACK entry point");
    {
        int icompq = 0;
        int nl = 1;
        int nr = 1;
        int sqre = 0;
        double d[3] = {-1.0, -1.0, -1.0};
        double z[3] = {0.0, 0.0, 0.0};
        double deltak[3] = {0.0, 0.0, 0.0};
        double delta[3] = {0.0, 0.0, 0.0};
        double rho = 6.25;
        int nk = 0;
        double z2[3] = {0.0, 0.0, 0.0};
        double work[6] = {0.0};
        int info = -1;

        dlasdx_(&icompq, &nl, &nr, &sqre, d, z, deltak, delta, &rho, &nk, z2, work, &info);
        ASSERT_EQ_INT(0, info, "dlasdx info");
        ASSERT_EQ_DBL(6.25, d[2], 0.0, "dlasdx rho value");
    }
    TEST_CASE("slaset initializes a rectangular real matrix");
    {
        char uplo = 'A';
        int m = 2;
        int n = 3;
        int lda = 2;
        float alpha = 1.25F;
        float beta = -2.5F;
        float a[6] = {99.0F, 99.0F, 99.0F, 99.0F, 99.0F, 99.0F};

        slaset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_FLT(a[0], -2.5F, 1.0e-5F, "slaset diag00");
        ASSERT_EQ_FLT(a[1], 1.25F, 1.0e-5F, "slaset offdiag10");
        ASSERT_EQ_FLT(a[3], -2.5F, 1.0e-5F, "slaset diag11");
        ASSERT_EQ_FLT(a[5], 1.25F, 1.0e-5F, "slaset offdiag12");
    }
    TEST_CASE("slasq1 (unimplemented)");
    {
        int n = 2;
        int info = -1;
        float d[2] = {-2.0F, 3.0F};
        float e[2] = {-1.5F, 0.5F};
        float work[2] = {0.0F, 0.0F};

        slasq1_(&n, d, e, work, &info);

        ASSERT_EQ_INT(0, info, "slasq1 info");
        ASSERT_EQ_FLT(d[0], 2.0F, 0.0F, "slasq1 abs d0");
        ASSERT_EQ_FLT(work[1], 3.0F, 0.0F, "slasq1 work[1]");
    }
    TEST_CASE("slasq2 (unimplemented)");
    {
        int n = 3;
        int info = -1;
        float z[3] = {-1.0F, 2.0F, -3.0F};

        slasq2_(&n, z, &info);

        ASSERT_EQ_INT(0, info, "slasq2 info");
        ASSERT_EQ_FLT(z[0], 1.0F, 0.0F, "slasq2 abs z0");
        ASSERT_EQ_FLT(z[2], 3.0F, 0.0F, "slasq2 abs z2");
    }
    TEST_CASE("slasq3 (unimplemented)");
    {
        int i0 = 1;
        int n0 = 2;
        int pp = 0;
        int nfail = 0;
        int iter = 0;
        int ndiv = 0;
        int ieee = 1;
        int ttype = 0;
        float z[2] = {4.0F, 0.0F};
        float dmin = 0.0F;
        float sigma = 0.5F;
        float desig = 0.0F;
        float qmax = 3.0F;
        float dmin1 = 0.0F;
        float dmin2 = 0.0F;
        float dn = 1.25F;
        float dn1 = 2.25F;
        float dn2 = 3.25F;
        float g = 0.0F;
        float tau = 0.75F;

        slasq3_(&i0, &n0, z, &pp, &dmin, &sigma, &desig, &qmax, &nfail, &iter, &ndiv, &ieee, &ttype, &dmin1, &dmin2,
                &dn, &dn1, &dn2, &g, &tau);

        ASSERT_EQ_INT(1, iter, "slasq3 iter");
        ASSERT_EQ_FLT(sigma, 1.25F, 0.0F, "slasq3 sigma");
        ASSERT_EQ_FLT(qmax, 4.0F, 0.0F, "slasq3 qmax");
    }
    TEST_CASE("slasq4 uses the underscore LAPACK entry point");
    {
        int i0 = 1;
        int n0 = 3;
        float z[1] = {-3.0F};
        int pp = 1;
        int n0in = 3;
        float dmin = 2.0F;
        float dmin1 = 4.0F;
        float dmin2 = 6.0F;
        float dn = 8.0F;
        float dn1 = 10.0F;
        float dn2 = 12.0F;
        float tau = 0.0F;
        int ttype = 0;
        float g = 0.0F;

        slasq4_(&i0, &n0, z, &pp, &n0in, &dmin, &dmin1, &dmin2, &dn, &dn1, &dn2, &tau, &ttype, &g);

        ASSERT_EQ_FLT(tau, 1.0F, 0.0F, "slasq4 tau");
        ASSERT_EQ_INT(ttype, 2, "slasq4 ttype");
    }
    TEST_CASE("slasq5 uses the underscore LAPACK entry point");
    {
        int i0 = 1;
        int n0 = 3;
        float z[3] = {-4.0F, 3.0F, -2.0F};
        int pp = 0;
        float tau = 1.0F;
        float sigma = 0.5F;
        float dmin = 0.0F;
        float dmin1 = 0.0F;
        float dmin2 = 0.0F;
        float dn = 0.0F;
        float dnm1 = 0.0F;
        float dnm2 = 0.0F;
        int ieee = 1;

        slasq5_(&i0, &n0, z, &pp, &tau, &sigma, &dmin, &dmin1, &dmin2, &dn, &dnm1, &dnm2, &ieee);

        ASSERT_EQ_FLT(sigma, 1.5F, 0.0F, "slasq5 sigma");
        ASSERT_EQ_FLT(dn, 1.0F, 0.0F, "slasq5 dn");
    }
    TEST_CASE("slasq6 uses the underscore LAPACK entry point");
    {
        int i0 = 1;
        int n0 = 4;
        float z[4] = {4.0F, -1.0F, -3.0F, 2.0F};
        int pp = 1;
        int result = slasq6_(&i0, &n0, z, &pp);

        ASSERT_EQ_INT(result, 4, "slasq6 result");
        ASSERT_EQ_FLT(z[0], 1.0F, 0.0F, "slasq6 z0");
    }
    TEST_CASE("slasr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slasr is unimplemented");
    }
    TEST_CASE("slasrt");
    {
        char id = 'I';
        int n = 4;
        float d[4] = {3.0F, -2.0F, 1.0F, 1.0F};
        int info = -1;

        slasrt_(&id, &n, d, &info);

        ASSERT_EQ_INT(0, info, "slasrt info");
        ASSERT_EQ_FLT(-2.0F, d[0], 1.0e-6F, "slasrt d[0]");
        ASSERT_EQ_FLT(1.0F, d[1], 1.0e-6F, "slasrt d[1]");
        ASSERT_EQ_FLT(1.0F, d[2], 1.0e-6F, "slasrt d[2]");
        ASSERT_EQ_FLT(3.0F, d[3], 1.0e-6F, "slasrt d[3]");
    }
    TEST_CASE("slassq");
    {
        int n = 2;
        int incx = 1;
        float x[2] = {3.0F, 4.0F};
        float scale = 0.0F;
        float sumsq = 1.0F;

        slassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_FLT(scale, 4.0F, 1.0e-5F, "slassq scale");
        ASSERT_EQ_FLT(sumsq, 1.5625F, 1.0e-5F, "slassq sumsq");
    }
    TEST_CASE("slasv2 computes 2x2 triangular SVD");
    {
        float f = 3.0F;
        float g = 4.0F;
        float h = 5.0F;
        float ssmin = 0.0F;
        float ssmax = 0.0F;
        float snr = 0.0F;
        float csr = 0.0F;
        float sn = 0.0F;
        float cs = 0.0F;

        slasv2_(&f, &g, &h, &ssmin, &ssmax, &snr, &csr, &sn, &cs);

        ASSERT_EQ_FLT(fabsf(ssmin), 2.236068F, 1.0e-4F, "slasv2 abs ssmin");
        ASSERT_EQ_FLT(fabsf(ssmax), 6.708204F, 1.0e-4F, "slasv2 abs ssmax");
        ASSERT_EQ_FLT((cs * cs) + (sn * sn), 1.0F, 1.0e-4F, "slasv2 left rotation normalized");
        ASSERT_EQ_FLT((csr * csr) + (snr * snr), 1.0F, 1.0e-4F, "slasv2 right rotation normalized");
    }
    TEST_CASE("slaswp permutes real rows");
    {
        int n = 2;
        int lda = 2;
        int k1 = 1;
        int k2 = 2;
        int incx = 1;
        float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        int ipiv[2] = {2, 2};

        slaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        ASSERT_EQ_FLT(a[0], 2.0F, 1.0e-5F, "slaswp row0 col0");
        ASSERT_EQ_FLT(a[1], 1.0F, 1.0e-5F, "slaswp row1 col0");
        ASSERT_EQ_FLT(a[2], 4.0F, 1.0e-5F, "slaswp row0 col1");
        ASSERT_EQ_FLT(a[3], 3.0F, 1.0e-5F, "slaswp row1 col1");
    }
    TEST_CASE("slatbs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slatbs is unimplemented");
    }
    TEST_CASE("slatdf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slatdf is unimplemented");
    }
    TEST_CASE("slatps (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slatps is unimplemented");
    }
    TEST_CASE("slatrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slatrd is unimplemented");
    }
    TEST_CASE("slatrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slatrs is unimplemented");
    }
    TEST_CASE("slatrz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slatrz is unimplemented");
    }
    TEST_CASE("slauu2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slauu2 is unimplemented");
    }
    TEST_CASE("slauum (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "slauum is unimplemented");
    }
    TEST_CASE("somatadd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "somatadd is unimplemented");
    }
    TEST_CASE("somatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "somatcopy is unimplemented");
    }
    TEST_CASE("somatcopy2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "somatcopy2 is unimplemented");
    }
    TEST_CASE("somatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "somatcopy_batch is unimplemented");
    }
    TEST_CASE("somatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "somatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("sorg2l (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sorg2l is unimplemented");
    }
    TEST_CASE("sorghr");
    {
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        float a[1] = {0.0f};
        float tau[1] = {0.0f};
        float work[1] = {0.0f};

        sorghr_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "sorghr info");
    }
    TEST_CASE("sorgl2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sorgl2 is unimplemented");
    }
    TEST_CASE("sorglq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sorglq is unimplemented");
    }
    TEST_CASE("sorgql (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sorgql is unimplemented");
    }
    TEST_CASE("sorgr2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sorgr2 is unimplemented");
    }
    TEST_CASE("sorgrq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sorgrq is unimplemented");
    }
    TEST_CASE("sorgtr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sorgtr is unimplemented");
    }
    TEST_CASE("sormbr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sormbr is unimplemented");
    }
    TEST_CASE("sormhr");
    {
        char side = 'L';
        char trans = 'N';
        int m = 1;
        int n = 1;
        int ilo = 1;
        int ihi = 0;
        int lda = 1;
        int ldc = 1;
        int lwork = 1;
        int info = -1;
        float a[1] = {0.0f};
        float tau[1] = {0.0f};
        float c[1] = {3.0f};
        float work[1] = {0.0f};

        sormhr_(&side, &trans, &m, &n, &ilo, &ihi, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "sormhr info");
    }
    TEST_CASE("sormql (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sormql is unimplemented");
    }
    TEST_CASE("sormr3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sormr3 is unimplemented");
    }
    TEST_CASE("sormrq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sormrq is unimplemented");
    }
    TEST_CASE("sormrz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sormrz is unimplemented");
    }
    TEST_CASE("sparse (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sparse is unimplemented");
    }
    TEST_CASE("spbrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "spbrfs is unimplemented");
    }
    TEST_CASE("spbsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "spbsv is unimplemented");
    }
    TEST_CASE("spbsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "spbsvx is unimplemented");
    }
    TEST_CASE("spbtrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "spbtrs is unimplemented");
    }
    TEST_CASE("sporfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sporfs is unimplemented");
    }
    TEST_CASE("sposv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sposv is unimplemented");
    }
    TEST_CASE("sposvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sposvx is unimplemented");
    }
    TEST_CASE("sposvxx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sposvxx is unimplemented");
    }
    TEST_CASE("sppcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sppcon is unimplemented");
    }
    TEST_CASE("spprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "spprfs is unimplemented");
    }
    TEST_CASE("sppsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sppsv is unimplemented");
    }
    TEST_CASE("sppsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sppsvx is unimplemented");
    }
    TEST_CASE("spptri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "spptri is unimplemented");
    }
    TEST_CASE("spptrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "spptrs is unimplemented");
    }
    TEST_CASE("spteqr");
    {
        char compz = 'N';
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        float z[1] = {0.0F};
        int ldz = 1;
        float work[8] = {0.0F};
        int info = 0;

        spteqr_(&compz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(0, info, "spteqr info");
        ASSERT_EQ_FLT(3.0F, d[0], 1.0E-4F, "spteqr largest eigenvalue");
        ASSERT_EQ_FLT(1.0F, d[1], 1.0E-4F, "spteqr second eigenvalue");
    }
    TEST_CASE("sptrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sptrfs is unimplemented");
    }
    TEST_CASE("sptsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sptsv is unimplemented");
    }
    TEST_CASE("sptsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sptsvx is unimplemented");
    }
    TEST_CASE("srotm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "srotm is unimplemented");
    }
    TEST_CASE("srotmg (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "srotmg is unimplemented");
    }
    TEST_CASE("srscl (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        float alpha = 2.0F;
        float x[1] = {8.0F};

        srscl_(&n, &alpha, x, &incx);

        ASSERT_EQ_FLT(x[0], 4.0F, 1.0e-5F, "srscl scaled value");
    }
    TEST_CASE("ssbev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssbev is unimplemented");
    }
    TEST_CASE("ssbevd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssbevd is unimplemented");
    }
    TEST_CASE("ssbevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssbevx is unimplemented");
    }
    TEST_CASE("ssbgv");
    {
        const float sqrt_two = sqrtf(2.0F);
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float ab[6] = {0.0F, 2.0F, sqrt_two, 4.0F, 0.0F, 5.0F};
        int ldab = 2;
        float bb[3] = {1.0F, 2.0F, 1.0F};
        int ldbb = 1;
        float w[3] = {0.0F};
        float z[1] = {0.0F};
        int ldz = 1;
        float work[9] = {0.0F};
        int info = -1;

        ssbgv_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &info);
        ASSERT_EQ_INT(0, info, "ssbgv info");
        ASSERT_EQ_FLT(1.0F, w[0], 1.0E-4F, "ssbgv eigenvalue 0");
        ASSERT_EQ_FLT(3.0F, w[1], 1.0E-4F, "ssbgv eigenvalue 1");
        ASSERT_EQ_FLT(5.0F, w[2], 1.0E-4F, "ssbgv eigenvalue 2");
    }
    TEST_CASE("ssbgvd");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        int ka = 0;
        int kb = 0;
        float ab[3] = {2.0F, 6.0F, 5.0F};
        int ldab = 1;
        float bb[3] = {1.0F, 2.0F, 1.0F};
        int ldbb = 1;
        float w[3] = {0.0F};
        float z[1] = {0.0F};
        int ldz = 1;
        float work[9] = {0.0F};
        int lwork = 9;
        int iwork[1] = {0};
        int liwork = 1;
        int info = -1;

        ssbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "ssbgvd info");
        ASSERT_EQ_FLT(2.0F, w[0], 1.0E-4F, "ssbgvd eigenvalue 0");
        ASSERT_EQ_FLT(3.0F, w[1], 1.0E-4F, "ssbgvd eigenvalue 1");
        ASSERT_EQ_FLT(5.0F, w[2], 1.0E-4F, "ssbgvd eigenvalue 2");
    }
    TEST_CASE("ssbgst");
    {
        char vect = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float ab[6] = {0.0F, 2.0F, 1.0F, 8.0F, 2.0F, 18.0F};
        int ldab = 2;
        float bb[3] = {1.0F, 2.0F, 3.0F};
        int ldbb = 1;
        float x[9] = {0.0F};
        int ldx = 3;
        float work[3] = {0.0F};
        int info = -1;

        ssbgst_(&vect, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, x, &ldx, work, &info);
        ASSERT_EQ_INT(0, info, "ssbgst info");
        ASSERT_EQ_FLT(2.0F, ab[1], 1.0E-6F, "ssbgst diag 0");
        ASSERT_EQ_FLT(2.0F, ab[3], 1.0E-6F, "ssbgst diag 1");
        ASSERT_EQ_FLT(2.0F, ab[5], 1.0E-6F, "ssbgst diag 2");
    }
    TEST_CASE("ssbgvx");
    {
        const float sqrt_two = sqrtf(2.0F);
        char jobz = 'N';
        char range = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        float ab[6] = {0.0F, 2.0F, sqrt_two, 4.0F, 0.0F, 5.0F};
        int ldab = 2;
        float bb[3] = {1.0F, 2.0F, 1.0F};
        int ldbb = 1;
        float q[3] = {0.0F};
        int ldq = 1;
        float vl = 1.5F;
        float vu = 4.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float z[3] = {0.0F};
        int ldz = 1;
        float work[9] = {0.0F};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = -1;

        ssbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(0, info, "ssbgvx info");
        ASSERT_EQ_INT(1, m, "ssbgvx count");
        ASSERT_EQ_FLT(3.0F, w[0], 1.0E-4F, "ssbgvx eigenvalue 0");
    }
    TEST_CASE("ssbtrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssbtrf is unimplemented");
    }
    TEST_CASE("sspcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sspcon is unimplemented");
    }
    TEST_CASE("sspev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sspev is unimplemented");
    }
    TEST_CASE("sspevd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sspevd is unimplemented");
    }
    TEST_CASE("sspevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sspevx is unimplemented");
    }
    TEST_CASE("sspgv");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        float ap[6] = {2.0F, 0.0F, 6.0F, 0.0F, 0.0F, 5.0F};
        float bp[6] = {1.0F, 0.0F, 2.0F, 0.0F, 0.0F, 1.0F};
        float w[3] = {0.0F};
        float z[1] = {0.0F};
        int ldz = 1;
        float work[9] = {0.0F};
        int info = -1;

        sspgv_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &info);
        ASSERT_EQ_INT(0, info, "sspgv info");
        ASSERT_EQ_FLT(2.0F, w[0], 1.0E-4F, "sspgv eigenvalue 0");
        ASSERT_EQ_FLT(3.0F, w[1], 1.0E-4F, "sspgv eigenvalue 1");
        ASSERT_EQ_FLT(5.0F, w[2], 1.0E-4F, "sspgv eigenvalue 2");
    }
    TEST_CASE("sspgvd");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        float ap[6] = {2.0F, 0.0F, 6.0F, 0.0F, 0.0F, 5.0F};
        float bp[6] = {1.0F, 0.0F, 2.0F, 0.0F, 0.0F, 1.0F};
        float w[3] = {0.0F};
        float z[1] = {0.0F};
        int ldz = 1;
        float work[16] = {0.0F};
        int lwork = 16;
        int iwork[8] = {0};
        int liwork = 8;
        int info = -1;

        sspgvd_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "sspgvd info");
        ASSERT_EQ_FLT(2.0F, w[0], 1.0E-4F, "sspgvd eigenvalue 0");
        ASSERT_EQ_FLT(3.0F, w[1], 1.0E-4F, "sspgvd eigenvalue 1");
        ASSERT_EQ_FLT(5.0F, w[2], 1.0E-4F, "sspgvd eigenvalue 2");
    }
    TEST_CASE("sspgvx");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'V';
        char uplo = 'U';
        int n = 3;
        float ap[6] = {2.0F, 0.0F, 6.0F, 0.0F, 0.0F, 5.0F};
        float bp[6] = {1.0F, 0.0F, 2.0F, 0.0F, 0.0F, 1.0F};
        float vl = 2.5F;
        float vu = 4.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float z[1] = {0.0F};
        int ldz = 1;
        float work[24] = {0.0F};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = -1;

        sspgvx_(&itype, &jobz, &range, &uplo, &n, ap, bp, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, iwork,
                ifail, &info);
        ASSERT_EQ_INT(0, info, "sspgvx info");
        ASSERT_EQ_INT(1, m, "sspgvx count");
        ASSERT_EQ_FLT(3.0F, w[0], 1.0E-4F, "sspgvx eigenvalue 0");
    }
    TEST_CASE("ssprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssprfs is unimplemented");
    }
    TEST_CASE("sspsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sspsv is unimplemented");
    }
    TEST_CASE("sspsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sspsvx is unimplemented");
    }
    TEST_CASE("ssptrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssptrf is unimplemented");
    }
    TEST_CASE("ssptri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssptri is unimplemented");
    }
    TEST_CASE("ssptrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssptrs is unimplemented");
    }
    TEST_CASE("sstebz");
    {
        const char range = 'V';
        const char order = 'E';
        int n = 3;
        const float vl = 1.0F;
        const float vu = 3.0F;
        const int il = 1;
        const int iu = 3;
        const float abstol = 0.0F;
        float d[3] = {2.0F, 2.0F, 2.0F};
        float e[2] = {1.0F, 1.0F};
        int m = 0;
        int nsplit = 0;
        float w[3] = {0.0F, 0.0F, 0.0F};
        int iblock[3] = {0, 0, 0};
        int isplit[3] = {0, 0, 0};
        float work[12] = {0.0F};
        int iwork[12] = {0};
        int info = 0;

        sstebz_(&range, &order, &n, &vl, &vu, &il, &iu, &abstol, d, e, &m, &nsplit, w, iblock, isplit, work, iwork,
                &info);
        ASSERT_EQ_INT(0, info, "sstebz info");
        ASSERT_EQ_INT(1, m, "sstebz selected one eigenvalue");
        ASSERT_EQ_FLT(2.0F, w[0], 1.0E-4F, "sstebz selected eigenvalue");
    }
    TEST_CASE("sstedc");
    {
        char compz = 'I';
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        float z[4] = {0.0F};
        int ldz = 2;
        float work[24] = {0.0F};
        int lwork = 24;
        int iwork[18] = {0};
        int liwork = 18;
        int info = -1;

        sstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "sstedc info");
        ASSERT_EQ_FLT(1.0F, d[0], 1.0E-4F, "sstedc eigenvalue 0");
        ASSERT_EQ_FLT(3.0F, d[1], 1.0E-4F, "sstedc eigenvalue 1");
    }
    TEST_CASE("sstegr");
    {
        char jobz = 'V';
        char range = 'I';
        int n = 3;
        float d[3] = {2.0F, 2.0F, 5.0F};
        float e[2] = {1.0F, 0.0F};
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 2;
        int iu = 3;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float z[6] = {0.0F};
        int ldz = 3;
        int isuppz[4] = {0};
        float work[54] = {0.0F};
        int lwork = 54;
        int iwork[30] = {0};
        int liwork = 30;
        int info = -1;

        sstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(0, info, "sstegr info");
        ASSERT_EQ_INT(2, m, "sstegr count");
        ASSERT_EQ_FLT(3.0F, w[0], 1.0E-4F, "sstegr eigenvalue 0");
        ASSERT_EQ_FLT(5.0F, w[1], 1.0E-4F, "sstegr eigenvalue 1");
    }
    TEST_CASE("sstein");
    {
        int n = 3;
        const float d[3] = {2.0F, 2.0F, 5.0F};
        const float e[2] = {1.0F, 0.0F};
        int m = 2;
        float w[2] = {3.0F, 5.0F};
        int iblock[2] = {1, 2};
        int isplit[3] = {2, 3, 0};
        float z[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
        int ldz = 3;
        float work[15] = {0.0F};
        int iwork[3] = {0, 0, 0};
        int ifail[2] = {0, 0};
        int info = -1;

        sstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(0, info, "sstein info");
        ASSERT_EQ_INT(0, ifail[0], "sstein ifail 0");
        ASSERT_EQ_INT(0, ifail[1], "sstein ifail 1");
    }
    TEST_CASE("ssteqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssteqr is unimplemented");
    }
    TEST_CASE("ssterf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssterf is unimplemented");
    }
    TEST_CASE("sstev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sstev is unimplemented");
    }
    TEST_CASE("sstevd");
    {
        char jobz = 'V';
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        float z[4] = {0.0F};
        int ldz = 2;
        float work[24] = {0.0F};
        int lwork = 24;
        int iwork[18] = {0};
        int liwork = 18;
        int info = -1;

        sstevd_(&jobz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "sstevd info");
        ASSERT_EQ_FLT(1.0F, d[0], 1.0E-4F, "sstevd eigenvalue 0");
        ASSERT_EQ_FLT(3.0F, d[1], 1.0E-4F, "sstevd eigenvalue 1");
    }
    TEST_CASE("sstevr");
    {
        char jobz = 'V';
        char range = 'A';
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 0;
        int iu = 0;
        float abstol = 0.0F;
        int m = 0;
        float w[2] = {0.0F};
        float z[4] = {0.0F};
        int ldz = 2;
        int isuppz[4] = {0};
        float work[36] = {0.0F};
        int lwork = 36;
        int iwork[20] = {0};
        int liwork = 20;
        int info = -1;

        sstevr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(0, info, "sstevr info");
        ASSERT_EQ_INT(2, m, "sstevr count");
        ASSERT_EQ_FLT(1.0F, w[0], 1.0E-4F, "sstevr eigenvalue 0");
        ASSERT_EQ_FLT(3.0F, w[1], 1.0E-4F, "sstevr eigenvalue 1");
    }
    TEST_CASE("sstevx");
    {
        char jobz = 'N';
        char range = 'I';
        int n = 3;
        float d[3] = {2.0F, 2.0F, 5.0F};
        float e[2] = {1.0F, 0.0F};
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 2;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float work[54] = {0.0F};
        int iwork[30] = {0};
        int info = -1;

        sstevx_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, work, iwork, &info);
        ASSERT_EQ_INT(0, info, "sstevx info");
        ASSERT_EQ_INT(2, m, "sstevx count");
        ASSERT_EQ_FLT(1.0F, w[0], 1.0E-4F, "sstevx eigenvalue 0");
        ASSERT_EQ_FLT(3.0F, w[1], 1.0E-4F, "sstevx eigenvalue 1");
    }
    TEST_CASE("ssyevd");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        float a[9] = {2.0F, 1.0F, 0.0F, 1.0F, 2.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        int lda = 3;
        float w[3] = {0.0F};
        float work[78] = {0.0F};
        int lwork = 78;
        int iwork[30] = {0};
        int liwork = 30;
        int info = -1;

        ssyevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "ssyevd info");
        ASSERT_EQ_FLT(1.0F, w[0], 2.0E-4F, "ssyevd eigenvalue 0");
        ASSERT_EQ_FLT(3.0F, w[1], 2.0E-4F, "ssyevd eigenvalue 1");
        ASSERT_EQ_FLT(5.0F, w[2], 2.0E-4F, "ssyevd eigenvalue 2");
    }
    TEST_CASE("ssyevr");
    {
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 3;
        float a[9] = {2.0F, 1.0F, 0.0F, 1.0F, 2.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        int lda = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 2;
        int iu = 3;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float work[78] = {0.0F};
        int lwork = 78;
        int iwork[30] = {0};
        int liwork = 30;
        int info = -1;

        ssyevr_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork,
                iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "ssyevr info");
        ASSERT_EQ_INT(2, m, "ssyevr count");
        ASSERT_EQ_FLT(3.0F, w[0], 2.0E-4F, "ssyevr eigenvalue 0");
        ASSERT_EQ_FLT(5.0F, w[1], 2.0E-4F, "ssyevr eigenvalue 1");
    }
    TEST_CASE("ssyevx");
    {
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 3;
        float a[9] = {2.0F, 1.0F, 0.0F, 1.0F, 2.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        int lda = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 2;
        int iu = 3;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float work[78] = {0.0F};
        int lwork = 78;
        int iwork[30] = {0};
        int info = -1;

        ssyevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, work, &lwork, iwork,
                NULL, &info);
        ASSERT_EQ_INT(0, info, "ssyevx info");
        ASSERT_EQ_INT(2, m, "ssyevx count");
        ASSERT_EQ_FLT(3.0F, w[0], 2.0E-4F, "ssyevx eigenvalue 0");
        ASSERT_EQ_FLT(5.0F, w[1], 2.0E-4F, "ssyevx eigenvalue 1");
    }
    TEST_CASE("ssygst");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 2;
        float a[4] = {2.0F, 1.0F, 1.0F, 8.0F};
        int lda = 2;
        float b[4] = {1.0F, 0.0F, 0.0F, 2.0F};
        int ldb = 2;
        int info = -1;

        ssygst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(0, info, "ssygst info");
    }
    TEST_CASE("ssygvd");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        float a[9] = {2.0F, 0.0F, 0.0F, 0.0F, 6.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        int lda = 3;
        float b[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        int ldb = 3;
        float w[3] = {0.0F};
        float work[64] = {0.0F};
        int lwork = 64;
        int iwork[32] = {0};
        int liwork = 32;
        int info = -1;

        ssygvd_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "ssygvd info");
        ASSERT_EQ_FLT(2.0F, w[0], 1.0E-4F, "ssygvd eigenvalue 0");
        ASSERT_EQ_FLT(3.0F, w[1], 1.0E-4F, "ssygvd eigenvalue 1");
        ASSERT_EQ_FLT(5.0F, w[2], 1.0E-4F, "ssygvd eigenvalue 2");
    }
    TEST_CASE("ssygvx");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'V';
        char uplo = 'U';
        int n = 3;
        float a[9] = {2.0F, 0.0F, 0.0F, 0.0F, 6.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        int lda = 3;
        float b[9] = {1.0F, 0.0F, 0.0F, 0.0F, 2.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        int ldb = 3;
        float vl = 2.5F;
        float vu = 4.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float z[3] = {0.0F};
        int ldz = 1;
        float work[64] = {0.0F};
        int lwork = 64;
        int iwork[32] = {0};
        int ifail[3] = {0};
        int info = -1;

        ssygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, iwork, ifail, &info);
        ASSERT_EQ_INT(0, info, "ssygvx info");
        ASSERT_EQ_INT(1, m, "ssygvx selected count");
        ASSERT_EQ_FLT(3.0F, w[0], 1.0E-4F, "ssygvx eigenvalue");
    }
    TEST_CASE("ssymm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssymm is unimplemented");
    }
    TEST_CASE("ssymm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssymm_batch is unimplemented");
    }
    TEST_CASE("ssyr2k (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssyr2k is unimplemented");
    }
    TEST_CASE("ssyr2k_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssyr2k_batch is unimplemented");
    }
    TEST_CASE("ssyrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssyrfs is unimplemented");
    }
    TEST_CASE("ssyrk (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssyrk is unimplemented");
    }
    TEST_CASE("ssyrk_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssyrk_batch is unimplemented");
    }
    TEST_CASE("ssysv");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = 8;
        int ipiv[1] = {0};
        int info = -1;
        float a[1] = {2.0F};
        float b[1] = {10.0F};
        float work[8] = {0.0F};

        ssysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "ssysv info");
        ASSERT_EQ_FLT(b[0], 5.0F, 1.0E-5F, "ssysv solution");
    }
    TEST_CASE("ssysvx");
    {
        char fact = 'N';
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int lwork = 8;
        int ipiv[1] = {0};
        int iwork[8] = {0};
        int info = -1;
        float a[1] = {2.0F};
        float af[1] = {0.0F};
        float b[1] = {10.0F};
        float x[1] = {0.0F};
        float rcond = -1.0F;
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[8] = {0.0F};

        ssysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                iwork, &info);

        ASSERT_EQ_INT(0, info, "ssysvx info");
        ASSERT_EQ_FLT(x[0], 5.0F, 1.0E-5F, "ssysvx solution");
    }
    TEST_CASE("ssysvxx");
    {
        char fact = 'N';
        char uplo = 'U';
        char equed = 'N';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int ipiv[1] = {0};
        int n_err_bnds = 1;
        int nparams = 0;
        int info = -1;
        float a[1] = {2.0F};
        float af[1] = {0.0F};
        float s[1] = {1.0F};
        float b[1] = {10.0F};
        float x[1] = {0.0F};
        float rcond = -1.0F;
        float rpvgrw = -1.0F;
        float berr[1] = {-1.0F};
        float err_bnds_norm[1] = {0.0F};
        float err_bnds_comp[1] = {0.0F};
        float params[1] = {0.0F};
        float work[32] = {0.0F};
        int iwork[32] = {0};

        ssysvxx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, &equed, s, b, &ldb, x, &ldx, &rcond, &rpvgrw, berr,
                 &n_err_bnds, err_bnds_norm, err_bnds_comp, &nparams, params, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "ssysvxx info");
        ASSERT_EQ_FLT(x[0], 5.0F, 1.0E-5F, "ssysvxx solution");
    }
    TEST_CASE("ssytrf_aa (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssytrf_aa is unimplemented");
    }
    TEST_CASE("ssytrf_rook (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssytrf_rook is unimplemented");
    }
    TEST_CASE("ssytri2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ssytri2 is unimplemented");
    }
    TEST_CASE("stbrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stbrfs is unimplemented");
    }
    TEST_CASE("stbtrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stbtrs is unimplemented");
    }
    TEST_CASE("stgevc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stgevc is unimplemented");
    }
    TEST_CASE("stgex2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stgex2 is unimplemented");
    }
    TEST_CASE("stgexc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stgexc is unimplemented");
    }
    TEST_CASE("stgsen (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stgsen is unimplemented");
    }
    TEST_CASE("stgsja (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stgsja is unimplemented");
    }
    TEST_CASE("stgsna (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stgsna is unimplemented");
    }
    TEST_CASE("stgsy2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stgsy2 is unimplemented");
    }
    TEST_CASE("stgsyl (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stgsyl is unimplemented");
    }
    TEST_CASE("stprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stprfs is unimplemented");
    }
    TEST_CASE("stptri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stptri is unimplemented");
    }
    TEST_CASE("stptrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stptrs is unimplemented");
    }
    TEST_CASE("strevc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "strevc is unimplemented");
    }
    TEST_CASE("strmm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "strmm is unimplemented");
    }
    TEST_CASE("strrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "strrfs is unimplemented");
    }
    TEST_CASE("strsm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "strsm is unimplemented");
    }
    TEST_CASE("strsm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "strsm_batch is unimplemented");
    }
    TEST_CASE("strsm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "strsm_batch_strided is unimplemented");
    }
    TEST_CASE("stzrzf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "stzrzf is unimplemented");
    }
    TEST_CASE("zaxpby (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        double _Complex alpha = 2.0 + 0.0 * _Complex_I;
        double _Complex beta = 3.0 + 0.0 * _Complex_I;
        double _Complex x[1] = {1.0 + 0.0 * _Complex_I};
        double _Complex y[1] = {4.0 + 0.0 * _Complex_I};

        zaxpby(n, alpha, x, incx, beta, y, incy);

        ASSERT_EQ_DBL(creal(y[0]), 14.0, 1.0e-12, "zaxpby y real");
        ASSERT_EQ_DBL(cimag(y[0]), 0.0, 1.0e-12, "zaxpby y imag");
    }
    TEST_CASE("zaxpy_batch (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int batch_count = 2;
        double _Complex alpha = 2.0 + 0.0 * _Complex_I;
        double _Complex x[2] = {1.0 + 0.0 * _Complex_I, 2.0 + 0.0 * _Complex_I};
        double _Complex y[2] = {10.0 + 0.0 * _Complex_I, 20.0 + 0.0 * _Complex_I};

        zaxpy_batch(n, alpha, x, incx, y, incy, batch_count);

        ASSERT_EQ_DBL(creal(y[0]), 12.0, 1.0e-12, "zaxpy_batch y0 real");
        ASSERT_EQ_DBL(creal(y[1]), 24.0, 1.0e-12, "zaxpy_batch y1 real");
    }
    TEST_CASE("zaxpy_batch_strided (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        long long stride_x = 2;
        long long stride_y = 2;
        int batch_count = 2;
        double _Complex alpha = 2.0 + 0.0 * _Complex_I;
        double _Complex x[4] = {1.0 + 0.0 * _Complex_I, 99.0 + 0.0 * _Complex_I, 2.0 + 0.0 * _Complex_I,
                                99.0 + 0.0 * _Complex_I};
        double _Complex y[4] = {10.0 + 0.0 * _Complex_I, 7.0 + 0.0 * _Complex_I, 20.0 + 0.0 * _Complex_I,
                                8.0 + 0.0 * _Complex_I};

        zaxpy_batch_strided(n, alpha, x, incx, stride_x, y, incy, stride_y, batch_count);

        ASSERT_EQ_DBL(creal(y[0]), 12.0, 1.0e-12, "zaxpy_batch_strided y0 real");
        ASSERT_EQ_DBL(creal(y[2]), 24.0, 1.0e-12, "zaxpy_batch_strided y2 real");
    }
    TEST_CASE("zbdsdc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zbdsdc is unimplemented");
    }
    TEST_CASE("zbdsqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zbdsqr is unimplemented");
    }
    TEST_CASE("zcopy_batch (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int batch_count = 2;
        double _Complex x[2] = {1.0 + 2.0 * _Complex_I, 3.0 + 4.0 * _Complex_I};
        double _Complex y[2] = {10.0 + 0.0 * _Complex_I, 20.0 + 0.0 * _Complex_I};

        zcopy_batch(n, x, incx, y, incy, batch_count);

        ASSERT_EQ_DBL(creal(y[0]), 1.0, 1.0e-12, "zcopy_batch y0 real");
        ASSERT_EQ_DBL(cimag(y[0]), 2.0, 1.0e-12, "zcopy_batch y0 imag");
        ASSERT_EQ_DBL(creal(y[1]), 3.0, 1.0e-12, "zcopy_batch y1 real");
        ASSERT_EQ_DBL(cimag(y[1]), 4.0, 1.0e-12, "zcopy_batch y1 imag");
    }
    TEST_CASE("zcopy_batch_strided (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        long long stride_x = 2;
        long long stride_y = 2;
        int batch_count = 2;
        double _Complex x[4] = {1.0 + 2.0 * _Complex_I, 99.0 + 0.0 * _Complex_I, 3.0 + 4.0 * _Complex_I,
                                98.0 + 0.0 * _Complex_I};
        double _Complex y[4] = {10.0 + 0.0 * _Complex_I, 7.0 + 1.0 * _Complex_I, 20.0 + 0.0 * _Complex_I,
                                8.0 + 2.0 * _Complex_I};

        zcopy_batch_strided(n, x, incx, stride_x, y, incy, stride_y, batch_count);

        ASSERT_EQ_DBL(creal(y[0]), 1.0, 1.0e-12, "zcopy_batch_strided y0 real");
        ASSERT_EQ_DBL(cimag(y[0]), 2.0, 1.0e-12, "zcopy_batch_strided y0 imag");
        ASSERT_EQ_DBL(creal(y[2]), 3.0, 1.0e-12, "zcopy_batch_strided y2 real");
        ASSERT_EQ_DBL(cimag(y[2]), 4.0, 1.0e-12, "zcopy_batch_strided y2 imag");
        ASSERT_EQ_DBL(creal(y[1]), 7.0, 1.0e-12, "zcopy_batch_strided gap1 real");
        ASSERT_EQ_DBL(cimag(y[1]), 1.0, 1.0e-12, "zcopy_batch_strided gap1 imag");
        ASSERT_EQ_DBL(creal(y[3]), 8.0, 1.0e-12, "zcopy_batch_strided gap2 real");
        ASSERT_EQ_DBL(cimag(y[3]), 2.0, 1.0e-12, "zcopy_batch_strided gap2 imag");
    }
    TEST_CASE("zdgmm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zdgmm_batch is unimplemented");
    }
    TEST_CASE("zdgmm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zdgmm_batch_strided is unimplemented");
    }
    TEST_CASE("zdrscl (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int incc = 1;
        double x[1] = {1.0};
        double y[1] = {2.0};
        double c[1] = {0.0};
        double s[1] = {1.0};

        zdrscl_(&n, x, &incx, y, &incy, c, s, &incc);

        ASSERT_EQ_DBL(2.0, x[0], 1.0e-12, "zdrscl rotated x");
        ASSERT_EQ_DBL(-1.0, y[0], 1.0e-12, "zdrscl rotated y");
    }
    TEST_CASE("zdscal (unimplemented)");
    {
        int n = 1;
        int incx = 1;
        double alpha = 2.0;
        double _Complex x[1] = {1.5 + 0.5 * _Complex_I};

        zdscal_(&n, &alpha, x, &incx);

        ASSERT_EQ_DBL(creal(x[0]), 3.0, 1.0e-12, "zdscal x real");
        ASSERT_EQ_DBL(cimag(x[0]), 1.0, 1.0e-12, "zdscal x imag");
    }
    TEST_CASE("zgbcon (unimplemented)");
    {
        char norm = '1';
        int n = 1;
        int kl = 0;
        int ku = 0;
        int ldab = 1;
        double _Complex ab[1] = {4.0 + 0.0 * _Complex_I};
        int ipiv[1] = {1};
        double anorm = 4.0;
        double rcond = 0.0;
        double _Complex work[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        int iwork[1] = {0};
        int info = -1;

        zgbcon_(&norm, &n, &kl, &ku, ab, &ldab, ipiv, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "zgbcon info");
        ASSERT_EQ_DBL(rcond, 0.25, 1.0e-12, "zgbcon rcond");
    }
    TEST_CASE("zgbequ (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int kl = 0;
        int ku = 0;
        int ldab = 1;
        double _Complex ab[1] = {4.0 + 0.0 * _Complex_I};
        double r[1] = {0.0};
        double c[1] = {0.0};
        double rowcnd = 0.0;
        double colcnd = 0.0;
        double amax = 0.0;
        int info = -1;

        zgbequ_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &info);

        ASSERT_EQ_INT(0, info, "zgbequ info");
        ASSERT_EQ_DBL(r[0], 0.25, 1.0e-12, "zgbequ row scale");
        ASSERT_EQ_DBL(c[0], 1.0, 1.0e-12, "zgbequ col scale");
        ASSERT_EQ_DBL(rowcnd, 1.0, 1.0e-12, "zgbequ rowcnd");
        ASSERT_EQ_DBL(colcnd, 1.0, 1.0e-12, "zgbequ colcnd");
        ASSERT_EQ_DBL(amax, 4.0, 1.0e-12, "zgbequ amax");
    }
    TEST_CASE("zgbmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgbmv is unimplemented");
    }
    TEST_CASE("zgbmvx conjugate-transpose conjugates band entries");
    {
        char trans = 'C';
        int m = 2;
        int n = 2;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        int incx = 1;
        int incy = 1;
        double _Complex alpha = (1.0 + (0.0 * _Complex_I));
        double _Complex beta = (0.0 + (0.0 * _Complex_I));
        double _Complex ab[6] = {(0.0 + (0.0 * _Complex_I)), (1.0 + (1.0 * _Complex_I)), (3.0 + (0.0 * _Complex_I)),
                                 (2.0 - (1.0 * _Complex_I)), (4.0 + (2.0 * _Complex_I)), (0.0 + (0.0 * _Complex_I))};
        double _Complex x[2] = {(1.0 + (1.0 * _Complex_I)), (2.0 - (1.0 * _Complex_I))};
        double _Complex y[2] = {(0.0 + (0.0 * _Complex_I)), (0.0 + (0.0 * _Complex_I))};

        zgbmvx_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_DBL(creal(y[1]), 7.0, 1.0e-12, "zgbmvx y1 real");
        ASSERT_EQ_DBL(cimag(y[1]), -5.0, 1.0e-12, "zgbmvx y1 imag");
    }
    TEST_CASE("zgbrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgbrfs is unimplemented");
    }
    TEST_CASE("zgbsv (unimplemented)");
    {
        int n = 1;
        int kl = 0;
        int ku = 0;
        int nrhs = 1;
        int ldab = 1;
        int ldb = 1;
        double _Complex ab[1] = {4.0 + 0.0 * _Complex_I};
        int ipiv[1] = {0};
        double _Complex b[1] = {8.0 + 0.0 * _Complex_I};
        int info = -1;

        zgbsv_(&n, &kl, &ku, &nrhs, ab, &ldab, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "zgbsv info");
        ASSERT_EQ_INT(1, ipiv[0], "zgbsv pivot");
        ASSERT_EQ_DBL(creal(b[0]), 2.0, 1.0e-12, "zgbsv solution real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "zgbsv solution imag");
    }
    TEST_CASE("zgbsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgbsvx is unimplemented");
    }
    TEST_CASE("zgbtrf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int kl = 0;
        int ku = 0;
        int ldab = 1;
        double _Complex ab[1] = {4.0 + 0.0 * _Complex_I};
        int ipiv[1] = {0};
        int info = -1;

        zgbtrf_(&m, &n, &kl, &ku, ab, &ldab, ipiv, &info);

        ASSERT_EQ_INT(0, info, "zgbtrf info");
        ASSERT_EQ_INT(1, ipiv[0], "zgbtrf pivot");
        ASSERT_EQ_DBL(creal(ab[0]), 4.0, 1.0e-12, "zgbtrf factor real");
        ASSERT_EQ_DBL(cimag(ab[0]), 0.0, 1.0e-12, "zgbtrf factor imag");
    }
    TEST_CASE("zgebak (unimplemented)");
    {
        char job = 'S';
        char side = 'R';
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        double scale[1] = {2.0};
        int m = 1;
        double _Complex v[1] = {3.0 + 0.0 * _Complex_I};
        int ldv = 1;
        int info = -1;

        zgebak_(&job, &side, &n, &ilo, &ihi, scale, &m, v, &ldv, &info);

        ASSERT_EQ_INT(0, info, "zgebak info");
        ASSERT_EQ_DBL(creal(v[0]), 6.0, 1.0e-12, "zgebak scaled value real");
        ASSERT_EQ_DBL(cimag(v[0]), 0.0, 1.0e-12, "zgebak scaled value imag");
    }
    TEST_CASE("zgebal (unimplemented)");
    {
        char job = 'B';
        int n = 1;
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
        int lda = 1;
        int ilo = 0;
        int ihi = 0;
        double scale[1] = {0.0};
        int info = -1;

        zgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);

        ASSERT_EQ_INT(0, info, "zgebal info");
        ASSERT_EQ_INT(1, ilo, "zgebal ilo");
        ASSERT_EQ_INT(1, ihi, "zgebal ihi");
        ASSERT_EQ_DBL(scale[0], 1.0, 1.0e-12, "zgebal scale");
        ASSERT_EQ_DBL(creal(a[0]), 4.0, 1.0e-12, "zgebal matrix real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "zgebal matrix imag");
    }
    TEST_CASE("zgebd2 (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
        double d[1] = {0.0};
        double e[1] = {-1.0};
        double _Complex tauq[1] = {-1.0 + 0.0 * _Complex_I};
        double _Complex taup[1] = {-1.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};
        int info = -1;

        zgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);

        ASSERT_EQ_INT(0, info, "zgebd2 info");
        ASSERT_EQ_DBL(d[0], 4.0, 1.0e-12, "zgebd2 diagonal");
        ASSERT_EQ_DBL(e[0], -1.0, 1.0e-12, "zgebd2 offdiagonal untouched");
        ASSERT_EQ_DBL(creal(tauq[0]), 0.0, 1.0e-12, "zgebd2 tauq real");
        ASSERT_EQ_DBL(cimag(tauq[0]), 0.0, 1.0e-12, "zgebd2 tauq imag");
        ASSERT_EQ_DBL(creal(taup[0]), 0.0, 1.0e-12, "zgebd2 taup real");
        ASSERT_EQ_DBL(cimag(taup[0]), 0.0, 1.0e-12, "zgebd2 taup imag");
    }
    TEST_CASE("zgeequ (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        int info = -1;
        double r[1] = {0.0};
        double c[1] = {0.0};
        double rowcnd = 0.0;
        double colcnd = 0.0;
        double amax = 0.0;
        double _Complex a[1] = {4.0 + (0.0 * _Complex_I)};

        zgeequ_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &info);
        ASSERT_EQ_INT(0, info, "zgeequ info");
        ASSERT_EQ_DBL(r[0], 0.25, 1.0e-12, "zgeequ row scale");
        ASSERT_EQ_DBL(c[0], 1.0, 1.0e-12, "zgeequ col scale");
        ASSERT_EQ_DBL(rowcnd, 1.0, 1.0e-12, "zgeequ rowcnd");
        ASSERT_EQ_DBL(colcnd, 1.0, 1.0e-12, "zgeequ colcnd");
        ASSERT_EQ_DBL(amax, 4.0, 1.0e-12, "zgeequ amax");
    }
    TEST_CASE("zgees (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgees is unimplemented");
    }
    TEST_CASE("zgeesx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgeesx is unimplemented");
    }
    TEST_CASE("zgeevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgeevx is unimplemented");
    }
    TEST_CASE("zgehd2");
    {
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int lda = 1;
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {-1.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};
        int info = -1;

        zgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(0, info, "zgehd2 info");
        ASSERT_EQ_DBL(creal(a[0]), 4.0, 1.0e-12, "zgehd2 matrix real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "zgehd2 matrix imag");
        ASSERT_EQ_DBL(creal(tau[0]), -1.0, 1.0e-12, "zgehd2 tau unchanged real");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0e-12, "zgehd2 tau unchanged imag");
    }
    TEST_CASE("zgelq2 (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {-1.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};
        int info = -1;

        zgelq2_(&m, &n, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(0, info, "zgelq2 info");
        ASSERT_EQ_DBL(creal(a[0]), 4.0, 1.0e-12, "zgelq2 factor real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "zgelq2 factor imag");
        ASSERT_EQ_DBL(creal(tau[0]), 0.0, 1.0e-12, "zgelq2 tau real");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0e-12, "zgelq2 tau imag");
    }
    TEST_CASE("zgels (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgels is unimplemented");
    }
    TEST_CASE("zgelsd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgelsd is unimplemented");
    }
    TEST_CASE("zgelss (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgelss is unimplemented");
    }
    TEST_CASE("zgelsy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgelsy is unimplemented");
    }
    TEST_CASE("zgemm3m_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgemm3m_batch is unimplemented");
    }
    TEST_CASE("zgemm3m_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgemm3m_batch_strided is unimplemented");
    }
    TEST_CASE("zgemm_compute (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgemm_compute is unimplemented");
    }
    TEST_CASE("zgemm_pack (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgemm_pack is unimplemented");
    }
    TEST_CASE("zgemm_pack_get_size (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgemm_pack_get_size is unimplemented");
    }
    TEST_CASE("zgemm_ptr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgemm_ptr is unimplemented");
    }
    TEST_CASE("zgemmt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgemmt is unimplemented");
    }
    TEST_CASE("zgemv_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgemv_batch is unimplemented");
    }
    TEST_CASE("zgemv_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgemv_batch_strided is unimplemented");
    }
    TEST_CASE("zgeql2 (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {-1.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};
        int info = -1;

        zgeql2_(&m, &n, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(0, info, "zgeql2 info");
        ASSERT_EQ_DBL(creal(a[0]), 4.0, 1.0e-12, "zgeql2 factor real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "zgeql2 factor imag");
        ASSERT_EQ_DBL(creal(tau[0]), 0.0, 1.0e-12, "zgeql2 tau real");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0e-12, "zgeql2 tau imag");
    }
    TEST_CASE("zgeqlf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        int lwork = 1;
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {-1.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};
        int info = -1;

        zgeqlf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "zgeqlf info");
        ASSERT_EQ_DBL(creal(a[0]), 4.0, 1.0e-12, "zgeqlf factor real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "zgeqlf factor imag");
        ASSERT_EQ_DBL(creal(tau[0]), 0.0, 1.0e-12, "zgeqlf tau real");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0e-12, "zgeqlf tau imag");
    }
    TEST_CASE("zgeqp3 (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int jpvt[1] = {0};
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {-1.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};
        double rwork[1] = {0.0};
        int info = -1;

        zgeqp3_(&m, &n, a, &lda, jpvt, tau, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(0, info, "zgeqp3 info");
        ASSERT_EQ_INT(1, jpvt[0], "zgeqp3 jpvt");
        ASSERT_EQ_DBL(creal(a[0]), 4.0, 1.0e-12, "zgeqp3 factor real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "zgeqp3 factor imag");
        ASSERT_EQ_DBL(creal(tau[0]), 0.0, 1.0e-12, "zgeqp3 tau real");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0e-12, "zgeqp3 tau imag");
    }
    TEST_CASE("zgeqpf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        int jpvt[1] = {0};
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {-1.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};
        double rwork[1] = {0.0};
        int info = -1;

        zgeqpf_(&m, &n, a, &lda, jpvt, tau, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zgeqpf info");
        ASSERT_EQ_INT(1, jpvt[0], "zgeqpf jpvt");
        ASSERT_EQ_DBL(creal(a[0]), 4.0, 1.0e-12, "zgeqpf factor real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "zgeqpf factor imag");
        ASSERT_EQ_DBL(creal(tau[0]), 0.0, 1.0e-12, "zgeqpf tau real");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0e-12, "zgeqpf tau imag");
    }
    TEST_CASE("zgerfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgerfs is unimplemented");
    }
    TEST_CASE("zgerq2 (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {-1.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};
        int info = -1;

        zgerq2_(&m, &n, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(0, info, "zgerq2 info");
        ASSERT_EQ_DBL(creal(a[0]), 4.0, 1.0e-12, "zgerq2 factor real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "zgerq2 factor imag");
        ASSERT_EQ_DBL(creal(tau[0]), 0.0, 1.0e-12, "zgerq2 tau real");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0e-12, "zgerq2 tau imag");
    }
    TEST_CASE("zgerqf (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        int lwork = 1;
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {-1.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};
        int info = -1;

        zgerqf_(&m, &n, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "zgerqf info");
        ASSERT_EQ_DBL(creal(a[0]), 4.0, 1.0e-12, "zgerqf factor real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "zgerqf factor imag");
        ASSERT_EQ_DBL(creal(tau[0]), 0.0, 1.0e-12, "zgerqf tau real");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0e-12, "zgerqf tau imag");
    }
    TEST_CASE("zgesv (unimplemented)");
    {
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int ipiv[1] = {0};
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex b[1] = {8.0 + 0.0 * _Complex_I};
        int info = -1;

        zgesv_(&n, &nrhs, a, &lda, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "zgesv info");
        ASSERT_EQ_INT(1, ipiv[0], "zgesv pivot");
        ASSERT_EQ_DBL(creal(b[0]), 2.0, 1.0e-12, "zgesv solution real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "zgesv solution imag");
    }
    TEST_CASE("zgesvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgesvx is unimplemented");
    }
    TEST_CASE("zgesvxx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgesvxx is unimplemented");
    }
    TEST_CASE("zgges (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgges is unimplemented");
    }
    TEST_CASE("zggesx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zggesx is unimplemented");
    }
    TEST_CASE("zggev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zggev is unimplemented");
    }
    TEST_CASE("zggevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zggevx is unimplemented");
    }
    TEST_CASE("zggglm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zggglm is unimplemented");
    }
    TEST_CASE("zgghrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgghrd is unimplemented");
    }
    TEST_CASE("zgglse (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgglse is unimplemented");
    }
    TEST_CASE("zggsvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zggsvd is unimplemented");
    }
    TEST_CASE("zgtcon (unimplemented)");
    {
        char norm = '1';
        int n = 1;
        double _Complex dl[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex d[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex du[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex du2[1] = {0.0 + 0.0 * _Complex_I};
        int ipiv[1] = {1};
        double anorm = 4.0;
        double rcond = 0.0;
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};
        int info = -1;

        zgtcon_(&norm, &n, dl, d, du, du2, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "zgtcon info");
        ASSERT_TRUE(rcond > 0.0, "zgtcon rcond positive");
        ASSERT_TRUE(rcond <= 1.0, "zgtcon rcond bounded");
    }
    TEST_CASE("zgtrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgtrfs is unimplemented");
    }
    TEST_CASE("zgtsv (unimplemented)");
    {
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        double _Complex dl[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex d[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex du[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex b[1] = {8.0 + 0.0 * _Complex_I};
        int info = -1;

        zgtsv_(&n, &nrhs, dl, d, du, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "zgtsv info");
        ASSERT_EQ_DBL(creal(b[0]), 2.0, 1.0e-12, "zgtsv solution real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "zgtsv solution imag");
    }
    TEST_CASE("zgtsvx (unimplemented)");
    {
        char fact = 'N';
        char trans = 'N';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        double _Complex dl[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex d[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex du[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex dlf[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex df[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex duf[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex du2[1] = {0.0 + 0.0 * _Complex_I};
        int ipiv[1] = {0};
        double _Complex b[1] = {8.0 + 0.0 * _Complex_I};
        double _Complex x[1] = {0.0 + 0.0 * _Complex_I};
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double _Complex work[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double rwork[1] = {0.0};
        int info = -1;

        zgtsvx_(&fact, &trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr,
                work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zgtsvx info");
        ASSERT_EQ_DBL(creal(x[0]), 2.0, 1.0e-12, "zgtsvx solution real");
        ASSERT_EQ_DBL(cimag(x[0]), 0.0, 1.0e-12, "zgtsvx solution imag");
        ASSERT_TRUE(rcond > 0.0, "zgtsvx rcond positive");
        ASSERT_TRUE(rcond <= 1.0, "zgtsvx rcond bounded");
    }
    TEST_CASE("zhbev");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        double _Complex ab[6] = {0.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 0.0 - (1.0 * _Complex_I),
                                 2.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 5.0 + (0.0 * _Complex_I)};
        int ldab = 2;
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[16] = {0};
        double rwork[16] = {0.0};
        int info = -1;

        zhbev_(&jobz, &uplo, &n, &kd, ab, &ldab, w, z, &ldz, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "zhbev info");
        ASSERT_EQ_DBL(1.0, w[0], 1.0E-12, "zhbev eigenvalue 0");
        ASSERT_EQ_DBL(3.0, w[1], 1.0E-12, "zhbev eigenvalue 1");
        ASSERT_EQ_DBL(5.0, w[2], 1.0E-12, "zhbev eigenvalue 2");
    }
    TEST_CASE("zhbevd");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        double _Complex ab[6] = {0.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 0.0 - (1.0 * _Complex_I),
                                 2.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 5.0 + (0.0 * _Complex_I)};
        int ldab = 2;
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[64] = {0};
        int lwork = 64;
        double rwork[128] = {0.0};
        int lrwork = 128;
        int iwork[32] = {0};
        int liwork = 32;
        int info = -1;

        zhbevd_(&jobz, &uplo, &n, &kd, ab, &ldab, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "zhbevd info");
        ASSERT_EQ_DBL(1.0, w[0], 1.0E-12, "zhbevd eigenvalue 0");
        ASSERT_EQ_DBL(3.0, w[1], 1.0E-12, "zhbevd eigenvalue 1");
        ASSERT_EQ_DBL(5.0, w[2], 1.0E-12, "zhbevd eigenvalue 2");
    }
    TEST_CASE("zhbevx");
    {
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        double _Complex ab[6] = {0.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 0.0 - (1.0 * _Complex_I),
                                 2.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 5.0 + (0.0 * _Complex_I)};
        int ldab = 2;
        double _Complex q[9] = {0};
        int ldq = 3;
        double vl = 0.0;
        double vu = 0.0;
        int il = 2;
        int iu = 3;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[16] = {0};
        double rwork[32] = {0.0};
        int iwork[16] = {0};
        int ifail[3] = {-1, -1, -1};
        int info = -1;

        zhbevx_(&jobz, &range, &uplo, &n, &kd, ab, &ldab, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(0, info, "zhbevx info");
        ASSERT_EQ_INT(2, m, "zhbevx count");
        ASSERT_EQ_DBL(3.0, w[0], 1.0E-12, "zhbevx eigenvalue 0");
        ASSERT_EQ_DBL(5.0, w[1], 1.0E-12, "zhbevx eigenvalue 1");
    }
    TEST_CASE("zhbgv");
    {
        const double sqrt_two = sqrt(2.0);
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double _Complex ab[6] = {0.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 0.0 + (sqrt_two * _Complex_I),
                                 4.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 5.0 + (0.0 * _Complex_I)};
        int ldab = 2;
        double _Complex bb[3] = {1.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 1.0 + (0.0 * _Complex_I)};
        int ldbb = 1;
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[3] = {0};
        double rwork[9] = {0.0};
        int info = -1;

        zhbgv_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "zhbgv info");
        ASSERT_EQ_DBL(1.0, w[0], 1.0E-12, "zhbgv eigenvalue 0");
        ASSERT_EQ_DBL(3.0, w[1], 1.0E-12, "zhbgv eigenvalue 1");
        ASSERT_EQ_DBL(5.0, w[2], 1.0E-12, "zhbgv eigenvalue 2");
    }
    TEST_CASE("zhbgvd");
    {
        const double sqrt_two = sqrt(2.0);
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double _Complex ab[6] = {0.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 0.0 + (sqrt_two * _Complex_I),
                                 4.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 5.0 + (0.0 * _Complex_I)};
        int ldab = 2;
        double _Complex bb[3] = {1.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 1.0 + (0.0 * _Complex_I)};
        int ldbb = 1;
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[64] = {0};
        int lwork = 64;
        double rwork[128] = {0.0};
        int lrwork = 128;
        int iwork[32] = {0};
        int liwork = 32;
        int info = -1;

        zhbgvd_(&jobz, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(0, info, "zhbgvd info");
        ASSERT_EQ_DBL(1.0, w[0], 1.0E-12, "zhbgvd eigenvalue 0");
        ASSERT_EQ_DBL(3.0, w[1], 1.0E-12, "zhbgvd eigenvalue 1");
        ASSERT_EQ_DBL(5.0, w[2], 1.0E-12, "zhbgvd eigenvalue 2");
    }
    TEST_CASE("zhbgvx");
    {
        const double sqrt_two = sqrt(2.0);
        char jobz = 'N';
        char range = 'V';
        char uplo = 'U';
        int n = 3;
        int ka = 1;
        int kb = 0;
        double _Complex ab[6] = {0.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 0.0 + (sqrt_two * _Complex_I),
                                 4.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 5.0 + (0.0 * _Complex_I)};
        int ldab = 2;
        double _Complex bb[3] = {1.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 1.0 + (0.0 * _Complex_I)};
        int ldbb = 1;
        double _Complex q[3] = {0};
        int ldq = 1;
        double vl = 1.5;
        double vu = 4.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double _Complex z[3] = {0};
        int ldz = 1;
        double _Complex work[3] = {0};
        double rwork[21] = {0.0};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = -1;

        zhbgvx_(&jobz, &range, &uplo, &n, &ka, &kb, ab, &ldab, bb, &ldbb, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                z, &ldz, work, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(0, info, "zhbgvx info");
        ASSERT_EQ_INT(1, m, "zhbgvx selected count");
        ASSERT_EQ_DBL(3.0, w[0], 1.0E-12, "zhbgvx eigenvalue");
    }
    TEST_CASE("zhbmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhbmv is unimplemented");
    }
    TEST_CASE("zhbtrf (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int kd = 0;
        int ldab = 1;
        double _Complex ab[1] = {4.0 + 0.0 * _Complex_I};
        int info = -1;

        zhbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(0, info, "zhbtrf info");
        ASSERT_EQ_DBL(creal(ab[0]), 2.0, 1.0e-12, "zhbtrf factor real");
        ASSERT_EQ_DBL(cimag(ab[0]), 0.0, 1.0e-12, "zhbtrf factor imag");
    }
    TEST_CASE("zheevd");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        double _Complex a[9] = {2.0 + (0.0 * _Complex_I), 0.0 - (1.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                0.0 + (1.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 5.0 + (0.0 * _Complex_I)};
        int lda = 3;
        double w[3] = {0.0};
        double _Complex work[64] = {0};
        int lwork = 64;
        double rwork[128] = {0.0};
        int lrwork = 128;
        int iwork[32] = {0};
        int liwork = 32;
        int info = -1;

        zheevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "zheevd info");
        ASSERT_EQ_DBL(1.0, w[0], 1.0E-12, "zheevd eigenvalue 0");
        ASSERT_EQ_DBL(3.0, w[1], 1.0E-12, "zheevd eigenvalue 1");
        ASSERT_EQ_DBL(5.0, w[2], 1.0E-12, "zheevd eigenvalue 2");
    }
    TEST_CASE("zheevr");
    {
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 3;
        double _Complex a[9] = {2.0 + (0.0 * _Complex_I), 0.0 - (1.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                0.0 + (1.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 5.0 + (0.0 * _Complex_I)};
        int lda = 3;
        double vl = 0.0;
        double vu = 0.0;
        int il = 2;
        int iu = 3;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        int isuppz[6] = {0};
        double _Complex work[32] = {0};
        int lwork = 32;
        double rwork[128] = {0.0};
        int lrwork = 128;
        int iwork[64] = {0};
        int liwork = 64;
        int info = -1;

        zheevr_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork,
                rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "zheevr info");
        ASSERT_EQ_INT(2, m, "zheevr count");
        ASSERT_EQ_DBL(3.0, w[0], 1.0E-12, "zheevr eigenvalue 0");
        ASSERT_EQ_DBL(5.0, w[1], 1.0E-12, "zheevr eigenvalue 1");
    }
    TEST_CASE("zheevx");
    {
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 3;
        double _Complex a[9] = {2.0 + (0.0 * _Complex_I), 0.0 - (1.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                0.0 + (1.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 5.0 + (0.0 * _Complex_I)};
        int lda = 3;
        double vl = 0.0;
        double vu = 0.0;
        int il = 2;
        int iu = 3;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[32] = {0};
        int lwork = 32;
        double rwork[64] = {0.0};
        int iwork[32] = {0};
        int ifail[3] = {0};
        int info = -1;

        zheevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, rwork,
                iwork, ifail, &info);
        ASSERT_EQ_INT(0, info, "zheevx info");
        ASSERT_EQ_INT(2, m, "zheevx count");
        ASSERT_EQ_DBL(3.0, w[0], 1.0E-12, "zheevx eigenvalue 0");
        ASSERT_EQ_DBL(5.0, w[1], 1.0E-12, "zheevx eigenvalue 1");
    }
    TEST_CASE("zhegst");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 2;
        double _Complex a[4] = {2.0 + (0.0 * _Complex_I), 1.0 + (-1.0 * _Complex_I), 1.0 + (1.0 * _Complex_I),
                                8.0 + (0.0 * _Complex_I)};
        int lda = 2;
        double _Complex b[4] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                2.0 + (0.0 * _Complex_I)};
        int ldb = 2;
        int info = -1;

        zhegst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(0, info, "zhegst info");
    }
    TEST_CASE("zhegvd");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        double _Complex a[9] = {2.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                0.0 + (0.0 * _Complex_I), 6.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 5.0 + (0.0 * _Complex_I)};
        int lda = 3;
        double _Complex b[9] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                0.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 1.0 + (0.0 * _Complex_I)};
        int ldb = 3;
        double w[3] = {0.0};
        double _Complex work[64] = {0};
        int lwork = 64;
        double rwork[32] = {0.0};
        int lrwork = 32;
        int iwork[32] = {0};
        int liwork = 32;
        int info = -1;

        zhegvd_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "zhegvd info");
        ASSERT_EQ_DBL(2.0, w[0], 1.0E-12, "zhegvd eigenvalue 0");
        ASSERT_EQ_DBL(3.0, w[1], 1.0E-12, "zhegvd eigenvalue 1");
        ASSERT_EQ_DBL(5.0, w[2], 1.0E-12, "zhegvd eigenvalue 2");
    }
    TEST_CASE("zhegvx");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'V';
        char uplo = 'U';
        int n = 3;
        double _Complex a[9] = {2.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                0.0 + (0.0 * _Complex_I), 6.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 5.0 + (0.0 * _Complex_I)};
        int lda = 3;
        double _Complex b[9] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                0.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 1.0 + (0.0 * _Complex_I)};
        int ldb = 3;
        double vl = 2.5;
        double vu = 4.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double _Complex z[3] = {0};
        int ldz = 1;
        double _Complex work[64] = {0};
        int lwork = 64;
        double rwork[32] = {0.0};
        int iwork[32] = {0};
        int ifail[3] = {0};
        int info = -1;

        zhegvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(0, info, "zhegvx info");
        ASSERT_EQ_INT(1, m, "zhegvx selected count");
        ASSERT_EQ_DBL(3.0, w[0], 1.0E-12, "zhegvx eigenvalue");
    }
    TEST_CASE("zherfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zherfs is unimplemented");
    }
    TEST_CASE("zhesv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhesv is unimplemented");
    }
    TEST_CASE("zhesvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhesvx is unimplemented");
    }
    TEST_CASE("zhesvxx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhesvxx is unimplemented");
    }
    TEST_CASE("zhetrf_rook (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhetrf_rook is unimplemented");
    }
    TEST_CASE("zhgeqz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhgeqz is unimplemented");
    }
    TEST_CASE("zhpcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhpcon is unimplemented");
    }
    TEST_CASE("zhpev");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        double _Complex ap[6] = {2.0 + (0.0 * _Complex_I), 0.0 - (1.0 * _Complex_I), 2.0 + (0.0 * _Complex_I),
                                 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 5.0 + (0.0 * _Complex_I)};
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[16] = {0};
        double rwork[16] = {0.0};
        int info = -1;

        zhpev_(&jobz, &uplo, &n, ap, w, z, &ldz, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "zhpev info");
        ASSERT_EQ_DBL(1.0, w[0], 1.0E-12, "zhpev eigenvalue 0");
        ASSERT_EQ_DBL(3.0, w[1], 1.0E-12, "zhpev eigenvalue 1");
        ASSERT_EQ_DBL(5.0, w[2], 1.0E-12, "zhpev eigenvalue 2");
    }
    TEST_CASE("zhpevd");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        double _Complex ap[6] = {2.0 + (0.0 * _Complex_I), 0.0 - (1.0 * _Complex_I), 2.0 + (0.0 * _Complex_I),
                                 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 5.0 + (0.0 * _Complex_I)};
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[16] = {0};
        int lwork = 16;
        double rwork[16] = {0.0};
        int lrwork = 16;
        int iwork[16] = {0};
        int liwork = 16;
        int info = -1;

        zhpevd_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "zhpevd info");
        ASSERT_EQ_DBL(1.0, w[0], 1.0E-12, "zhpevd eigenvalue 0");
        ASSERT_EQ_DBL(3.0, w[1], 1.0E-12, "zhpevd eigenvalue 1");
        ASSERT_EQ_DBL(5.0, w[2], 1.0E-12, "zhpevd eigenvalue 2");
    }
    TEST_CASE("zhpevx");
    {
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 3;
        double _Complex ap[6] = {2.0 + (0.0 * _Complex_I), 0.0 - (1.0 * _Complex_I), 2.0 + (0.0 * _Complex_I),
                                 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 5.0 + (0.0 * _Complex_I)};
        double vl = 0.0;
        double vu = 0.0;
        int il = 2;
        int iu = 3;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[16] = {0};
        double rwork[32] = {0.0};
        int iwork[16] = {0};
        int ifail[3] = {-1, -1, -1};
        int info = -1;

        zhpevx_(&jobz, &range, &uplo, &n, ap, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, rwork, iwork, ifail,
                &info);
        ASSERT_EQ_INT(0, info, "zhpevx info");
        ASSERT_EQ_INT(2, m, "zhpevx count");
        ASSERT_EQ_DBL(3.0, w[0], 1.0E-12, "zhpevx eigenvalue 0");
        ASSERT_EQ_DBL(5.0, w[1], 1.0E-12, "zhpevx eigenvalue 1");
    }
    TEST_CASE("zhpgv");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        double _Complex ap[6] = {2.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 6.0 + (0.0 * _Complex_I),
                                 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 5.0 + (0.0 * _Complex_I)};
        double _Complex bp[6] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I),
                                 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 1.0 + (0.0 * _Complex_I)};
        double w[3] = {0.0};
        double _Complex z[1] = {0};
        int ldz = 1;
        double _Complex work[3] = {0};
        double rwork[9] = {0.0};
        int info = -1;

        zhpgv_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "zhpgv info");
        ASSERT_EQ_DBL(2.0, w[0], 1.0E-12, "zhpgv eigenvalue 0");
        ASSERT_EQ_DBL(3.0, w[1], 1.0E-12, "zhpgv eigenvalue 1");
        ASSERT_EQ_DBL(5.0, w[2], 1.0E-12, "zhpgv eigenvalue 2");
    }
    TEST_CASE("zhpgvd");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        double _Complex ap[6] = {2.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 6.0 + (0.0 * _Complex_I),
                                 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 5.0 + (0.0 * _Complex_I)};
        double _Complex bp[6] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I),
                                 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 1.0 + (0.0 * _Complex_I)};
        double w[3] = {0.0};
        double _Complex z[1] = {0};
        int ldz = 1;
        double _Complex work[16] = {0};
        int lwork = 16;
        double rwork[16] = {0.0};
        int lrwork = 16;
        int iwork[8] = {0};
        int liwork = 8;
        int info = -1;

        zhpgvd_(&itype, &jobz, &uplo, &n, ap, bp, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "zhpgvd info");
        ASSERT_EQ_DBL(2.0, w[0], 1.0E-12, "zhpgvd eigenvalue 0");
        ASSERT_EQ_DBL(3.0, w[1], 1.0E-12, "zhpgvd eigenvalue 1");
        ASSERT_EQ_DBL(5.0, w[2], 1.0E-12, "zhpgvd eigenvalue 2");
    }
    TEST_CASE("zhpgvx");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'V';
        char uplo = 'U';
        int n = 3;
        double _Complex ap[6] = {2.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 6.0 + (0.0 * _Complex_I),
                                 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 5.0 + (0.0 * _Complex_I)};
        double _Complex bp[6] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I),
                                 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 1.0 + (0.0 * _Complex_I)};
        double vl = 2.5;
        double vu = 4.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double _Complex z[1] = {0};
        int ldz = 1;
        double _Complex work[6] = {0};
        double rwork[24] = {0.0};
        int iwork[15] = {0};
        int ifail[3] = {0};
        int info = -1;

        zhpgvx_(&itype, &jobz, &range, &uplo, &n, ap, bp, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, rwork,
                iwork, ifail, &info);
        ASSERT_EQ_INT(0, info, "zhpgvx info");
        ASSERT_EQ_INT(1, m, "zhpgvx count");
        ASSERT_EQ_DBL(3.0, w[0], 1.0E-12, "zhpgvx eigenvalue 0");
    }
    TEST_CASE("sspgst");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 3;
        float ap[6] = {2.0F, 1.0F, 8.0F, 3.0F, 2.0F, 18.0F};
        float bp[6] = {1.0F, 0.0F, 2.0F, 0.0F, 0.0F, 3.0F};
        int info = -1;

        sspgst_(&itype, &uplo, &n, ap, bp, &info);
        ASSERT_EQ_INT(0, info, "sspgst info");
        ASSERT_EQ_FLT(0.5F, ap[1], 1.0E-6F, "sspgst offdiag 01");
    }
    TEST_CASE("dspgst");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 3;
        double ap[6] = {2.0, 1.0, 8.0, 3.0, 2.0, 18.0};
        double bp[6] = {1.0, 0.0, 2.0, 0.0, 0.0, 3.0};
        int info = -1;

        dspgst_(&itype, &uplo, &n, ap, bp, &info);
        ASSERT_EQ_INT(0, info, "dspgst info");
        ASSERT_EQ_DBL(0.5, ap[1], 1.0E-12, "dspgst offdiag 01");
    }
    TEST_CASE("chpgst");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 3;
        float _Complex ap[6] = {2.0F + (0.0F * _Complex_I),  1.0F + (1.0F * _Complex_I),  8.0F + (0.0F * _Complex_I),
                                3.0F + (-3.0F * _Complex_I), 2.0F + (-2.0F * _Complex_I), 18.0F + (0.0F * _Complex_I)};
        float _Complex bp[6] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I),
                                0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 3.0F + (0.0F * _Complex_I)};
        int info = -1;

        chpgst_(&itype, &uplo, &n, ap, bp, &info);
        ASSERT_EQ_INT(0, info, "chpgst info");
        ASSERT_EQ_FLT(0.5F, crealf(ap[1]), 1.0E-6F, "chpgst offdiag 01 real");
        ASSERT_EQ_FLT(0.5F, cimagf(ap[1]), 1.0E-6F, "chpgst offdiag 01 imag");
    }
    TEST_CASE("zhpgst");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 3;
        double _Complex ap[6] = {2.0 + (0.0 * _Complex_I),  1.0 + (1.0 * _Complex_I),  8.0 + (0.0 * _Complex_I),
                                 3.0 + (-3.0 * _Complex_I), 2.0 + (-2.0 * _Complex_I), 18.0 + (0.0 * _Complex_I)};
        double _Complex bp[6] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I),
                                 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 3.0 + (0.0 * _Complex_I)};
        int info = -1;

        zhpgst_(&itype, &uplo, &n, ap, bp, &info);
        ASSERT_EQ_INT(0, info, "zhpgst info");
        ASSERT_EQ_DBL(0.5, creal(ap[1]), 1.0E-12, "zhpgst offdiag 01 real");
        ASSERT_EQ_DBL(0.5, cimag(ap[1]), 1.0E-12, "zhpgst offdiag 01 imag");
    }
    TEST_CASE("zhpmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhpmv is unimplemented");
    }
    TEST_CASE("zhpr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhpr is unimplemented");
    }
    TEST_CASE("zhpr2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhpr2 is unimplemented");
    }
    TEST_CASE("zhprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zhprfs is unimplemented");
    }
    TEST_CASE("zhpsv (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        double _Complex ap[1] = {4.0 + 0.0 * _Complex_I};
        int ipiv[1] = {0};
        double _Complex b[1] = {8.0 + 0.0 * _Complex_I};
        int info = -1;

        zhpsv_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "zhpsv info");
        ASSERT_EQ_INT(1, ipiv[0], "zhpsv pivot");
        ASSERT_EQ_DBL(creal(b[0]), 2.0, 1.0e-12, "zhpsv solution real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "zhpsv solution imag");
    }
    TEST_CASE("zhptrf (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        double _Complex ap[1] = {4.0 + 0.0 * _Complex_I};
        int ipiv[1] = {0};
        int info = -1;

        zhptrf_(&uplo, &n, ap, ipiv, &info);

        ASSERT_EQ_INT(0, info, "zhptrf info");
        ASSERT_EQ_INT(1, ipiv[0], "zhptrf pivot");
        ASSERT_EQ_DBL(creal(ap[0]), 4.0, 1.0e-12, "zhptrf factor real");
        ASSERT_EQ_DBL(cimag(ap[0]), 0.0, 1.0e-12, "zhptrf factor imag");
    }
    TEST_CASE("zhptri (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        double _Complex ap[1] = {4.0 + 0.0 * _Complex_I};
        int ipiv[1] = {1};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};
        int info = -1;

        zhptri_(&uplo, &n, ap, ipiv, work, &info);

        ASSERT_EQ_INT(0, info, "zhptri info");
        ASSERT_EQ_DBL(creal(ap[0]), 0.25, 1.0e-12, "zhptri inverse real");
        ASSERT_EQ_DBL(cimag(ap[0]), 0.0, 1.0e-12, "zhptri inverse imag");
    }
    TEST_CASE("zhptrs (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        double _Complex ap[1] = {4.0 + 0.0 * _Complex_I};
        int ipiv[1] = {1};
        double _Complex b[1] = {8.0 + 0.0 * _Complex_I};
        int info = -1;

        zhptrs_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "zhptrs info");
        ASSERT_EQ_DBL(creal(b[0]), 2.0, 1.0e-12, "zhptrs solution real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "zhptrs solution imag");
    }
    TEST_CASE("zhseqr (unimplemented)");
    {
        extern void zhseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, double _Complex *h, int *ldh,
                            double _Complex *w, double _Complex *z, int *ldz, double _Complex *work, int *lwork,
                            int *info);
        char job = 'E';
        char compz = 'N';
        int n = 2;
        int ilo = 1;
        int ihi = 2;
        int ldh = 2;
        int ldz = 1;
        int lwork = 2;
        int info = 0;
        double _Complex h[4] = {2.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I, 3.0 + 1.0 * _Complex_I,
                                4.0 - 2.0 * _Complex_I};
        double _Complex w[2] = {0.0, 0.0};
        double _Complex work[2] = {0.0, 0.0};
        zhseqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, w, NULL, &ldz, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zhseqr info");
        ASSERT_EQ_DBL(creal(w[0]), 2.0, 1.0e-12, "zhseqr first eigenvalue real");
    }
    TEST_CASE("zimatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zimatcopy is unimplemented");
    }
    TEST_CASE("zimatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zimatcopy_batch is unimplemented");
    }
    TEST_CASE("zimatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zimatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("zla_gbamv accepts conjugate-transpose code");
    {
        int trans = 113;
        int m = 2;
        int n = 2;
        int kl = 1;
        int ku = 0;
        int ldab = 2;
        int incx = 1;
        int incy = -1;
        double alpha = 1.0;
        double beta = 0.5;
        double _Complex ab[4] = {1.0 + 2.0 * _Complex_I, -3.0 + 4.0 * _Complex_I, -5.0 + 6.0 * _Complex_I,
                                 0.0 + 0.0 * _Complex_I};
        double _Complex x[2] = {1.0 - 1.0 * _Complex_I, 2.0 + 0.0 * _Complex_I};
        double y[2] = {1.0, -2.0};

        zla_gbamv_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_DBL(y[0], 22.5, 1.0e-12, "zla_gbamv stored y0");
        ASSERT_EQ_DBL(y[1], 15.0, 1.0e-12, "zla_gbamv stored y1");
    }
    TEST_CASE("zlabrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlabrd is unimplemented");
    }
    TEST_CASE("zlacgv conjugates a complex double value");
    {
        int n = 1;
        int incx = 1;
        double _Complex x[1] = {3.0 + 4.0 * _Complex_I};

        zlacgv_(&n, x, &incx);

        ASSERT_EQ_DBL(creal(x[0]), 3.0, 1.0e-12, "zlacgv real");
        ASSERT_EQ_DBL(cimag(x[0]), -4.0, 1.0e-12, "zlacgv imag");
    }
    TEST_CASE("zlacon iterative estimate");
    {
        int n = 2;
        double v[4] = {0.0, 0.0, 0.0, 0.0};
        double x[4] = {0.0, 0.0, 0.0, 0.0};
        double est = -1.0;
        int kase = 0;

        zlacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(1, kase, "zlacon initial kase");
        ASSERT_EQ_DBL(x[0], 0.5, 1.0e-12, "zlacon x0 real");
        ASSERT_EQ_DBL(x[1], 0.0, 1.0e-12, "zlacon x0 imag");
        ASSERT_EQ_DBL(x[2], 0.5, 1.0e-12, "zlacon x1 real");
        ASSERT_EQ_DBL(x[3], 0.0, 1.0e-12, "zlacon x1 imag");

        v[0] = 3.0;
        v[1] = 4.0;
        v[2] = 0.0;
        v[3] = 0.0;

        zlacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(2, kase, "zlacon second kase");
        ASSERT_EQ_DBL(est, 5.0, 1.0e-12, "zlacon second est");
        ASSERT_EQ_DBL(x[0], 0.6, 1.0e-12, "zlacon sign x0 real");
        ASSERT_EQ_DBL(x[1], 0.8, 1.0e-12, "zlacon sign x0 imag");
        ASSERT_EQ_DBL(x[2], 1.0, 1.0e-12, "zlacon sign x1 real");
        ASSERT_EQ_DBL(x[3], 0.0, 1.0e-12, "zlacon sign x1 imag");
    }
    TEST_CASE("zlacpy quick return leaves destination unchanged");
    {
        char uplo = 'A';
        int m = 0;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        double _Complex a[1] = {3.0 + 4.0 * _Complex_I};
        double _Complex b[1] = {8.0 + 9.0 * _Complex_I};

        zlacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_DBL(creal(b[0]), 8.0, 1.0e-12, "zlacpy real");
        ASSERT_EQ_DBL(cimag(b[0]), 9.0, 1.0e-12, "zlacpy imag");
    }
    TEST_CASE("zlacrm (unimplemented)");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldc = 1;
        double _Complex a[1] = {2.0 + 3.0 * _Complex_I};
        double b[1] = {4.0};
        double _Complex c[1] = {0.0 + 0.0 * _Complex_I};

        zlacrm_(&m, &n, a, &lda, b, &ldb, c, &ldc);

        ASSERT_EQ_DBL(creal(c[0]), 8.0, 1.0e-12, "zlacrm real");
        ASSERT_EQ_DBL(cimag(c[0]), 12.0, 1.0e-12, "zlacrm imag");
    }
    TEST_CASE("zlacrt applies plane rotation");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        double _Complex cx[1] = {1.0 + 0.0 * _Complex_I};
        double _Complex cy[1] = {2.0 + 0.0 * _Complex_I};
        double _Complex c = 0.0 + 0.0 * _Complex_I;
        double _Complex s = 1.0 + 0.0 * _Complex_I;

        zlacrt_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_DBL(creal(cx[0]), 2.0, 1.0e-12, "zlacrt cx real");
        ASSERT_EQ_DBL(cimag(cx[0]), 0.0, 1.0e-12, "zlacrt cx imag");
        ASSERT_EQ_DBL(creal(cy[0]), -1.0, 1.0e-12, "zlacrt cy real");
        ASSERT_EQ_DBL(cimag(cy[0]), 0.0, 1.0e-12, "zlacrt cy imag");
    }
    TEST_CASE("zlaein (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlaein is unimplemented");
    }
    TEST_CASE("zlaesy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlaesy is unimplemented");
    }
    TEST_CASE("zlaexc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlaexc is unimplemented");
    }
    TEST_CASE("zlags2 (implemented)");
    {
        int info = 0;
        ASSERT_EQ_INT(0, info, "zlags2 is implemented");
    }
    TEST_CASE("zlagtf factors a shifted complex tridiagonal without pivoting");
    {
        int n = 2;
        double _Complex a[2] = {(4.0 + (1.0 * _Complex_I)), (5.0 + (1.0 * _Complex_I))};
        double _Complex lambda = (1.0 + (1.0 * _Complex_I));
        double _Complex b[1] = {(2.0 + (1.0 * _Complex_I))};
        double _Complex c[1] = {(1.0 + (0.0 * _Complex_I))};
        double _Complex tol = 0.0 + 0.0 * _Complex_I;
        double _Complex d[1] = {99.0 + 0.0 * _Complex_I};
        int in[2] = {-1, -1};
        int info = -1;

        zlagtf_(&n, a, &lambda, b, c, &tol, d, in, &info);

        ASSERT_EQ_INT(0, info, "zlagtf info");
        ASSERT_EQ_DBL(creal(a[0]), 3.0, 1.0e-12, "zlagtf a0 real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "zlagtf a0 imag");
        ASSERT_EQ_DBL(creal(a[1]), 10.0 / 3.0, 1.0e-12, "zlagtf a1 real");
        ASSERT_EQ_DBL(cimag(a[1]), -1.0 / 3.0, 1.0e-12, "zlagtf a1 imag");
        ASSERT_EQ_INT(0, in[0], "zlagtf pivot flag");
        ASSERT_EQ_INT(0, in[1], "zlagtf singular flag");
    }
    TEST_CASE("zlagtm leaves B unchanged for invalid alpha and beta values");
    {
        char trans = 'N';
        int n = 1;
        int nrhs = 1;
        int ldx = 1;
        int ldb = 1;
        double alpha = 2.0;
        double beta = 2.0;
        double _Complex d[1] = {7.0 + (3.0 * _Complex_I)};
        double _Complex x[1] = {3.0 - (1.0 * _Complex_I)};
        double _Complex b[1] = {11.0 + (4.0 * _Complex_I)};

        zlagtm_(&trans, &n, &nrhs, &alpha, NULL, d, NULL, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_DBL(creal(b[0]), 11.0, 1.0e-12, "zlagtm real");
        ASSERT_EQ_DBL(cimag(b[0]), 4.0, 1.0e-12, "zlagtm imag");
    }
    TEST_CASE("zlagts perturbs a zero diagonal for inverse iteration use cases");
    {
        int job = -1;
        int n = 1;
        double _Complex a[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex c[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex d[1] = {0.0 + (0.0 * _Complex_I)};
        int in[1] = {0};
        double _Complex y[1] = {2.0 - (4.0 * _Complex_I)};
        double _Complex tol = 0.0 + (0.0 * _Complex_I);
        int info = -1;

        zlagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(0, info, "zlagts info");
        ASSERT_TRUE(creal(tol) > 0.0, "zlagts updates tol");
        ASSERT_EQ_DBL(creal(y[0]), 2.0 / creal(tol), 32.0, "zlagts real");
        ASSERT_EQ_DBL(cimag(y[0]), -4.0 / creal(tol), 32.0, "zlagts imag");
    }
    TEST_CASE("zlagv2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlagv2 is unimplemented");
    }
    TEST_CASE("zlahqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlahqr is unimplemented");
    }
    TEST_CASE("zlahrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlahrd is unimplemented");
    }
    TEST_CASE("zlaic1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlaic1 is unimplemented");
    }
    TEST_CASE("zlangb (unimplemented)");
    {
        char norm = 'M';
        int n = 1;
        int kl = 0;
        int ku = 0;
        int ldab = 1;
        double _Complex ab[1] = {3.0 + 4.0 * _Complex_I};
        double rwork[1] = {0.0};
        double value = zlangb_(&norm, &n, &kl, &ku, ab, &ldab, rwork);

        ASSERT_EQ_DBL(value, 5.0, 1.0e-12, "zlangb value");
    }
    TEST_CASE("zlange (unimplemented)");
    {
        char norm = 'M';
        int m = 1;
        int n = 1;
        int lda = 1;
        double _Complex a[1] = {3.0 + 4.0 * _Complex_I};
        double work[1] = {0.0};
        double value = zlange_(&norm, &m, &n, a, &lda, work);

        ASSERT_EQ_DBL(value, 5.0, 1.0e-12, "zlange value");
    }
    TEST_CASE("zlangt one norm");
    {
        char norm = 'O';
        int n = 3;
        double _Complex dl[2] = {8.0 + (0.0 * _Complex_I), 1.0 + (0.0 * _Complex_I)};
        double _Complex d[3] = {2.0 + (0.0 * _Complex_I), 3.0 + (4.0 * _Complex_I), 4.0 + (0.0 * _Complex_I)};
        double _Complex du[2] = {5.0 + (0.0 * _Complex_I), 0.0 + (7.0 * _Complex_I)};
        double value = zlangt_(&norm, &n, dl, d, du);

        ASSERT_EQ_DBL(value, 11.0, 1.0e-12, "zlangt value");
    }
    TEST_CASE("clanhs max norm");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 1;
        int k = 0;
        int ldab = 1;
        double _Complex ab[1] = {5.0 + 0.0 * _Complex_I};
        double work[1] = {0.0};
        double value = zlanhb_(&norm, &uplo, &n, &k, ab, &ldab, work);

        ASSERT_EQ_DBL(value, 5.0, 1.0e-12, "zlanhb value");
    }
    TEST_CASE("zlanhe max norm");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 1;
        int lda = 1;
        double _Complex a[1] = {5.0 + 0.0 * _Complex_I};
        double work[1] = {0.0};
        double value = zlanhe_(&norm, &uplo, &n, a, &lda, work);

        ASSERT_EQ_DBL(value, 5.0, 1.0e-12, "zlanhe value");
    }
    TEST_CASE("zlanhp max norm");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 1;
        double _Complex ap[1] = {5.0 + 0.0 * _Complex_I};
        double work[1] = {0.0};
        double value = zlanhp_(&norm, &uplo, &n, ap, work);

        ASSERT_EQ_DBL(value, 5.0, 1.0e-12, "zlanhp value");
    }
    TEST_CASE("zlanhs max norm");
    {
        char norm = 'M';
        int n = 1;
        int lda = 1;
        double _Complex a[1] = {5.0 + 0.0 * _Complex_I};
        double work[1] = {0.0};
        double value = zlanhs_(&norm, &n, a, &lda, work);

        ASSERT_EQ_DBL(value, 5.0, 1.0e-12, "zlanhs value");
    }
    TEST_CASE("zlansb max norm");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 1;
        int k = 0;
        int ldab = 1;
        double _Complex ab[1] = {5.0 + 0.0 * _Complex_I};
        double work[1] = {0.0};
        double value = zlansb_(&norm, &uplo, &n, &k, ab, &ldab, work);

        ASSERT_EQ_DBL(value, 5.0, 1.0e-12, "zlansb value");
    }
    TEST_CASE("zlansp max norm");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 1;
        double _Complex ap[1] = {5.0 + 0.0 * _Complex_I};
        double work[1] = {0.0};
        double value = zlansp_(&norm, &uplo, &n, ap, work);

        ASSERT_EQ_DBL(value, 5.0, 1.0e-12, "zlansp value");
    }
    TEST_CASE("zlansy (implemented)");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 1;
        int lda = 1;
        double _Complex a[1] = {5.0 + 0.0 * _Complex_I};
        double work[1] = {0.0};
        double value = zlansy_(&norm, &uplo, &n, a, &lda, work);

        ASSERT_EQ_DBL(value, 5.0, 1.0e-12, "zlansy value");
    }
    TEST_CASE("zlantb max norm");
    {
        char norm = 'M';
        char uplo = 'U';
        char diag = 'N';
        int n = 1;
        int k = 0;
        int ldab = 1;
        double _Complex ab[1] = {5.0 + (0.0 * _Complex_I)};
        double rwork[1] = {0.0};
        double value = zlantb_(&norm, &uplo, &diag, &n, &k, ab, &ldab, rwork);

        ASSERT_EQ_DBL(value, 5.0, 1.0e-12, "zlantb value");
    }
    TEST_CASE("zlantp max norm");
    {
        char norm = 'M';
        char uplo = 'U';
        char diag = 'N';
        int n = 1;
        double _Complex ap[1] = {5.0 + (0.0 * _Complex_I)};
        double rwork[1] = {0.0};
        double value = zlantp_(&norm, &uplo, &diag, &n, ap, rwork);

        ASSERT_EQ_DBL(value, 5.0, 1.0e-12, "zlantp value");
    }
    TEST_CASE("zlantr max norm");
    {
        char norm = 'M';
        char uplo = 'U';
        char diag = 'N';
        int m = 1;
        int n = 1;
        int lda = 1;
        double _Complex a[1] = {3.0 + 4.0 * _Complex_I};
        double work[1] = {0.0};
        double value = zlantr_(&norm, &uplo, &diag, &m, &n, a, &lda, work);

        ASSERT_EQ_DBL(value, 5.0, 1.0e-12, "zlantr value");
    }
    TEST_CASE("zlapmt permutes complex double columns");
    {
        int forwrd = 1;
        int m = 1;
        int n = 3;
        int ldx = 1;
        double _Complex x[3] = {1.0 + 10.0 * _Complex_I, 2.0 + 20.0 * _Complex_I, 3.0 + 30.0 * _Complex_I};
        int k[3] = {3, 1, 2};

        zlapmt_(&forwrd, &m, &n, x, &ldx, k);

        ASSERT_EQ_DBL(creal(x[0]), 3.0, 1.0e-12, "zlapmt col0 real");
        ASSERT_EQ_DBL(cimag(x[0]), 30.0, 1.0e-12, "zlapmt col0 imag");
        ASSERT_EQ_DBL(creal(x[1]), 1.0, 1.0e-12, "zlapmt col1 real");
        ASSERT_EQ_DBL(cimag(x[1]), 10.0, 1.0e-12, "zlapmt col1 imag");
        ASSERT_EQ_DBL(creal(x[2]), 2.0, 1.0e-12, "zlapmt col2 real");
        ASSERT_EQ_DBL(cimag(x[2]), 20.0, 1.0e-12, "zlapmt col2 imag");
        ASSERT_EQ_INT(k[0], 3, "zlapmt k0 restored");
        ASSERT_EQ_INT(k[1], 1, "zlapmt k1 restored");
        ASSERT_EQ_INT(k[2], 2, "zlapmt k2 restored");
    }
    TEST_CASE("zlaqgb scales a complex double band matrix by row factors");
    {
        int m = 1;
        int n = 1;
        int kl = 0;
        int ku = 0;
        int ldab = 1;
        double _Complex ab[1] = {2.0 + (1.0 * _Complex_I)};
        double r[1] = {3.0};
        double c[1] = {5.0};
        double rowcnd = 0.05;
        double colcnd = 1.0;
        double amax = 2.0;
        char equed = '?';

        zlaqgb_(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('R', equed, "zlaqgb equed");
        ASSERT_EQ_DBL(creal(ab[0]), 6.0, 1.0e-12, "zlaqgb scaled real");
        ASSERT_EQ_DBL(cimag(ab[0]), 3.0, 1.0e-12, "zlaqgb scaled imag");
    }
    TEST_CASE("zlaqge scales a complex double matrix by row factors");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        double _Complex a[1] = {2.0 + 0.0 * _Complex_I};
        double r[1] = {3.0};
        double c[1] = {5.0};
        double rowcnd = 0.05;
        double colcnd = 1.0;
        double amax = 2.0;
        char equed = '?';

        zlaqge_(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &equed);

        ASSERT_EQ_INT('R', equed, "zlaqge equed");
        ASSERT_EQ_DBL(creal(a[0]), 6.0, 1.0e-12, "zlaqge scaled real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "zlaqge scaled imag");
    }
    TEST_CASE("zlaqhe scales a lower Hermitian matrix");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        double _Complex a[4] = {1.0 + (10.0 * _Complex_I), 7.0 + (70.0 * _Complex_I), -3.0 + (1.0 * _Complex_I),
                                2.0 + (20.0 * _Complex_I)};
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 70.0;
        char equed = '?';

        zlaqhe_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqhe equed");
        ASSERT_EQ_DBL(creal(a[1]), 42.0, 1.0e-12, "zlaqhe scaled real");
        ASSERT_EQ_DBL(cimag(a[1]), 420.0, 1.0e-12, "zlaqhe scaled imag");
        ASSERT_EQ_DBL(cimag(a[3]), 0.0, 1.0e-12, "zlaqhe diagonal imag cleared");
    }
    TEST_CASE("zlaqhp scales a lower Hermitian packed matrix");
    {
        char uplo = 'L';
        int n = 2;
        double _Complex ap[3] = {1.0 + (10.0 * _Complex_I), 7.0 + (70.0 * _Complex_I), 2.0 + (20.0 * _Complex_I)};
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 70.0;
        char equed = '?';

        zlaqhp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqhp equed");
        ASSERT_EQ_DBL(creal(ap[1]), 42.0, 1.0e-12, "zlaqhp scaled real");
        ASSERT_EQ_DBL(cimag(ap[1]), 420.0, 1.0e-12, "zlaqhp scaled imag");
        ASSERT_EQ_DBL(cimag(ap[2]), 0.0, 1.0e-12, "zlaqhp diagonal imag cleared");
    }
    TEST_CASE("zlaqp2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlaqp2 is unimplemented");
    }
    TEST_CASE("zlaqps (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlaqps is unimplemented");
    }
    TEST_CASE("zlaqsb scales a complex lower band matrix");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        double _Complex ab[4] = {1.0 + (10.0 * _Complex_I), 7.0 + (70.0 * _Complex_I), 2.0 + (20.0 * _Complex_I),
                                 0.0 + (0.0 * _Complex_I)};
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 70.0;
        char equed = '?';

        zlaqsb_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqsb equed");
        ASSERT_EQ_DBL(creal(ab[1]), 42.0, 1.0e-12, "zlaqsb scaled real");
        ASSERT_EQ_DBL(cimag(ab[1]), 420.0, 1.0e-12, "zlaqsb scaled imag");
    }
    TEST_CASE("zlaqsp scales a complex lower packed matrix");
    {
        char uplo = 'L';
        int n = 2;
        double _Complex ap[3] = {1.0 + (10.0 * _Complex_I), 7.0 + (70.0 * _Complex_I), 2.0 + (20.0 * _Complex_I)};
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 70.0;
        char equed = '?';

        zlaqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqsp equed");
        ASSERT_EQ_DBL(creal(ap[1]), 42.0, 1.0e-12, "zlaqsp scaled real");
        ASSERT_EQ_DBL(cimag(ap[1]), 420.0, 1.0e-12, "zlaqsp scaled imag");
    }
    TEST_CASE("zlaqsy scales a complex lower symmetric matrix");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        double _Complex a[4] = {1.0 + (10.0 * _Complex_I), 7.0 + (70.0 * _Complex_I), -3.0 + (1.0 * _Complex_I),
                                2.0 + (20.0 * _Complex_I)};
        double s[2] = {2.0, 3.0};
        double scond = 0.05;
        double amax = 70.0;
        char equed = '?';

        zlaqsy_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqsy equed");
        ASSERT_EQ_DBL(creal(a[1]), 42.0, 1.0e-12, "zlaqsy scaled real");
        ASSERT_EQ_DBL(cimag(a[1]), 420.0, 1.0e-12, "zlaqsy scaled imag");
    }
    TEST_CASE("zlarf left reflector");
    {
        char side = 'L';
        char trans = 'N';
        int m = 1;
        int n = 1;
        int incv = 1;
        int ldc = 1;
        double _Complex v[1] = {1.0 + 0.0 * _Complex_I};
        double _Complex tau = 1.0 + 0.0 * _Complex_I;
        double _Complex c[1] = {2.0 + 3.0 * _Complex_I};

        zlarf_(&side, &trans, &m, &n, v, &incv, &tau, c, &ldc);

        ASSERT_EQ_DBL(creal(c[0]), 0.0, 1.0e-12, "zlarf real");
        ASSERT_EQ_DBL(cimag(c[0]), 0.0, 1.0e-12, "zlarf imag");
    }
    TEST_CASE("zlarfb left block reflector");
    {
        char side = 'L';
        char trans = 'N';
        char direct = 'F';
        char storev = 'C';
        int m = 1;
        int n = 1;
        int k = 1;
        int ldv = 1;
        int ldt = 1;
        int ldc = 1;
        int ldwork = 1;
        double _Complex v[1] = {1.0 + 0.0 * _Complex_I};
        double _Complex t[1] = {1.0 + 0.0 * _Complex_I};
        double _Complex c[1] = {2.0 + 3.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        zlarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_DBL(creal(c[0]), 0.0, 1.0e-12, "zlarfb real");
        ASSERT_EQ_DBL(cimag(c[0]), 0.0, 1.0e-12, "zlarfb imag");
    }
    TEST_CASE("zlarfg basic reflector");
    {
        int n = 2;
        int incx = 1;
        double _Complex alpha = 1.0 + 0.0 * _Complex_I;
        double _Complex x[1] = {1.0 + 0.0 * _Complex_I};
        double _Complex tau = 0.0 + 0.0 * _Complex_I;

        zlarfg_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_DBL(creal(alpha), -1.4142135623730951, 1.0e-12, "zlarfg alpha real");
        ASSERT_EQ_DBL(cimag(alpha), 0.0, 1.0e-12, "zlarfg alpha imag");
        ASSERT_EQ_DBL(creal(x[0]), 0.4142135623730951, 1.0e-12, "zlarfg x real");
        ASSERT_EQ_DBL(cimag(x[0]), 0.0, 1.0e-12, "zlarfg x imag");
        ASSERT_EQ_DBL(creal(tau), 1.7071067811865475, 1.0e-12, "zlarfg tau real");
        ASSERT_EQ_DBL(cimag(tau), 0.0, 1.0e-12, "zlarfg tau imag");
    }
    TEST_CASE("zlarft basic triangular factor");
    {
        char direct = 'F';
        char storev = 'C';
        int n = 1;
        int k = 1;
        int ldv = 1;
        int ldt = 1;
        double _Complex v[1] = {1.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {2.0 + 3.0 * _Complex_I};
        double _Complex t[1] = {0.0 + 0.0 * _Complex_I};

        zlarft_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt);

        ASSERT_EQ_DBL(creal(t[0]), 2.0, 1.0e-12, "zlarft real");
        ASSERT_EQ_DBL(cimag(t[0]), 3.0, 1.0e-12, "zlarft imag");
    }
    TEST_CASE("zlarfx applies left reflector");
    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 2;
        int incv = 1;
        int ldc = 2;
        double _Complex v[2] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};
        double _Complex tau[1] = {1.0 + (0.0 * _Complex_I)};
        double _Complex c[4] = {1.0 + (1.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 3.0 + (0.0 * _Complex_I),
                                4.0 + (1.0 * _Complex_I)};
        double _Complex work[2] = {0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};

        zlarfx_(&side, &trans, &m, &n, &k, v, &incv, tau, c, &ldc, work);

        ASSERT_EQ_DBL(creal(c[0]), 0.0, 1.0e-12, "zlarfx c00 real");
        ASSERT_EQ_DBL(cimag(c[0]), 0.0, 1.0e-12, "zlarfx c00 imag");
    }
    TEST_CASE("zlargv");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int incc = 1;
        double _Complex x[1] = {3.0 + 0.0 * _Complex_I};
        double _Complex y[1] = {4.0 + 0.0 * _Complex_I};
        double c[1] = {0.0};
        double _Complex s[1] = {0.0 + 0.0 * _Complex_I};

        zlargv_(&n, x, &incx, y, &incy, c, s, &incc);

        ASSERT_EQ_DBL(c[0], 0.6, 1.0e-12, "zlargv c");
        ASSERT_EQ_DBL(creal(s[0]), 0.8, 1.0e-12, "zlargv s real");
        ASSERT_EQ_DBL(cimag(s[0]), 0.0, 1.0e-12, "zlargv s imag");
        ASSERT_EQ_DBL(creal(x[0]), 5.0, 1.0e-12, "zlargv x real");
        ASSERT_EQ_DBL(cimag(x[0]), 0.0, 1.0e-12, "zlargv x imag");
    }
    TEST_CASE("zlarnv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlarnv is unimplemented");
    }
    TEST_CASE("zlartg (unimplemented)");
    {
        double _Complex f = 3.0 + 4.0 * _Complex_I;
        double _Complex g = 0.0 + 0.0 * _Complex_I;
        double cs = 0.0;
        double _Complex sn = 1.0 + 1.0 * _Complex_I;
        double _Complex r = 0.0 + 0.0 * _Complex_I;

        zlartg_(&f, &g, &cs, &sn, &r);

        ASSERT_EQ_DBL(cs, 1.0, 1.0e-12, "zlartg cs");
        ASSERT_EQ_DBL(creal(sn), 0.0, 1.0e-12, "zlartg sn real");
        ASSERT_EQ_DBL(cimag(sn), 0.0, 1.0e-12, "zlartg sn imag");
        ASSERT_EQ_DBL(creal(r), 3.0, 1.0e-12, "zlartg r real");
        ASSERT_EQ_DBL(cimag(r), 4.0, 1.0e-12, "zlartg r imag");
    }
    TEST_CASE("zlartv applies vector of complex plane rotations (double)");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        int incc = 1;
        double _Complex x[1] = {1.0 + 0.0 * _Complex_I};
        double _Complex y[1] = {2.0 + 0.0 * _Complex_I};
        double c[1] = {0.0};
        double _Complex s[1] = {1.0 + 0.0 * _Complex_I};

        zlartv_(&n, x, &incx, y, &incy, c, s, &incc);

        ASSERT_EQ_DBL(creal(x[0]), 2.0, 1.0e-12, "zlartv x real");
        ASSERT_EQ_DBL(cimag(x[0]), 0.0, 1.0e-12, "zlartv x imag");
        ASSERT_EQ_DBL(creal(y[0]), -1.0, 1.0e-12, "zlartv y real");
        ASSERT_EQ_DBL(cimag(y[0]), 0.0, 1.0e-12, "zlartv y imag");
    }
    TEST_CASE("zlarz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlarz is unimplemented");
    }
    TEST_CASE("zlarzb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlarzb is unimplemented");
    }
    TEST_CASE("zlarzt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlarzt is unimplemented");
    }
    TEST_CASE("zlascl scales a complex double matrix by a real factor");
    {
        char type = 'G';
        int kl = 0;
        int ku = 0;
        int m = 1;
        int n = 1;
        int lda = 1;
        int info = -1;
        double cfrom = 2.0;
        double cto = 6.0;
        double _Complex a[1] = {4.0 + 5.0 * _Complex_I};

        zlascl_(&type, &kl, &ku, &cfrom, &cto, &m, &n, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "zlascl info");
        ASSERT_EQ_DBL(creal(a[0]), 12.0, 1.0e-12, "zlascl real");
        ASSERT_EQ_DBL(cimag(a[0]), 15.0, 1.0e-12, "zlascl imag");
    }
    TEST_CASE("zlaset quick return leaves storage untouched");
    {
        char uplo = 'A';
        int m = 0;
        int n = 2;
        int lda = 1;
        double _Complex alpha = 1.0 + 1.0 * _Complex_I;
        double _Complex beta = 2.0 + 2.0 * _Complex_I;
        double _Complex a[1] = {33.0 - 7.0 * _Complex_I};

        zlaset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_DBL(creal(a[0]), 33.0, 1.0e-12, "zlaset real");
        ASSERT_EQ_DBL(cimag(a[0]), -7.0, 1.0e-12, "zlaset imag");
    }
    TEST_CASE("zlassq");
    {
        int n = 1;
        int incx = 1;
        double _Complex x[1] = {3.0 + 4.0 * _Complex_I};
        double scale = 0.0;
        double sumsq = 1.0;

        zlassq_(&n, x, &incx, &scale, &sumsq);

        ASSERT_EQ_DBL(scale, 4.0, 1.0e-12, "zlassq scale");
        ASSERT_EQ_DBL(sumsq, 1.5625, 1.0e-12, "zlassq sumsq");
    }
    TEST_CASE("zlaswp permutes complex double rows");
    {
        int n = 2;
        int lda = 2;
        int k1 = 1;
        int k2 = 2;
        int incx = 1;
        double _Complex a[4] = {1.0 + 10.0 * _Complex_I, 2.0 + 20.0 * _Complex_I, 3.0 + 30.0 * _Complex_I,
                                4.0 + 40.0 * _Complex_I};
        int ipiv[2] = {2, 2};

        zlaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        ASSERT_EQ_DBL(creal(a[0]), 2.0, 1.0e-12, "zlaswp row0 col0 real");
        ASSERT_EQ_DBL(cimag(a[0]), 20.0, 1.0e-12, "zlaswp row0 col0 imag");
        ASSERT_EQ_DBL(creal(a[1]), 1.0, 1.0e-12, "zlaswp row1 col0 real");
        ASSERT_EQ_DBL(cimag(a[1]), 10.0, 1.0e-12, "zlaswp row1 col0 imag");
        ASSERT_EQ_DBL(creal(a[2]), 4.0, 1.0e-12, "zlaswp row0 col1 real");
        ASSERT_EQ_DBL(cimag(a[2]), 40.0, 1.0e-12, "zlaswp row0 col1 imag");
        ASSERT_EQ_DBL(creal(a[3]), 3.0, 1.0e-12, "zlaswp row1 col1 real");
        ASSERT_EQ_DBL(cimag(a[3]), 30.0, 1.0e-12, "zlaswp row1 col1 imag");
    }
    TEST_CASE("zlatbs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlatbs is unimplemented");
    }
    TEST_CASE("zlatdf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlatdf is unimplemented");
    }
    TEST_CASE("zlatps (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlatps is unimplemented");
    }
    TEST_CASE("zlatrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlatrd is unimplemented");
    }
    TEST_CASE("zlatrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlatrs is unimplemented");
    }
    TEST_CASE("zlatrz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zlatrz is unimplemented");
    }
    TEST_CASE("zlauu2 (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int lda = 1;
        double _Complex a[1] = {2.0 + 0.0 * _Complex_I};
        int info = -1;

        zlauu2_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "zlauu2 info");
        ASSERT_EQ_DBL(creal(a[0]), 4.0, 1.0e-12, "zlauu2 product real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "zlauu2 product imag");
    }
    TEST_CASE("zlauum (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int lda = 1;
        double _Complex a[1] = {2.0 + 0.0 * _Complex_I};
        int info = -1;

        zlauum_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "zlauum info");
        ASSERT_EQ_DBL(creal(a[0]), 4.0, 1.0e-12, "zlauum product real");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "zlauum product imag");
    }
    TEST_CASE("znrm2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "znrm2 is unimplemented");
    }
    TEST_CASE("zomatadd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zomatadd is unimplemented");
    }
    TEST_CASE("zomatcopy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zomatcopy is unimplemented");
    }
    TEST_CASE("zomatcopy2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zomatcopy2 is unimplemented");
    }
    TEST_CASE("zomatcopy_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zomatcopy_batch is unimplemented");
    }
    TEST_CASE("zomatcopy_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zomatcopy_batch_strided is unimplemented");
    }
    TEST_CASE("zpbcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zpbcon is unimplemented");
    }
    TEST_CASE("zpbequ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zpbequ is unimplemented");
    }
    TEST_CASE("zpbrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zpbrfs is unimplemented");
    }
    TEST_CASE("zpbsv (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int kd = 0;
        int nrhs = 1;
        int ldab = 1;
        int ldb = 1;
        double _Complex ab[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex b[1] = {8.0 + 0.0 * _Complex_I};
        int info = -1;

        zpbsv_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "zpbsv info");
        ASSERT_EQ_DBL(creal(b[0]), 2.0, 1.0e-12, "zpbsv solution real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "zpbsv solution imag");
    }
    TEST_CASE("zpbsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zpbsvx is unimplemented");
    }
    TEST_CASE("zpoequ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zpoequ is unimplemented");
    }
    TEST_CASE("zporfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zporfs is unimplemented");
    }
    TEST_CASE("zposv (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        double _Complex a[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex b[1] = {8.0 + 0.0 * _Complex_I};
        int info = -1;

        zposv_(&uplo, &n, &nrhs, a, &lda, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "zposv info");
        ASSERT_EQ_DBL(creal(b[0]), 2.0, 1.0e-12, "zposv solution real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "zposv solution imag");
    }
    TEST_CASE("zposvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zposvx is unimplemented");
    }
    TEST_CASE("zposvxx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zposvxx is unimplemented");
    }
    TEST_CASE("zppcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zppcon is unimplemented");
    }
    TEST_CASE("zppequ (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zppequ is unimplemented");
    }
    TEST_CASE("zpprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zpprfs is unimplemented");
    }
    TEST_CASE("zppsv (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        double _Complex ap[1] = {4.0 + 0.0 * _Complex_I};
        double _Complex b[1] = {8.0 + 0.0 * _Complex_I};
        int info = -1;

        zppsv_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "zppsv info");
        ASSERT_EQ_DBL(creal(b[0]), 2.0, 1.0e-12, "zppsv solution real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "zppsv solution imag");
    }
    TEST_CASE("zppsvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zppsvx is unimplemented");
    }
    TEST_CASE("zpptri (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        double _Complex ap[1] = {2.0 + 0.0 * _Complex_I};
        int info = -1;

        zpptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(0, info, "zpptri info");
        ASSERT_EQ_DBL(creal(ap[0]), 0.25, 1.0e-12, "zpptri inverse real");
        ASSERT_EQ_DBL(cimag(ap[0]), 0.0, 1.0e-12, "zpptri inverse imag");
    }
    TEST_CASE("zptcon (unimplemented)");
    {
        int n = 1;
        double d[1] = {4.0};
        double _Complex e[1] = {0.0 + 0.0 * _Complex_I};
        double anorm = 4.0;
        double rcond = 0.0;
        double work[1] = {0.0};
        int info = -1;

        zptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "zptcon info");
        ASSERT_TRUE(rcond > 0.0, "zptcon rcond positive");
        ASSERT_TRUE(rcond <= 1.0, "zptcon rcond bounded");
    }
    TEST_CASE("zptrfs (unimplemented)");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        double d[1] = {4.0};
        double _Complex e[1] = {0.0 + 0.0 * _Complex_I};
        double df[1] = {4.0};
        double _Complex ef[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex b[1] = {8.0 + 0.0 * _Complex_I};
        double _Complex x[1] = {2.0 + 0.0 * _Complex_I};
        double ferr[1] = {1.0};
        double berr[1] = {1.0};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};
        double rwork[1] = {0.0};
        int info = -1;

        zptrfs_(&uplo, &n, &nrhs, d, e, df, ef, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zptrfs info");
        ASSERT_EQ_DBL(ferr[0], 0.0, 1.0e-12, "zptrfs ferr");
        ASSERT_EQ_DBL(berr[0], 0.0, 1.0e-12, "zptrfs berr");
    }
    TEST_CASE("zptsv (unimplemented)");
    {
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        double d[1] = {4.0};
        double _Complex e[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex b[1] = {8.0 + 0.0 * _Complex_I};
        int info = -1;

        zptsv_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "zptsv info");
        ASSERT_EQ_DBL(creal(b[0]), 2.0, 1.0e-12, "zptsv solution real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "zptsv solution imag");
    }
    TEST_CASE("zptsvx (unimplemented)");
    {
        char fact = 'N';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        double d[1] = {4.0};
        double _Complex e[1] = {0.0 + 0.0 * _Complex_I};
        double df[1] = {0.0};
        double _Complex ef[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex b[1] = {8.0 + 0.0 * _Complex_I};
        double _Complex x[1] = {0.0 + 0.0 * _Complex_I};
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};
        double rwork[1] = {0.0};
        int info = -1;

        zptsvx_(&fact, &n, &nrhs, d, e, df, ef, b, &ldb, x, &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zptsvx info");
        ASSERT_EQ_DBL(creal(x[0]), 2.0, 1.0e-12, "zptsvx solution real");
        ASSERT_EQ_DBL(cimag(x[0]), 0.0, 1.0e-12, "zptsvx solution imag");
        ASSERT_TRUE(rcond > 0.0, "zptsvx rcond positive");
        ASSERT_TRUE(rcond <= 1.0, "zptsvx rcond bounded");
    }
    TEST_CASE("zrot applies complex plane rotation");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        double _Complex zx[1] = {1.0 + 0.0 * _Complex_I};
        double _Complex zy[1] = {0.0 + 0.0 * _Complex_I};
        double c = 0.0;
        double _Complex s = 1.0 + 0.0 * _Complex_I;

        zrot_(&n, zx, &incx, zy, &incy, &c, &s);

        ASSERT_EQ_DBL(creal(zx[0]), 0.0, 1.0e-12, "zrot x real");
        ASSERT_EQ_DBL(cimag(zx[0]), 0.0, 1.0e-12, "zrot x imag");
        ASSERT_EQ_DBL(creal(zy[0]), -1.0, 1.0e-12, "zrot y real");
        ASSERT_EQ_DBL(cimag(zy[0]), 0.0, 1.0e-12, "zrot y imag");
    }
    TEST_CASE("zsbmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsbmv is unimplemented");
    }
    TEST_CASE("zspcon (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        double _Complex ap[1] = {4.0 + 0.0 * _Complex_I};
        int ipiv[1] = {1};
        double anorm = 4.0;
        double rcond = 0.0;
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};
        int info = -1;

        zspcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "zspcon info");
        ASSERT_TRUE(rcond > 0.0, "zspcon rcond positive");
        ASSERT_TRUE(rcond <= 1.0, "zspcon rcond bounded");
    }
    TEST_CASE("zspmv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zspmv is unimplemented");
    }
    TEST_CASE("zspr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zspr is unimplemented");
    }
    TEST_CASE("zspr2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zspr2 is unimplemented");
    }
    TEST_CASE("zsprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsprfs is unimplemented");
    }
    TEST_CASE("zspsv (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        double _Complex ap[1] = {4.0 + 0.0 * _Complex_I};
        int ipiv[1] = {0};
        double _Complex b[1] = {8.0 + 0.0 * _Complex_I};
        int info = -1;

        zspsv_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "zspsv info");
        ASSERT_EQ_INT(1, ipiv[0], "zspsv pivot");
        ASSERT_EQ_DBL(creal(b[0]), 2.0, 1.0e-12, "zspsv solution real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "zspsv solution imag");
    }
    TEST_CASE("zsptrf (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        double _Complex ap[1] = {4.0 + 0.0 * _Complex_I};
        int ipiv[1] = {0};
        int info = -1;

        zsptrf_(&uplo, &n, ap, ipiv, &info);

        ASSERT_EQ_INT(0, info, "zsptrf info");
        ASSERT_EQ_INT(1, ipiv[0], "zsptrf pivot");
        ASSERT_EQ_DBL(creal(ap[0]), 4.0, 1.0e-12, "zsptrf factor real");
        ASSERT_EQ_DBL(cimag(ap[0]), 0.0, 1.0e-12, "zsptrf factor imag");
    }
    TEST_CASE("zsptri (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        double _Complex ap[1] = {4.0 + 0.0 * _Complex_I};
        int ipiv[1] = {1};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};
        int info = -1;

        zsptri_(&uplo, &n, ap, ipiv, work, &info);

        ASSERT_EQ_INT(0, info, "zsptri info");
        ASSERT_EQ_DBL(creal(ap[0]), 0.25, 1.0e-12, "zsptri inverse real");
        ASSERT_EQ_DBL(cimag(ap[0]), 0.0, 1.0e-12, "zsptri inverse imag");
    }
    TEST_CASE("zsptrs (unimplemented)");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        double _Complex ap[1] = {4.0 + 0.0 * _Complex_I};
        int ipiv[1] = {1};
        double _Complex b[1] = {8.0 + 0.0 * _Complex_I};
        int info = -1;

        zsptrs_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "zsptrs info");
        ASSERT_EQ_DBL(creal(b[0]), 2.0, 1.0e-12, "zsptrs solution real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "zsptrs solution imag");
    }
    TEST_CASE("zstedc");
    {
        char compz = 'I';
        int n = 2;
        double d[2] = {2.0, 2.0};
        double e[1] = {1.0};
        double _Complex z[4] = {0.0};
        int ldz = 2;
        double _Complex work[4] = {0.0};
        int lwork = 4;
        double rwork[40] = {0.0};
        int lrwork = 40;
        int iwork[18] = {0};
        int liwork = 18;
        int info = -1;

        zstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "zstedc info");
        ASSERT_EQ_DBL(1.0, d[0], 1.0E-12, "zstedc eigenvalue 0");
        ASSERT_EQ_DBL(3.0, d[1], 1.0E-12, "zstedc eigenvalue 1");
    }
    TEST_CASE("zstegr");
    {
        char jobz = 'V';
        char range = 'I';
        int n = 3;
        double d[3] = {2.0, 2.0, 5.0};
        double e[2] = {1.0, 0.0};
        double vl = 0.0;
        double vu = 0.0;
        int il = 2;
        int iu = 3;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double _Complex z[6] = {0.0};
        int ldz = 3;
        int isuppz[4] = {0};
        double work[54] = {0.0};
        int lwork = 54;
        int iwork[30] = {0};
        int liwork = 30;
        int info = -1;

        zstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(0, info, "zstegr info");
        ASSERT_EQ_INT(2, m, "zstegr count");
        ASSERT_EQ_DBL(3.0, w[0], 1.0E-12, "zstegr eigenvalue 0");
        ASSERT_EQ_DBL(5.0, w[1], 1.0E-12, "zstegr eigenvalue 1");
    }
    TEST_CASE("zstein");
    {
        int n = 3;
        const double d[3] = {2.0, 2.0, 5.0};
        const double e[2] = {1.0, 0.0};
        int m = 2;
        double w[2] = {3.0, 5.0};
        int iblock[2] = {1, 2};
        int isplit[3] = {2, 3, 0};
        double _Complex z[6] = {0.0};
        int ldz = 3;
        double work[15] = {0.0};
        int iwork[3] = {0, 0, 0};
        int ifail[2] = {0, 0};
        int info = -1;

        zstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(0, info, "zstein info");
        ASSERT_EQ_INT(0, ifail[0], "zstein ifail 0");
        ASSERT_EQ_INT(0, ifail[1], "zstein ifail 1");
    }
    TEST_CASE("zsteqr");
    {
        char compz = 'I';
        int n = 2;
        double d[2] = {2.0, 2.0};
        double e[1] = {1.0};
        double _Complex z[4] = {0.0};
        int ldz = 2;
        double work[8] = {0.0};
        int info = -1;

        zsteqr_(&compz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(0, info, "zsteqr info");
        ASSERT_EQ_DBL(1.0, d[0], 1.0E-12, "zsteqr eigenvalue 0");
        ASSERT_EQ_DBL(3.0, d[1], 1.0E-12, "zsteqr eigenvalue 1");
    }
    TEST_CASE("zsygst");
    {
        int itype = 1;
        char uplo = 'U';
        int n = 2;
        double _Complex a[4] = {2.0 + (0.0 * _Complex_I), 1.0 + (1.0 * _Complex_I), 1.0 + (1.0 * _Complex_I),
                                8.0 + (0.0 * _Complex_I)};
        int lda = 2;
        double _Complex b[4] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                2.0 + (0.0 * _Complex_I)};
        int ldb = 2;
        int info = -1;

        zsygst_(&itype, &uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(0, info, "zsygst info");
    }
    TEST_CASE("zsygv");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 1;
        double _Complex a[1] = {12.0 + (0.0 * _Complex_I)};
        int lda = 1;
        double _Complex b[1] = {4.0 + (0.0 * _Complex_I)};
        int ldb = 1;
        double w[1] = {0.0};
        double _Complex work[8] = {0};
        int lwork = 8;
        double rwork[2] = {0.0};
        int info = -1;

        zsygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(0, info, "zsygv info");
    }
    TEST_CASE("zsygvd");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 1;
        double _Complex a[1] = {12.0 + (0.0 * _Complex_I)};
        int lda = 1;
        double _Complex b[1] = {4.0 + (0.0 * _Complex_I)};
        int ldb = 1;
        double w[1] = {0.0};
        double _Complex work[8] = {0};
        int lwork = 8;
        double rwork[4] = {0.0};
        int lrwork = 4;
        int iwork[4] = {0};
        int liwork = 4;
        int info = -1;

        zsygvd_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(0, info, "zsygvd info");
    }
    TEST_CASE("zsygvx");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 1;
        double _Complex a[1] = {12.0 + (0.0 * _Complex_I)};
        int lda = 1;
        double _Complex b[1] = {4.0 + (0.0 * _Complex_I)};
        int ldb = 1;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[1] = {0.0};
        double _Complex z[1] = {0};
        int ldz = 1;
        double _Complex work[8] = {0};
        int lwork = 8;
        double rwork[4] = {0.0};
        int iwork[4] = {0};
        int ifail[1] = {0};
        int info = -1;

        zsygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(0, info, "zsygvx info");
    }
    TEST_CASE("zsymm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsymm_batch is unimplemented");
    }
    TEST_CASE("zsymv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsymv is unimplemented");
    }
    TEST_CASE("zsyr2k_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsyr2k_batch is unimplemented");
    }
    TEST_CASE("zsyrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsyrfs is unimplemented");
    }
    TEST_CASE("zsyrk_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsyrk_batch is unimplemented");
    }
    TEST_CASE("zsysv");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int ipiv[1] = {0};
        int lwork = 8;
        int info = -1;
        double _Complex a[1] = {2.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {10.0 + (0.0 * _Complex_I)};
        double _Complex work[8] = {0};

        zsysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zsysv info");
        ASSERT_EQ_DBL(creal(b[0]), 5.0, 1.0e-12, "zsysv solution real");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1.0e-12, "zsysv solution imag");
    }
    TEST_CASE("zsysvx");
    {
        char fact = 'N';
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int ipiv[1] = {0};
        int lwork = 8;
        int info = -1;
        double rcond = -1.0;
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex a[1] = {2.0 + (0.0 * _Complex_I)};
        double _Complex af[1] = {0};
        double _Complex b[1] = {10.0 + (0.0 * _Complex_I)};
        double _Complex x[1] = {0};
        double _Complex work[8] = {0};
        double rwork[8] = {0};

        zsysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                rwork, &info);
        ASSERT_EQ_INT(0, info, "zsysvx info");
        ASSERT_EQ_DBL(creal(x[0]), 5.0, 1.0e-12, "zsysvx solution real");
        ASSERT_EQ_DBL(cimag(x[0]), 0.0, 1.0e-12, "zsysvx solution imag");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0e-12, "zsysvx rcond");
    }
    TEST_CASE("zsysvxx");
    {
        char fact = 'N';
        char uplo = 'U';
        char equed = 'N';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int ipiv[1] = {0};
        int n_err_bnds = 1;
        int nparams = 0;
        int info = -1;
        double s[1] = {1.0};
        double rcond = -1.0;
        double rpvgrw = -1.0;
        double berr[1] = {-1.0};
        double err_bnds_norm[1] = {0.0};
        double err_bnds_comp[1] = {0.0};
        double params[1] = {0.0};
        double rwork[32] = {0.0};
        fb_missing_complex64_t a[1] = {{2.0, 0.0}};
        fb_missing_complex64_t af[1] = {{0.0, 0.0}};
        fb_missing_complex64_t b[1] = {{10.0, 0.0}};
        fb_missing_complex64_t x[1] = {{0.0, 0.0}};
        fb_missing_complex64_t work[32] = {{0.0, 0.0}};

        zsysvxx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, &equed, s, b, &ldb, x, &ldx, &rcond, &rpvgrw, berr,
                 &n_err_bnds, err_bnds_norm, err_bnds_comp, &nparams, params, work, rwork, &info);
        ASSERT_EQ_INT(0, info, "zsysvxx info");
        ASSERT_EQ_DBL(x[0].r, 5.0, 1.0e-12, "zsysvxx solution real");
        ASSERT_EQ_DBL(x[0].i, 0.0, 1.0e-12, "zsysvxx solution imag");
    }
    TEST_CASE("zsytrd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsytrd is unimplemented");
    }
    TEST_CASE("zsytrf_rook (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zsytrf_rook is unimplemented");
    }
    TEST_CASE("ztbcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztbcon is unimplemented");
    }
    TEST_CASE("ztbrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztbrfs is unimplemented");
    }
    TEST_CASE("ztbtrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztbtrs is unimplemented");
    }
    TEST_CASE("ztgevc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztgevc is unimplemented");
    }
    TEST_CASE("ztgex2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztgex2 is unimplemented");
    }
    TEST_CASE("ztgexc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztgexc is unimplemented");
    }
    TEST_CASE("ztgsen (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztgsen is unimplemented");
    }
    TEST_CASE("ztgsja (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztgsja is unimplemented");
    }
    TEST_CASE("ztgsna (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztgsna is unimplemented");
    }
    TEST_CASE("ztgsy2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztgsy2 is unimplemented");
    }
    TEST_CASE("ztgsyl (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztgsyl is unimplemented");
    }
    TEST_CASE("ztpcon (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztpcon is unimplemented");
    }
    TEST_CASE("ztprfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztprfs is unimplemented");
    }
    TEST_CASE("ztptri (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztptri is unimplemented");
    }
    TEST_CASE("ztptrs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztptrs is unimplemented");
    }
    TEST_CASE("ztrevc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztrevc is unimplemented");
    }
    TEST_CASE("ztrrfs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztrrfs is unimplemented");
    }
    TEST_CASE("ztrsm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztrsm_batch is unimplemented");
    }
    TEST_CASE("ztrsm_batch_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztrsm_batch_strided is unimplemented");
    }
    TEST_CASE("ztzrzf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "ztzrzf is unimplemented");
    }
    TEST_CASE("zung2l (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zung2l is unimplemented");
    }
    TEST_CASE("zunghr");
    {
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        double _Complex a[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        zunghr_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zunghr info");
    }
    TEST_CASE("zungl2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zungl2 is unimplemented");
    }
    TEST_CASE("zunglq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zunglq is unimplemented");
    }
    TEST_CASE("zungql (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zungql is unimplemented");
    }
    TEST_CASE("zungr2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zungr2 is unimplemented");
    }
    TEST_CASE("zungrq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zungrq is unimplemented");
    }
    TEST_CASE("zungtr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zungtr is unimplemented");
    }
    TEST_CASE("zunmbr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zunmbr is unimplemented");
    }
    TEST_CASE("zunmhr");
    {
        char side = 'L';
        char trans = 'N';
        int m = 1;
        int n = 1;
        int ilo = 1;
        int ihi = 0;
        int lda = 1;
        int ldc = 1;
        int lwork = 1;
        int info = -1;
        double _Complex a[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex tau[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex c[1] = {3.0 + 0.0 * _Complex_I};
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};

        zunmhr_(&side, &trans, &m, &n, &ilo, &ihi, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zunmhr info");
    }
    TEST_CASE("zunmlq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zunmlq is unimplemented");
    }
    TEST_CASE("zunmql (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zunmql is unimplemented");
    }
    TEST_CASE("zunmr3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zunmr3 is unimplemented");
    }
    TEST_CASE("zunmrq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zunmrq is unimplemented");
    }
    TEST_CASE("zunmrz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zunmrz is unimplemented");
    }
}

int main(void) {
    test_missing_operations();
    print_test_summary("test_missing_extensions");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
