#ifndef LAPACK_FORWARD_DECLS_H
#define LAPACK_FORWARD_DECLS_H

#include "fbr_export.h"

/* Forward declarations for LAPACK computational routines called by drivers
   
   NOTE: Do NOT include <complex.h> - C99/C23 native _Complex and _Imaginary
   are compiler built-ins in Clang and don't require <complex.h>.
   The Windows SDK <complex.h> would define struct types incompatible with
   our C23 native complex math library.
*/

/* QR factorization */
void sgehd2_(int *n, int *ilo, int *ihi, float *A, int *lda, float *tau, float *work, int *info);
void dgehd2_(int *n, int *ilo, int *ihi, double *A, int *lda, double *tau, double *work, int *info);
void cgehd2_(int *n, int *ilo, int *ihi, float _Complex *A, int *lda, float _Complex *tau, float _Complex *work,
             int *info);
void zgehd2_(int *n, int *ilo, int *ihi, double _Complex *A, int *lda, double _Complex *tau, double _Complex *work,
             int *info);
void sgehrd_(const int *n, const int *ilo, const int *ihi, float *A, const int *lda, float *tau, float *work,
             const int *lwork, int *info);
void dgehrd_(int *n, int *ilo, int *ihi, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
void cgehrd_(int *n, int *ilo, int *ihi, float _Complex *A, int *lda, float _Complex *tau, float _Complex *work,
             int *lwork, int *info);
void zgehrd_(int *n, int *ilo, int *ihi, double _Complex *A, int *lda, double _Complex *tau, double _Complex *work,
             int *lwork, int *info);
void dhseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, double *h, int *ldh, double *wr, double *wi, double *z,
             int *ldz, double *work, int *lwork, int *info);
void sorghr_(int *n, int *ilo, int *ihi, float *a, int *lda, float *tau, float *work, int *lwork, int *info);
void dorghr_(int *n, int *ilo, int *ihi, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
void cunghr_(int *n, int *ilo, int *ihi, float _Complex *a, int *lda, const float _Complex *tau, float _Complex *work,
             int *lwork, int *info);
void zunghr_(int *n, int *ilo, int *ihi, double _Complex *a, int *lda, const double _Complex *tau,
             double _Complex *work, int *lwork, int *info);
void sormhr_(char *side, char *trans, int *m, int *n, int *ilo, int *ihi, float *a, int *lda, float *tau, float *c,
             int *ldc, float *work, int *lwork, int *info);
void dormhr_(char *side, char *trans, int *m, int *n, int *ilo, int *ihi, double *a, int *lda, double *tau, double *c,
             int *ldc, double *work, int *lwork, int *info);
FBR_EXPORT void cunmtr_(char *side, char *uplo, char *trans, int *m, int *n, float _Complex *a, int *lda,
                        const float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork,
                        int *info);
FBR_EXPORT void zunmtr_(char *side, char *uplo, char *trans, int *m, int *n, double _Complex *a, int *lda,
                        const double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork,
                        int *info);
void cunmhr_(char *side, char *trans, int *m, int *n, int *ilo, int *ihi, float _Complex *a, int *lda,
             float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);
void zunmhr_(char *side, char *trans, int *m, int *n, int *ilo, int *ihi, double _Complex *a, int *lda,
             double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info);
void dgeqf2_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *info);
void sgeqf2_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *info);
void dgeqr2_(const int *m, const int *n, double *a, const int *lda, double *tau, double *work, int *info);
void sgeqr2_(const int *m, const int *n, float *a, const int *lda, float *tau, float *work, int *info);
void dgeqrf_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
void sgeqrf_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *lwork, int *info);
void dorglq_(const int *m, const int *n, const int *k, double *a, const int *lda, const double *tau, double *work,
             const int *lwork, int *info);
void sorglq_(const int *m, const int *n, const int *k, float *a, const int *lda, const float *tau, float *work,
             const int *lwork, int *info);
void cgeqrf_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work, int *lwork,
             int *info);
void cgelq2_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work, int *info);
void cgelqf_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work, int *lwork,
             int *info);
void cgeqlf_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work, int *lwork,
             int *info);
void cgeqp3_(int *m, int *n, float _Complex *a, int *lda, int *jpvt, float _Complex *tau, float _Complex *work,
             int *lwork, float *rwork, int *info);
void cgeqpf_(int *m, int *n, float _Complex *a, int *lda, int *jpvt, float _Complex *tau, float _Complex *work,
             float *rwork, int *info);
void zgeqrf_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work, int *lwork,
             int *info);
void zgelq2_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work, int *info);
void zgelqf_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work, int *lwork,
             int *info);
void zgeqlf_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work, int *lwork,
             int *info);
void zgebd2_(int *m, int *n, double _Complex *a, int *lda, double *d, double *e, double _Complex *tauq,
             double _Complex *taup, double _Complex *work, int *info);
void zgebrd_(int *m, int *n, double _Complex *a, int *lda, double *d, double *e, double _Complex *tauq,
             double _Complex *taup, double _Complex *work, int *lwork, int *info);
void zgeqp3_(int *m, int *n, double _Complex *a, int *lda, int *jpvt, double _Complex *tau, double _Complex *work,
             int *lwork, double *rwork, int *info);
void zgeqpf_(int *m, int *n, double _Complex *a, int *lda, int *jpvt, double _Complex *tau, double _Complex *work,
             double *rwork, int *info);
void sgesv_(int *n, int *nrhs, float *a, int *lda, int *ipiv, float *b, int *ldb, int *info);
void dgesv_(int *n, int *nrhs, double *a, int *lda, int *ipiv, double *b, int *ldb, int *info);
void cgesv_(int *n, int *nrhs, float _Complex *a, int *lda, int *ipiv, float _Complex *b, int *ldb, int *info);
void zgesv_(int *n, int *nrhs, double _Complex *a, int *lda, int *ipiv, double _Complex *b, int *ldb, int *info);
void sgesvx_(const char *fact, const char *trans, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf,
             int *ipiv, char *equed, float *r, float *c, float *b, int *ldb, float *x, int *ldx, float *rcond,
             float *ferr, float *berr, float *work, int *iwork, int *info);
void dgesvx_(const char *fact, const char *trans, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf,
             int *ipiv, char *equed, double *r, double *c, double *b, int *ldb, double *x, int *ldx, double *rcond,
             double *ferr, double *berr, double *work, int *iwork, int *info);
void cgesvx_(const char *fact, const char *trans, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af,
             int *ldaf, int *ipiv, char *equed, float *r, float *c, float _Complex *b, int *ldb, float _Complex *x,
             int *ldx, float *rcond, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void zgesvx_(const char *fact, const char *trans, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af,
             int *ldaf, int *ipiv, char *equed, double *r, double *c, double _Complex *b, int *ldb, double _Complex *x,
             int *ldx, double *rcond, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void chpsv_(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb, int *info);
void zhpsv_(char *uplo, int *n, int *nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int *ldb, int *info);
void chpsvx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *afp, int *ipiv,
             float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr,
             float _Complex *work, float *rwork, int *info);
void zhpsvx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *afp, int *ipiv,
             double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond, double *ferr, double *berr,
             double _Complex *work, double *rwork, int *info);
void sppsv_(char *uplo, int *n, int *nrhs, float *ap, float *b, int *ldb, int *info);
void dppsv_(char *uplo, int *n, int *nrhs, double *ap, double *b, int *ldb, int *info);
void cppsv_(char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *b, int *ldb, int *info);
void zppsv_(char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *b, int *ldb, int *info);
void sppsvx_(char *fact, char *uplo, int *n, int *nrhs, float *ap, float *afp, char *equed, float *s, float *b,
             int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info);
void dppsvx_(char *fact, char *uplo, int *n, int *nrhs, double *ap, double *afp, char *equed, double *s, double *b,
             int *ldb, double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work, int *iwork,
             int *info);
void cppsvx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *afp, char *equed, float *s,
             float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr,
             float _Complex *work, float *rwork, int *info);
void zppsvx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *afp, char *equed,
             double *s, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond, double *ferr,
             double *berr, double _Complex *work, double *rwork, int *info);
void chesv_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, int *ipiv, float _Complex *b, int *ldb,
            float _Complex *work, int *lwork, int *info);
void zhesv_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, int *ipiv, double _Complex *b, int *ldb,
            double _Complex *work, int *lwork, int *info);
void chesvx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf,
             int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond, float *ferr,
             float *berr, float _Complex *work, int *lwork, float *rwork, int *info);
void zhesvx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf,
             int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond, double *ferr,
             double *berr, double _Complex *work, int *lwork, double *rwork, int *info);
void sgbsv_(int *n, int *kl, int *ku, int *nrhs, float *ab, int *ldab, int *ipiv, float *b, int *ldb, int *info);
void dgbsv_(int *n, int *kl, int *ku, int *nrhs, double *ab, int *ldab, int *ipiv, double *b, int *ldb, int *info);
void cgbsv_(int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *ldab, int *ipiv, float _Complex *b, int *ldb,
            int *info);
void zgbsv_(int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *ldab, int *ipiv, double _Complex *b,
            int *ldb, int *info);
void sgbsvx_(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs, float *ab, int *ldab, float *afb, int *ldafb,
             int *ipiv, char *equed, float *r_vec, float *c_vec, float *b, int *ldb, float *x, int *ldx, float *rcond,
             float *ferr, float *berr, float *work, int *iwork, int *info);
void dgbsvx_(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs, double *ab, int *ldab, double *afb,
             int *ldafb, int *ipiv, char *equed, double *r_vec, double *c_vec, double *b, int *ldb, double *x, int *ldx,
             double *rcond, double *ferr, double *berr, double *work, int *iwork, int *info);
void cgbsvx_(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *ldab,
             float _Complex *afb, int *ldafb, int *ipiv, char *equed, float *r_vec, float *c_vec, float _Complex *b,
             int *ldb, float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr, float _Complex *work,
             float *rwork, int *info);
void zgbsvx_(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *ldab,
             double _Complex *afb, int *ldafb, int *ipiv, char *equed, double *r_vec, double *c_vec, double _Complex *b,
             int *ldb, double _Complex *x, int *ldx, double *rcond, double *ferr, double *berr, double _Complex *work,
             double *rwork, int *info);
void sposv_(const char *uplo, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, int *info);
void dposv_(const char *uplo, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, int *info);
void cposv_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb, int *info);
void zposv_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb, int *info);
void sposvx_(const char *fact, const char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf,
             char *equed, float *s, float *b, int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr,
             float *work, int *iwork, int *info);
void dposvx_(const char *fact, const char *uplo, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf,
             char *equed, double *s, double *b, int *ldb, double *x, int *ldx, double *rcond, double *ferr,
             double *berr, double *work, int *iwork, int *info);
void cposvx_(const char *fact, const char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af,
             int *ldaf, char *equed, float *s, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond,
             float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void zposvx_(const char *fact, const char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af,
             int *ldaf, char *equed, double *s, double _Complex *b, int *ldb, double _Complex *x, int *ldx,
             double *rcond, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void spbsv_(const char *uplo, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *b, int *ldb, int *info);
void dpbsv_(const char *uplo, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *b, int *ldb, int *info);
void cpbsv_(const char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *b, int *ldb,
            int *info);
void zpbsv_(const char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *b, int *ldb,
            int *info);
void spbsvx_(char *fact, char *uplo, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *afb, int *ldafb,
             char *equed, float *s, float *b, int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr,
             float *work, int *iwork, int *info);
void dpbsvx_(char *fact, char *uplo, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *afb, int *ldafb,
             char *equed, double *s, double *b, int *ldb, double *x, int *ldx, double *rcond, double *ferr,
             double *berr, double *work, int *iwork, int *info);
void cpbsvx_(char *fact, char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *afb,
             int *ldafb, char *equed, float *s, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond,
             float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void zpbsvx_(char *fact, char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *afb,
             int *ldafb, char *equed, double *s, double _Complex *b, int *ldb, double _Complex *x, int *ldx,
             double *rcond, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void sspsv_(char *uplo, int *n, int *nrhs, float *ap, int *ipiv, float *b, int *ldb, int *info);
void dspsv_(char *uplo, int *n, int *nrhs, double *ap, int *ipiv, double *b, int *ldb, int *info);
void cspsv_(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb, int *info);
void zspsv_(char *uplo, int *n, int *nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int *ldb, int *info);
void sspsvx_(char *fact, char *uplo, int *n, int *nrhs, float *ap, float *afp, int *ipiv, float *b, int *ldb, float *x,
             int *ldx, float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info);
void dspsvx_(char *fact, char *uplo, int *n, int *nrhs, double *ap, double *afp, int *ipiv, double *b, int *ldb,
             double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work, int *iwork, int *info);
void cspsvx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *afp, int *ipiv,
             float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr,
             float _Complex *work, float *rwork, int *info);
void zspsvx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *afp, int *ipiv,
             double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond, double *ferr, double *berr,
             double _Complex *work, double *rwork, int *info);
void sgtsv_(int *n, int *nrhs, float *dl, float *d, float *du, float *b, int *ldb, int *info);
void dgtsv_(int *n, int *nrhs, double *dl, double *d, double *du, double *b, int *ldb, int *info);
void cgtsv_(int *n, int *nrhs, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *b, int *ldb,
            int *info);
void zgtsv_(int *n, int *nrhs, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *b,
            int *ldb, int *info);
void sgtsvx_(const char *fact, const char *trans, const int *n, const int *nrhs, const float *dl, const float *d,
             const float *du, float *dlf, float *df, float *duf, float *du2, int *ipiv, const float *b, const int *ldb,
             float *x, const int *ldx, float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info);
void dgtsvx_(const char *fact, const char *trans, const int *n, const int *nrhs, const double *dl, const double *d,
             const double *du, double *dlf, double *df, double *duf, double *du2, int *ipiv, const double *b,
             const int *ldb, double *x, const int *ldx, double *rcond, double *ferr, double *berr, double *work,
             int *iwork, int *info);
void cgtsvx_(char *fact, char *trans, int *n, int *nrhs, float _Complex *dl, float _Complex *d, float _Complex *du,
             float _Complex *dlf, float _Complex *df, float _Complex *duf, float _Complex *du2, int *ipiv,
             float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr,
             float _Complex *work, float *rwork, int *info);
void zgtsvx_(char *fact, char *trans, int *n, int *nrhs, double _Complex *dl, double _Complex *d, double _Complex *du,
             double _Complex *dlf, double _Complex *df, double _Complex *duf, double _Complex *du2, int *ipiv,
             double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond, double *ferr, double *berr,
             double _Complex *work, double *rwork, int *info);
void ssysv_(const char *uplo, int *n, int *nrhs, float *a, int *lda, int *ipiv, float *b, int *ldb, float *work,
            int *lwork, int *info);
void dsysv_(const char *uplo, int *n, int *nrhs, double *a, int *lda, int *ipiv, double *b, int *ldb, double *work,
            int *lwork, int *info);
void csysv_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, int *ipiv, float _Complex *b, int *ldb,
            float _Complex *work, int *lwork, int *info);
void zsysv_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, int *ipiv, double _Complex *b, int *ldb,
            double _Complex *work, int *lwork, int *info);
void ssysvx_(char *fact, char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv, float *b,
             int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr, float *work, int *lwork, int *iwork,
             int *info);
void dsysvx_(char *fact, char *uplo, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, int *ipiv,
             double *b, int *ldb, double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work,
             int *lwork, int *iwork, int *info);
void csysvx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf,
             int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond, float *ferr,
             float *berr, float _Complex *work, int *lwork, int *info);
void zsysvx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf,
             int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond, double *ferr,
             double *berr, double _Complex *work, int *lwork, double *rwork, int *info);
void ssysvxx_(char *fact, char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv,
              char *equed, float *s, float *b, int *ldb, float *x, int *ldx, float *rcond, float *rpvgrw, float *berr,
              int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp, int *nparams, float *params, float *work,
              int *iwork, int *info);
void dsysvxx_(char *fact, char *uplo, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, int *ipiv,
              char *equed, double *s, double *b, int *ldb, double *x, int *ldx, double *rcond, double *rpvgrw,
              double *berr, int *n_err_bnds, double *err_bnds_norm, double *err_bnds_comp, int *nparams, double *params,
              double *work, int *iwork, int *info);
void csysvxx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf,
              int *ipiv, char *equed, float *s, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond,
              float *rpvgrw, float *berr, int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp, int *nparams,
              float *params, float _Complex *work, float *rwork, int *info);
void zsysvxx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf,
              int *ipiv, char *equed, double *s, double _Complex *b, int *ldb, double _Complex *x, int *ldx,
              double *rcond, double *rpvgrw, double *berr, int *n_err_bnds, double *err_bnds_norm,
              double *err_bnds_comp, int *nparams, double *params, double _Complex *work, double *rwork, int *info);
void sposvxx_(char *fact, char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, char *equed,
              float *s, float *b, int *ldb, float *x, int *ldx, float *rcond, float *rpvgrw, float *berr,
              int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp, int *nparams, float *params, float *work,
              int *iwork, int *info);
void dposvxx_(char *fact, char *uplo, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, char *equed,
              double *s, double *b, int *ldb, double *x, int *ldx, double *rcond, double *rpvgrw, double *berr,
              int *n_err_bnds, double *err_bnds_norm, double *err_bnds_comp, int *nparams, double *params, double *work,
              int *iwork, int *info);
void cposvxx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf,
              char *equed, float *s, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond,
              float *rpvgrw, float *berr, int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp, int *nparams,
              float *params, float _Complex *work, float *rwork, int *info);
void zposvxx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf,
              char *equed, double *s, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond,
              double *rpvgrw, double *berr, int *n_err_bnds, double *err_bnds_norm, double *err_bnds_comp, int *nparams,
              double *params, double _Complex *work, double *rwork, int *info);
void chesvxx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf,
              int *ipiv, char *equed, float *s, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond,
              float *rpvgrw, float *berr, int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp, int *nparams,
              float *params, float _Complex *work, float *rwork, int *info);
void zhesvxx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf,
              int *ipiv, char *equed, double *s, double _Complex *b, int *ldb, double _Complex *x, int *ldx,
              double *rcond, double *rpvgrw, double *berr, int *n_err_bnds, double *err_bnds_norm,
              double *err_bnds_comp, int *nparams, double *params, double _Complex *work, double *rwork, int *info);
void sgesvxx_(const char *fact, const char *trans, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf,
              int *ipiv, char *equed, float *r, float *c, float *b, int *ldb, float *x, int *ldx, float *rcond,
              float *rpvgrw, float *berr, int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp, int *nparams,
              float *params, float *work, int *iwork, int *info);
void dgesvxx_(const char *fact, const char *trans, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf,
              int *ipiv, char *equed, double *r, double *c, double *b, int *ldb, double *x, int *ldx, double *rcond,
              double *rpvgrw, double *berr, int *n_err_bnds, double *err_bnds_norm, double *err_bnds_comp, int *nparams,
              double *params, double *work, int *iwork, int *info);
void cgesvxx_(const char *fact, const char *trans, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af,
              int *ldaf, int *ipiv, char *equed, float *r, float *c, float _Complex *b, int *ldb, float _Complex *x,
              int *ldx, float *rcond, float *rpvgrw, float *berr, int *n_err_bnds, float *err_bnds_norm,
              float *err_bnds_comp, int *nparams, float *params, float _Complex *work, float *rwork, int *info);
void zgesvxx_(const char *fact, const char *trans, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af,
              int *ldaf, int *ipiv, char *equed, double *r, double *c, double _Complex *b, int *ldb, double _Complex *x,
              int *ldx, double *rcond, double *rpvgrw, double *berr, int *n_err_bnds, double *err_bnds_norm,
              double *err_bnds_comp, int *nparams, double *params, double _Complex *work, double *rwork, int *info);
void sgeql2_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *info);
void dgeql2_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *info);
void cgeql2_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work, int *info);
void zgeql2_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work, int *info);
void sgeqrt_(const int *m, const int *n, const int *nb, float *a, const int *lda, const float *t, const int *ldt,
             float *work, int *info);
void dgeqrt_(const int *m, const int *n, const int *nb, double *a, const int *lda, const double *t, const int *ldt,
             double *work, int *info);
void sgeqrt3_(const int *m, const int *n, float *a, const int *lda, float *t, const int *ldt, int *info);
void dgeqrt3_(const int *m, const int *n, double *a, const int *lda, double *t, const int *ldt, int *info);

/* Singular value decomposition */
void dgesvd_(char *jobu, char *jobvt, int *m, int *n, double *a, int *lda, double *s, double *u, int *ldu, double *vt,
             int *ldvt, double *work, int *lwork, int *info);
void sgesvd_(char *jobu, char *jobvt, int *m, int *n, float *a, int *lda, float *s, float *u, int *ldu, float *vt,
             int *ldvt, float *work, int *lwork, int *info);
FBR_EXPORT void cgesvd_(char *jobu, char *jobvt, int *m, int *n, float _Complex *a, int *lda, float *s,
                        float _Complex *u, int *ldu, float _Complex *vt, int *ldvt, float _Complex *work, int *lwork,
                        float *rwork, int *info);
void zgesvd_(char *jobu, char *jobvt, int *m, int *n, double _Complex *a, int *lda, double *s, double _Complex *u,
             int *ldu, double _Complex *vt, int *ldvt, double _Complex *work, int *lwork, double *rwork, int *info);
void sgesdd_(const char *jobz, int *m, int *n, float *a, int *lda, float *s, float *u, int *ldu, float *vt, int *ldvt,
             float *work, int *lwork, int *iwork, int *info);
void dgesdd_(const char *jobz, int *m, int *n, double *a, int *lda, double *s, double *u, int *ldu, double *vt,
             int *ldvt, double *work, int *lwork, int *iwork, int *info);
void cgesdd_(const char *jobz, int *m, int *n, float _Complex *a, int *lda, float *s, float _Complex *u, int *ldu,
             float _Complex *vt, int *ldvt, float _Complex *work, int *lwork, float *rwork, int *iwork, int *info);
void zgesdd_(const char *jobz, int *m, int *n, double _Complex *a, int *lda, double *s, double _Complex *u, int *ldu,
             double _Complex *vt, int *ldvt, double _Complex *work, int *lwork, double *rwork, int *iwork, int *info);
void cgebd2_(int *m, int *n, float _Complex *a, int *lda, float *d, float *e, float _Complex *tauq,
             float _Complex *taup, float _Complex *work, int *info);
void cgebrd_(int *m, int *n, float _Complex *a, int *lda, float *d, float *e, float _Complex *tauq,
             float _Complex *taup, float _Complex *work, int *lwork, int *info);

/* QR operations */
void dgeqp3_(const int *m, const int *n, double *a, const int *lda, int *jpvt, double *tau, double *work,
             const int *lwork, int *info);
void sgeqp3_(const int *m, const int *n, float *a, const int *lda, int *jpvt, float *tau, float *work, const int *lwork,
             int *info);
void dgeqpf_(const int *m, const int *n, double *a, const int *lda, int *jpvt, double *tau, double *work, int *info);
void sgeqpf_(const int *m, const int *n, float *a, const int *lda, int *jpvt, float *tau, float *work, int *info);
void dgeqpx_(int *m, int *n, double *a, int *lda, int *jpvt, double *tau, double *work, int *lwork, int *info);
void sgeqpx_(int *m, int *n, float *a, int *lda, int *jpvt, float *tau, float *work, int *lwork, int *info);
void dgeqfb_(int *m, int *n, double *a, int *lda, double *t, int *ldt, double *work, int *lwork, int *info);
void sgeqfb_(int *m, int *n, float *a, int *lda, float *t, int *ldt, float *work, int *lwork, int *info);
void dorgqr_(const int *m, const int *n, const int *k, double *a, const int *lda, const double *tau, double *work,
             const int *lwork, int *info);
void sorgqr_(const int *m, const int *n, const int *k, float *a, const int *lda, const float *tau, float *work,
             const int *lwork, int *info);
void dormqr_(char *side, char *trans, int *m, int *n, int *k, double *a, int *lda, double *tau, double *c, int *ldc,
             double *work, int *lwork, int *info);
void sormqr_(char *side, char *trans, int *m, int *n, int *k, float *a, int *lda, float *tau, float *c, int *ldc,
             float *work, int *lwork, int *info);

/* Triangular solve */
void dtrtrs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const double *a, int *lda,
             double *b, int *ldb, int *info);
void strtrs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const float *a, int *lda,
             float *b, int *ldb, int *info);

/* LQ factorization */
void dgelq2_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *info);
void sgelq2_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *info);
void dgelqf_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
void sgelqf_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *lwork, int *info);
void dormlq_(const char *side, const char *trans, const int *m, const int *n, const int *k, const double *a,
             const int *lda, const double *tau, double *c, const int *ldc, double *work, const int *lwork, int *info);
void sormlq_(const char *side, const char *trans, const int *m, const int *n, const int *k, const float *a,
             const int *lda, const float *tau, float *c, const int *ldc, float *work, const int *lwork, int *info);

/* QL factorization */
void dgeqlf_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
void sgeqlf_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *lwork, int *info);
void dorgql_(const int *m, const int *n, const int *k, double *a, const int *lda, const double *tau, double *work,
             const int *lwork, int *info);
void sorgql_(const int *m, const int *n, const int *k, float *a, const int *lda, const float *tau, float *work,
             const int *lwork, int *info);
void dormql_(const char *side, const char *trans, const int *m, const int *n, const int *k, const double *a,
             const int *lda, const double *tau, double *c, const int *ldc, double *work, const int *lwork, int *info);
void sormql_(const char *side, const char *trans, const int *m, const int *n, const int *k, const float *a,
             const int *lda, const float *tau, float *c, const int *ldc, float *work, const int *lwork, int *info);

/* RQ factorization */
void dgerqf_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
void sgerqf_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *lwork, int *info);
void dorgrq_(int *m, int *n, int *k, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
void sorgrq_(int *m, int *n, int *k, float *a, int *lda, float *tau, float *work, int *lwork, int *info);
void dormrq_(char *side, char *trans, int *m, int *n, int *k, double *a, int *lda, double *tau, double *c, int *ldc,
             double *work, int *lwork, int *info);
void sormrq_(char *side, char *trans, int *m, int *n, int *k, float *a, int *lda, float *tau, float *c, int *ldc,
             float *work, int *lwork, int *info);
void dgemqrt_(char *side, char *trans, int *m, int *n, int *k, int *nb, double *v, int *ldv, double *t, int *ldt,
              double *c, int *ldc, double *work, int *info);
void sgemqrt_(char *side, char *trans, int *m, int *n, int *k, int *nb, float *v, int *ldv, float *t, int *ldt,
              float *c, int *ldc, float *work, int *info);

/* Eigenvalue decomposition */
FBR_EXPORT void dsyev_(char *jobz, char *uplo, int *n, double *a, int *lda, double *w, double *work, int *lwork,
                       int *info);
FBR_EXPORT void ssyev_(char *jobz, char *uplo, int *n, float *a, int *lda, float *w, float *work, int *lwork,
                       int *info);
FBR_EXPORT void cheev_(const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda, float *w,
                       float _Complex *work, int *lwork, float *rwork, int *info);
FBR_EXPORT void zheev_(const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda, double *w,
                       double _Complex *work, int *lwork, double *rwork, int *info);

/* Generalized eigenvalue problem */
void dggev_(char *jobvl, char *jobvr, int *n, double *a, int *lda, double *b, int *ldb, double *alphar, double *alphai,
            double *beta, double *vl, int *ldvl, double *vr, int *ldvr, double *work, int *lwork, int *info);
void sggev_(char *jobvl, char *jobvr, int *n, float *a, int *lda, float *b, int *ldb, float *alphar, float *alphai,
            float *beta, float *vl, int *ldvl, float *vr, int *ldvr, float *work, int *lwork, int *info);
void cggev_(char *jobvl, char *jobvr, int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb,
            float _Complex *alpha, float _Complex *beta, float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr,
            float _Complex *work, int *lwork, float *rwork, int *info);
void zggev_(char *jobvl, char *jobvr, int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb,
            double _Complex *alpha, double _Complex *beta, double _Complex *vl, int *ldvl, double _Complex *vr,
            int *ldvr, double _Complex *work, int *lwork, double *rwork, int *info);
void sggevx_(char *balanc, char *jobvl, char *jobvr, char *sense, int *n, float *a, int *lda, float *b, int *ldb,
             float *alphar, float *alphai, float *beta, float *vl, int *ldvl, float *vr, int *ldvr, int *ilo, int *ihi,
             float *lscale, float *rscale, float *abnrm, float *bbnrm, float *rconde, float *rcondv, float *work,
             int *lwork, int *iwork, int *bwork, int *info);
void dggevx_(char *balanc, char *jobvl, char *jobvr, char *sense, int *n, double *a, int *lda, double *b, int *ldb,
             double *alphar, double *alphai, double *beta, double *vl, int *ldvl, double *vr, int *ldvr, int *ilo,
             int *ihi, double *lscale, double *rscale, double *abnrm, double *bbnrm, double *rconde, double *rcondv,
             double *work, int *lwork, int *iwork, int *bwork, int *info);
void cggevx_(char *balanc, char *jobvl, char *jobvr, char *sense, int *n, float _Complex *a, int *lda,
             float _Complex *b, int *ldb, float _Complex *alpha, float _Complex *beta, float _Complex *vl, int *ldvl,
             float _Complex *vr, int *ldvr, int *ilo, int *ihi, float *lscale, float *rscale, float *abnrm,
             float *bbnrm, float *rconde, float *rcondv, float _Complex *work, int *lwork, float *rwork, int *iwork,
             int *bwork, int *info);
void zggevx_(char *balanc, char *jobvl, char *jobvr, char *sense, int *n, double _Complex *a, int *lda,
             double _Complex *b, int *ldb, double _Complex *alpha, double _Complex *beta, double _Complex *vl,
             int *ldvl, double _Complex *vr, int *ldvr, int *ilo, int *ihi, double *lscale, double *rscale,
             double *abnrm, double *bbnrm, double *rconde, double *rcondv, double _Complex *work, int *lwork,
             double *rwork, int *iwork, int *bwork, int *info);

/* Eigenvalue solver with select function */
void dgees_(char *jobvs, char *sort, int (*select)(const double *, const double *), int *n, double *a,
            int *lda, int *sdim, double *wr, double *wi, double *vs, int *ldvs, double *work, int *lwork, int *bwork,
            int *info);
void sgees_(char *jobvs, char *sort, int (*select)(const float *, const float *), int *n, float *a,
            int *lda, int *sdim, float *wr, float *wi, float *vs, int *ldvs, float *work, int *lwork, int *bwork,
            int *info);
FBR_EXPORT void cgees_(char *jobvs, char *sort, int (*select)(float _Complex *), int *n, float _Complex *a, int *lda,
                       int *sdim, float _Complex *w, float _Complex *vs, int *ldvs, float _Complex *work, int *lwork,
                       float *rwork, int *bwork, int *info);
FBR_EXPORT void zgees_(char *jobvs, char *sort, int (*select)(double _Complex *), int *n, double _Complex *a, int *lda,
                       int *sdim, double _Complex *w, double _Complex *vs, int *ldvs, double _Complex *work, int *lwork,
                       double *rwork, int *bwork, int *info);
void sgeesx_(char *jobvs, char *sort, int (*select)(float *, float *), char *sense, int *n, float *a, int *lda,
             int *sdim, float *wr, float *wi, float *vs, int *ldvs, float *rconde, float *rcondv, float *work,
             int *lwork, int *iwork, int *liwork, int *bwork, int *info);
void dgeesx_(char *jobvs, char *sort, int (*select)(double *, double *), char *sense, int *n, double *a, int *lda,
             int *sdim, double *wr, double *wi, double *vs, int *ldvs, double *rconde, double *rcondv, double *work,
             int *lwork, int *iwork, int *liwork, int *bwork, int *info);
void cgeesx_(char *jobvs, char *sort, int (*select)(const float _Complex *), char *sense, int *n, float _Complex *a,
             int *lda, int *sdim, float _Complex *w, float _Complex *vs, int *ldvs, float *rconde, float *rcondv,
             float _Complex *work, int *lwork, float *rwork, int *bwork, int *info);
void zgeesx_(char *jobvs, char *sort, int (*select)(const double _Complex *), char *sense, int *n, double _Complex *a,
             int *lda, int *sdim, double _Complex *w, double _Complex *vs, int *ldvs, double *rconde, double *rcondv,
             double _Complex *work, int *lwork, double *rwork, int *bwork, int *info);
void sgeev_(char *jobvl, char *jobvr, int *n, float *a, int *lda, float *wr, float *wi, float *vl, int *ldvl, float *vr,
            int *ldvr, float *work, int *lwork, int *info);
void dgeev_(const char *jobvl, const char *jobvr, const int *n, double *a, const int *lda, double *wr, double *wi,
            double *vl, const int *ldvl, double *vr, const int *ldvr, double *work, const int *lwork, int *info);
void cgeev_(char *jobvl, char *jobvr, int *n, float _Complex *a, int *lda, float _Complex *w, float _Complex *vl,
            int *ldvl, float _Complex *vr, int *ldvr, float _Complex *work, int *lwork, float *rwork, int *info);
void zgeev_(char *jobvl, char *jobvr, int *n, double _Complex *a, int *lda, double _Complex *w, double _Complex *vl,
            int *ldvl, double _Complex *vr, int *ldvr, double _Complex *work, int *lwork, double *rwork, int *info);
void zgivnm_(double _Complex *a, double _Complex *b, double *c, double _Complex *s, double _Complex *r);
void sgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, float *a, int *lda,
             float *wr, float *wi, float *vl, int *ldvl, float *vr, int *ldvr, int *ilo, int *ihi, float *scale,
             float *abnrm, float *rconde, float *rcondv, float *work, int *lwork, int *iwork, int *info);
void dgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, double *a, int *lda,
             double *wr, double *wi, double *vl, int *ldvl, double *vr, int *ldvr, int *ilo, int *ihi, double *scale,
             double *abnrm, double *rconde, double *rcondv, double *work, int *lwork, int *iwork, int *info);
void cgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, float _Complex *a,
             int *lda, float _Complex *w, float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr, int *ilo,
             int *ihi, float *scale, float *abnrm, float *rconde, float *rcondv, float _Complex *work, int *lwork,
             float *rwork, int *info);
void zpmd_(int *n, double _Complex *x, int *incx, double _Complex *y, int *incy, double *dist, int *info);
void zwilk_(char *side, char *uvs, int *m, int *n, double _Complex *c, double _Complex *v, double _Complex *pivot,
            int *info);
void zyrfs_(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf, int *ipiv,
            double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr,
            double _Complex *work, double *rwork, int *info);
void zgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, double _Complex *a,
             int *lda, double _Complex *w, double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr, int *ilo,
             int *ihi, double *scale, double *abnrm, double *rconde, double *rcondv, double _Complex *work, int *lwork,
             double *rwork, int *info);

/* Linear least squares solve */
void dgels_(const char *trans, int *m, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, double *work,
            int *lwork, int *info);
void sgels_(const char *trans, int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, float *work,
            int *lwork, int *info);
void cgels_(const char *trans, int *m, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb,
            float _Complex *work, int *lwork, int *info);
void zgels_(const char *trans, int *m, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb,
            double _Complex *work, int *lwork, int *info);
void sgelss_(int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, float *s, float *rcond, int *rank,
             float *work, int *lwork, int *info);
void dgelss_(int *m, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, double *s, double *rcond, int *rank,
             double *work, int *lwork, int *info);
void cgelss_(int *m, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb, float *s,
             float *rcond, int *rank, float _Complex *work, int *lwork, float *rwork, int *info);
void zgelss_(int *m, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb, double *s,
             double *rcond, int *rank, double _Complex *work, int *lwork, double *rwork, int *info);
void sgelsd_(int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, float *s, float *rcond, int *rank,
             float *work, int *lwork, int *iwork, int *info);
void dgelsd_(int *m, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, double *s, double *rcond, int *rank,
             double *work, int *lwork, int *iwork, int *info);
void cgelsd_(int *m, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb, float *s,
             float *rcond, int *rank, float _Complex *work, int *lwork, float *rwork, int *iwork, int *info);
void zgelsd_(int *m, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb, double *s,
             double *rcond, int *rank, double _Complex *work, int *lwork, double *rwork, int *iwork, int *info);
void sgelsy_(int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, int *jpvt, float *rcond, int *rank,
             float *work, int *lwork, int *info);
void dgelsy_(int *m, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, int *jpvt, double *rcond, int *rank,
             double *work, int *lwork, int *info);
void cgelsy_(int *m, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb, int *jpvt,
             float *rcond, int *rank, float _Complex *work, int *lwork, float *rwork, int *info);
void zgelsy_(int *m, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb, int *jpvt,
             double *rcond, int *rank, double _Complex *work, int *lwork, double *rwork, int *info);
void sgglse_(int *m, int *n, int *p, float *a, int *lda, float *b, int *ldb, float *c__, float *d__, float *x,
             float *work, int *lwork, int *info);
void dgglse_(int *m, int *n, int *p, double *a, int *lda, double *b, int *ldb, double *c__, double *d__, double *x,
             double *work, int *lwork, int *info);
void cgglse_(int *m, int *n, int *p, float _Complex *a, int *lda, float _Complex *b, int *ldb, float _Complex *c__,
             float _Complex *d__, float _Complex *x, float _Complex *work, int *lwork, int *info);
void zgglse_(int *m, int *n, int *p, double _Complex *a, int *lda, double _Complex *b, int *ldb, double _Complex *c__,
             double _Complex *d__, double _Complex *x, double _Complex *work, int *lwork, int *info);
void sggglm_(int *n, int *m, int *p, float *a, int *lda, float *b, int *ldb, float *d__, float *x, float *y,
             float *work, int *lwork, int *info);
void dggglm_(int *n, int *m, int *p, double *a, int *lda, double *b, int *ldb, double *d__, double *x, double *y,
             double *work, int *lwork, int *info);
void cggglm_(int *n, int *m, int *p, float _Complex *a, int *lda, float _Complex *b, int *ldb, float _Complex *d__,
             float _Complex *x, float _Complex *y, float _Complex *work, int *lwork, int *info);
void zggglm_(int *n, int *m, int *p, double _Complex *a, int *lda, double _Complex *b, int *ldb, double _Complex *d__,
             double _Complex *x, double _Complex *y, double _Complex *work, int *lwork, int *info);

/* BLAS Level 1 Operations - used by LAPACK */
void dlarf_(const char *side, const int *m, const int *n, const double *v, const int *incv, const double *tau,
            double *c, const int *ldc, double *work);
void slarf_(const char *side, const int *m, const int *n, const float *v, const int *incv, const float *tau, float *c,
            const int *ldc, float *work);
void clarf_(char *side, char *trans, int *m, int *n, float _Complex *v, int *incv, float _Complex *tau,
            float _Complex *c, int *ldc);
void zlarf_(char *side, char *trans, int *m, int *n, double _Complex *v, int *incv, double _Complex *tau,
            double _Complex *c, int *ldc);
void dlarfg_(const int *n, double *alpha, double *x, const int *incx, double *tau);
void slarfg_(const int *n, float *alpha, float *x, const int *incx, float *tau);
void dlarfp_(const int *n, double *alpha, double *x, const int *incx, double *tau);
void slarfp_(const int *n, float *alpha, float *x, const int *incx, float *tau);
void clarfg_(const int *n, float _Complex *alpha, float _Complex *x, const int *incx, float _Complex *tau);
void zlarfg_(const int *n, double _Complex *alpha, double _Complex *x, const int *incx, double _Complex *tau);
void clarfp_(const int *n, float _Complex *alpha, float _Complex *x, const int *incx, float _Complex *tau);
void zlarfp_(const int *n, double _Complex *alpha, double _Complex *x, const int *incx, double _Complex *tau);
void dlarfb_(const char *side, const char *trans, const char *direct, const char *storev, const int *m, const int *n,
             const int *k, const double *v, const int *ldv, const double *t, const int *ldt, double *c, const int *ldc,
             double *work, const int *ldwork);
void slarfb_(const char *side, const char *trans, const char *direct, const char *storev, const int *m, const int *n,
             const int *k, const float *v, const int *ldv, const float *t, const int *ldt, float *c, const int *ldc,
             float *work, const int *ldwork);
void clarfb_(const char *side, const char *trans, const char *direct, const char *storev, const int *m, const int *n,
             const int *k, const float _Complex *v, const int *ldv, const float _Complex *t, const int *ldt,
             float _Complex *c, const int *ldc, float _Complex *work, const int *ldwork);
void zlarfb_(const char *side, const char *trans, const char *direct, const char *storev, const int *m, const int *n,
             const int *k, const double _Complex *v, const int *ldv, const double _Complex *t, const int *ldt,
             double _Complex *c, const int *ldc, double _Complex *work, const int *ldwork);
void dlarft_(const char *direct, const char *storev, const int *n, const int *k, const double *v, const int *ldv,
             const double *tau, double *t, const int *ldt, int *info);
void slarft_(const char *direct, const char *storev, const int *n, const int *k, const float *v, const int *ldv,
             const float *tau, float *t, const int *ldt, int *info);
void clarft_(const char *direct, const char *storev, const int *n, const int *k, const float _Complex *v,
             const int *ldv, const float _Complex *tau, float _Complex *t, const int *ldt);
void zlarft_(const char *direct, const char *storev, const int *n, const int *k, const double _Complex *v,
             const int *ldv, const double _Complex *tau, double _Complex *t, const int *ldt);
void dlarfx_(const char *side, int *m, int *n, double *v, double *tau, double *c, int *ldc, double *work, int *info);
void slarfx_(const char *side, int *m, int *n, float *v, float *tau, float *c, int *ldc, float *work, int *info);
void clarfx_(char *side, char *trans, int *m, int *n, int *k, float _Complex *v, int *incv, float _Complex *tau,
             float _Complex *c, int *ldc, float _Complex *work);
void zlarfx_(char *side, char *trans, int *m, int *n, int *k, double _Complex *v, int *incv, double _Complex *tau,
             double _Complex *c, int *ldc, double _Complex *work);
void dlarfy_(const char *uplo, int *n, double *v, int *incv, double *tau, double *c, int *ldc, double *work, int *info);
void slarfy_(const char *uplo, int *n, float *v, int *incv, float *tau, float *c, int *ldc, float *work, int *info);
void dlarf2_(char *side, int *m, int *n, double *v, int *incv, double *tau, double *c, int *ldc, double *work);
void slarf2_(char *side, int *m, int *n, float *v, int *incv, float *tau, float *c, int *ldc, float *work);
void dlarfx2_(char *side, int *m, int *n, double *v, double *tau, double *c, int *ldc, double *work);
void slarfx2_(char *side, int *m, int *n, float *v, float *tau, float *c, int *ldc, float *work);
void slarrf_(int *n, float *d, float *l, float *ld, int *clstrt, int *clend, float *w, float *wgap, float *werr,
             float *spdiam, float *clgapl, float *clgapr, float *pivmin, float *sigma, float *dplus, float *lplus,
             float *work, int *info);
void dlarrf_(int *n, double *d, double *l, double *ld, int *clstrt, int *clend, double *w, double *wgap, double *werr,
             double *spdiam, double *clgapl, double *clgapr, double *pivmin, double *sigma, double *dplus,
             double *lplus, double *work, int *info);
void slasr_(const char *side, const char *pivot, const char *direct, const int *m, const int *n, const float *c,
            const float *s, float *a, const int *lda);
void dlasr_(const char *side, const char *pivot, const char *direct, const int *m, const int *n, const double *c,
            const double *s, double *a, const int *lda);
void clasr_(char *side, char *pivot, char *direct, int *m, int *n, float *c, float *s, float _Complex *a, int *lda);
void zlasr_(char *side, char *pivot, char *direct, int *m, int *n, double *c, double *s, double _Complex *a, int *lda);

/* BLAS Level 2 Operations - used by LAPACK */
FBR_EXPORT void dgemv_(char *trans, int *m, int *n, double *alpha, double *a, int *lda, double *x, int *incx,
                       double *beta, double *y, int *incy);
FBR_EXPORT void sgemv_(char *trans, int *m, int *n, float *alpha, float *a, int *lda, float *x, int *incx, float *beta,
                       float *y, int *incy);
FBR_EXPORT void dger_(int *m, int *n, double *alpha, double *x, int *incx, double *y, int *incy, double *a, int *lda);
FBR_EXPORT void sger_(int *m, int *n, float *alpha, float *x, int *incx, float *y, int *incy, float *a, int *lda);

/* Additional LAPACK computational routines */
void dgetrf_(int *m, int *n, double *a, int *lda, int *ipiv, int *info);
void sgetrf_(int *m, int *n, float *a, int *lda, int *ipiv, int *info);
void cgetrf_(int *m, int *n, float _Complex *a, int *lda, int *ipiv, int *info);
void zgetrf_(int *m, int *n, double _Complex *a, int *lda, int *ipiv, int *info);
void sgetri_(const int *n, float *a, const int *lda, const int *ipiv, float *work, const int *lwork, int *info);
void dgetri_(const int *n, double *a, const int *lda, const int *ipiv, double *work, const int *lwork, int *info);
void cgetri_(int *n, float _Complex *a, int *lda, const int *ipiv, float _Complex *work, int *lwork, int *info);
void zgetri_(int *n, double _Complex *a, int *lda, const int *ipiv, double _Complex *work, int *lwork, int *info);
void sgetrs_(const char *trans, const int *n, const int *nrhs, const float *a, const int *lda, const int *ipiv,
             float *b, const int *ldb, int *info);
void dgetrs_(const char *trans, const int *n, const int *nrhs, const double *a, const int *lda, const int *ipiv,
             double *b, const int *ldb, int *info);
void cgetrs_(const char *trans, int *n, int *nrhs, const float _Complex *a, int *lda, const int *ipiv,
             float _Complex *b, int *ldb, int *info);
void zgetrs_(const char *trans, int *n, int *nrhs, const double _Complex *a, int *lda, const int *ipiv,
             double _Complex *b, int *ldb, int *info);
void dsteqr_(char *compz, int *n, double *d, double *e, double *z, int *ldz, double *work, int *info);
void ssteqr_(char *compz, int *n, float *d, float *e, float *z, int *ldz, float *work, int *info);
void sstev_(const char *jobz, const int *n, float *d, float *e, float *z, const int *ldz, float *work, int *info);
void dstev_(const char *jobz, const int *n, double *d, double *e, double *z, const int *ldz, double *work, int *info);
FBR_EXPORT void sstedc_(const char *compz, const int *n, float *d, float *e, float *z, const int *ldz, float *work,
                        const int *lwork, int *iwork, const int *liwork, int *info);
FBR_EXPORT void dstedc_(const char *compz, const int *n, double *d, double *e, double *z, const int *ldz, double *work,
                        const int *lwork, int *iwork, const int *liwork, int *info);
FBR_EXPORT void sstevd_(char *jobz, int *n, float *d, float *e, float *z, int *ldz, float *work, int *lwork, int *iwork,
                        int *liwork, int *info);
FBR_EXPORT void dstevd_(char *jobz, int *n, double *d, double *e, double *z, int *ldz, double *work, int *lwork,
                        int *iwork, int *liwork, int *info);
FBR_EXPORT void sstevr_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu, int *il, int *iu,
                        float *abstol, int *m, float *w, float *z, int *ldz, int *isuppz, float *work, int *lwork,
                        int *iwork, int *liwork, int *info);
FBR_EXPORT void dstevr_(char *jobz, char *range, int *n, double *d, double *e, double *vl, double *vu, int *il, int *iu,
                        double *abstol, int *m, double *w, double *z, int *ldz, int *isuppz, double *work, int *lwork,
                        int *iwork, int *liwork, int *info);
FBR_EXPORT void sstevx_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu, int *il, int *iu,
                        float *abstol, int *m, float *w, float *z, int *ldz, float *work, int *iwork, int *info);
FBR_EXPORT void dstevx_(char *jobz, char *range, int *n, double *d, double *e, double *vl, double *vu, int *il, int *iu,
                        double *abstol, int *m, double *w, double *z, int *ldz, double *work, int *iwork, int *info);
FBR_EXPORT void ssyevr_(const char *jobz, const char *range, const char *uplo, const int *n, float *a, const int *lda,
                        const float *vl, const float *vu, const int *il, const int *iu, const float *abstol, int *m,
                        float *w, float *z, const int *ldz, int *isuppz, float *work, const int *lwork, int *iwork,
                        const int *liwork, int *info);
FBR_EXPORT void dsyevr_(const char *jobz, const char *range, const char *uplo, const int *n, double *a, const int *lda,
                        const double *vl, const double *vu, const int *il, const int *iu, const double *abstol, int *m,
                        double *w, double *z, const int *ldz, int *isuppz, double *work, const int *lwork, int *iwork,
                        const int *liwork, int *info);
FBR_EXPORT void cheevr_(char *jobz, char *range, char *uplo, int *n, float _Complex *a, int *lda, float *vl, float *vu,
                        int *il, int *iu, float *abstol, int *m, float *w, float _Complex *z, int *ldz, int *isuppz,
                        float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork,
                        int *info);
FBR_EXPORT void zheevr_(char *jobz, char *range, char *uplo, int *n, double _Complex *a, int *lda, double *vl,
                        double *vu, int *il, int *iu, double *abstol, int *m, double *w, double _Complex *z, int *ldz,
                        int *isuppz, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork,
                        int *liwork, int *info);
FBR_EXPORT void cstedc_(char *compz, int *n, float *d, float *e, float _Complex *z, int *ldz, float _Complex *work,
                        int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void zstedc_(char *compz, int *n, double *d, double *e, double _Complex *z, int *ldz, double _Complex *work,
                        int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void sstegr_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu, int *il, int *iu,
                        float *abstol, int *m, float *w, float *z, int *ldz, int *isuppz, float *work, int *lwork,
                        int *iwork, int *liwork, int *info);
FBR_EXPORT void sstein_(const int *n, const float *d, const float *e, const int *m, float *w, const int *iblock,
                        const int *isplit, float *z, const int *ldz, float *work, int *iwork, int *ifail, int *info);
FBR_EXPORT void dstegr_(char *jobz, char *range, int *n, double *d, double *e, double *vl, double *vu, int *il, int *iu,
                        double *abstol, int *m, double *w, double *z, int *ldz, int *isuppz, double *work, int *lwork,
                        int *iwork, int *liwork, int *info);
FBR_EXPORT void dstein_(const int *n, const double *d, const double *e, const int *m, double *w, const int *iblock,
                        const int *isplit, double *z, const int *ldz, double *work, int *iwork, int *ifail, int *info);
FBR_EXPORT void csteqr_(char *compz, int *n, float *d, float *e, float _Complex *z, int *ldz, float *work, int *info);
FBR_EXPORT void zsteqr_(char *compz, int *n, double *d, double *e, double _Complex *z, int *ldz, double *work,
                        int *info);
FBR_EXPORT void cstegr_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu, int *il, int *iu,
                        float *abstol, int *m, float *w, float _Complex *z, int *ldz, int *isuppz, float *work,
                        int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void cstein_(int *n, const float *d, const float *e, int *m, const float *w, const int *iblock,
                        const int *isplit, float _Complex *z, int *ldz, float *work, int *iwork, int *ifail, int *info);
FBR_EXPORT void cstev_order_(char *jobz, int *n, float *d, float *e, float _Complex *z, int *ldz, float *work,
                             int *info);
FBR_EXPORT void corghr_(int *n, int *ilo, int *ihi, float _Complex *a, int *lda, const float _Complex *tau,
                        float _Complex *work, int *lwork, int *info);
FBR_EXPORT void cpoevd_(const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda, float *w,
                        float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork,
                        int *info);
FBR_EXPORT void cpoevx_(const char *jobz, const char *range, const char *uplo, int *n, float _Complex *a, int *lda,
                        float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float _Complex *z,
                        int *ldz, float _Complex *work, int *lwork, float *rwork, int *iwork, int *ifail, int *info);
FBR_EXPORT void clu1up_(int *m, int *n, float _Complex *lu, int *ldu, float _Complex *y, int *k, int *info);
FBR_EXPORT void cormqr_(char *side, char *trans, int *m, int *n, int *k, float _Complex *a, int *lda,
                        float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void zstegr_(char *jobz, char *range, int *n, double *d, double *e, double *vl, double *vu, int *il, int *iu,
                        double *abstol, int *m, double *w, double _Complex *z, int *ldz, int *isuppz, double *work,
                        int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void zstein_(int *n, const double *d, const double *e, int *m, const double *w, const int *iblock,
                        const int *isplit, double _Complex *z, int *ldz, double *work, int *iwork, int *ifail,
                        int *info);
FBR_EXPORT void zstev_order_(char *jobz, int *n, double *d, double *e, double _Complex *z, int *ldz, double *work,
                             int *info);
FBR_EXPORT void zorghr_(int *n, int *ilo, int *ihi, double _Complex *a, int *lda, const double _Complex *tau,
                        double _Complex *work, int *lwork, int *info);
FBR_EXPORT void zpoevd_(const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda, double *w,
                        double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork,
                        int *info);
FBR_EXPORT void zpoevx_(const char *jobz, const char *range, const char *uplo, int *n, double _Complex *a, int *lda,
                        double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double _Complex *z,
                        int *ldz, double _Complex *work, int *lwork, double *rwork, int *iwork, int *ifail, int *info);
FBR_EXPORT void zlu1up_(int *m, int *n, double _Complex *lu, int *ldu, double _Complex *y, int *k, int *info);

/* Complex auxiliary function declarations */
void zlacgv_(int *n, double _Complex *x, int *incx);
void clacgv_(int *n, float _Complex *x, int *incx);

void sgtcon_(const char *norm, const int *n, const float *dl, const float *d, const float *du, const float *du2,
             const int *ipiv, const float *anorm, float *rcond, float *work, int *iwork, int *info);
void dgtcon_(const char *norm, const int *n, const double *dl, const double *d, const double *du, const double *du2,
             const int *ipiv, const double *anorm, double *rcond, double *work, int *iwork, int *info);
void cgtcon_(const char *norm, const int *n, const float _Complex *dl, const float _Complex *d,
             const float _Complex *du, const float _Complex *du2, const int *ipiv, const float *anorm, float *rcond,
             float _Complex *work, int *info);
void zgtcon_(const char *norm, const int *n, const double _Complex *dl, const double _Complex *d,
             const double _Complex *du, const double _Complex *du2, const int *ipiv, const double *anorm, double *rcond,
             double _Complex *work, int *info);
void sgtrfs_(const char *trans, const int *n, const int *nrhs, const float *dl, const float *d, const float *du,
             const float *dlf, const float *df, const float *duf, const float *du2, const int *ipiv, const float *b,
             const int *ldb, float *x, const int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
void dgtrfs_(const char *trans, const int *n, const int *nrhs, const double *dl, const double *d, const double *du,
             const double *dlf, const double *df, const double *duf, const double *du2, const int *ipiv,
             const double *b, const int *ldb, double *x, const int *ldx, double *ferr, double *berr, double *work,
             int *iwork, int *info);
void sgttrf_(const int *n, float *dl, float *d, float *du, float *du2, int *ipiv, int *info);
void dgttrf_(const int *n, double *dl, double *d, double *du, double *du2, int *ipiv, int *info);
void cgttrf_(int *n, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *du2, int *ipiv,
             int *info);
void zgttrf_(int *n, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *du2, int *ipiv,
             int *info);
void sgttrs_(const char *trans, const int *n, const int *nrhs, float *dl, float *d, float *du, float *du2,
             const int *ipiv, float *b, const int *ldb, int *info);
void dgttrs_(const char *trans, const int *n, const int *nrhs, double *dl, double *d, double *du, double *du2,
             const int *ipiv, double *b, const int *ldb, int *info);
void cgttrs_(const char *trans, const int *n, const int *nrhs, float _Complex *dl, float _Complex *d,
             float _Complex *du, float _Complex *du2, const int *ipiv, float _Complex *b, const int *ldb, int *info);
void zgttrs_(const char *trans, const int *n, const int *nrhs, double _Complex *dl, double _Complex *d,
             double _Complex *du, double _Complex *du2, const int *ipiv, double _Complex *b, const int *ldb, int *info);

void spocon_(char *uplo, int *n, float *a, int *lda, float *anorm, float *rcond, float *work, int *iwork, int *info);
void dpocon_(char *uplo, int *n, double *a, int *lda, double *anorm, double *rcond, double *work, int *iwork,
             int *info);
void cpocon_(char *uplo, int *n, float _Complex *a, int *lda, float *anorm, float *rcond, float _Complex *work,
             float *rwork, int *info);
void zpocon_(char *uplo, int *n, double _Complex *a, int *lda, double *anorm, double *rcond, double _Complex *work,
             double *rwork, int *info);
void spoequ_(const int *n, const float *a, const int *lda, float *s, float *scond, float *amax, int *info);
void dpoequ_(const int *n, const double *a, const int *lda, double *s, double *scond, double *amax, int *info);
void cpoequ_(const int *n, const float _Complex *a, const int *lda, float *s, float *scond, float *amax, int *info);
void zpoequ_(const int *n, const double _Complex *a, const int *lda, double *s, double *scond, double *amax, int *info);
void sporfs_(char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, float *b, int *ldb, float *x,
             int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
void dporfs_(char *uplo, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, double *b, int *ldb, double *x,
             int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);
void cporfs_(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf,
             float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work,
             float *rwork, int *info);
void zporfs_(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf,
             double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr,
             double _Complex *work, double *rwork, int *info);
void sporfsx_(char *uplo, char *equed, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, float *s,
              float *b, int *ldb, float *x, int *ldx, float *rcond, float *berr, int *n_err_bnds,
              float *err_bnds_norm, float *err_bnds_comp, int *n_params, float *params, float *work, int *iwork,
              int *info);
void dporfsx_(char *uplo, char *equed, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, double *s,
              double *b, int *ldb, double *x, int *ldx, double *rcond, double *berr, int *n_err_bnds,
              double *err_bnds_norm, double *err_bnds_comp, int *nparams, double *params, double *work,
              double *rwork, int *info);
void cporfsx_(char *uplo, char *equed, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af,
              int *ldaf, float *s, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond,
              float *berr, int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp, int *n_params,
              float *params, float _Complex *work, float *rwork, int *info);
void zporfsx_(char *uplo, char *equed, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af,
              int *ldaf, double *s, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond,
              double *berr, int *n_err_bnds, double *err_bnds_norm, double *err_bnds_comp, int *n_params,
              double *params, double _Complex *work, double *rwork, int *info);
void spotrf_(char *uplo, int *n, float *a, int *lda, int *info);
void dpotrf_(char *uplo, int *n, double *a, int *lda, int *info);
void cpotrf_(const char *uplo, const int *n, float _Complex *a, const int *lda, int *info);
void zpotrf_(const char *uplo, const int *n, double _Complex *a, const int *lda, int *info);
void spotri_(const char *uplo, const int *n, float *a, const int *lda, int *info);
void dpotri_(const char *uplo, const int *n, double *a, const int *lda, int *info);
void cpotri_(const char *uplo, int *n, float _Complex *a, int *lda, int *info);
void zpotri_(const char *uplo, int *n, double _Complex *a, int *lda, int *info);
void spotrs_(const char *uplo, const int *n, const int *nrhs, const float *a, const int *lda, float *b, const int *ldb,
             int *info);
void dpotrs_(const char *uplo, const int *n, const int *nrhs, const double *a, const int *lda, double *b,
             const int *ldb, int *info);
void spotrc_(const char *uplo, const int *n, float *A, const int *lda, float *work, float *rcond, int *info);
void dpotrc_(const char *uplo, const int *n, double *A, const int *lda, double *work, double *rcond, int *info);
void sportr_(const int *m, const int *n, const int *k, float *A, const int *lda, const float *tau, float *work,
             const int *lwork, int *info);
void dportr_(const int *m, const int *n, const int *k, double *A, const int *lda, const double *tau, double *work,
             const int *lwork, int *info);
void cpotrs_(const char *uplo, const int *n, const int *nrhs, const float _Complex *a, const int *lda,
             float _Complex *b, const int *ldb, int *info);
void zpotrs_(const char *uplo, const int *n, const int *nrhs, const double _Complex *a, const int *lda,
             double _Complex *b, const int *ldb, int *info);

void sppcon_(const char *uplo, const int *n, const float *ap, const float *anorm, float *rcond, float *work, int *iwork,
             int *info);
void dppcon_(const char *uplo, const int *n, const double *ap, const double *anorm, double *rcond, double *work,
             int *iwork, int *info);
void cppcon_(char *uplo, int *n, float _Complex *ap, float *anorm, float *rcond, float _Complex *work, float *rwork,
             int *info);
void zppcon_(char *uplo, int *n, double _Complex *ap, double *anorm, double *rcond, double _Complex *work,
             double *rwork, int *info);
void sppequ_(const char *uplo, const int *n, const float *ap, float *s, float *scond, float *amax, int *info);
void dppequ_(const char *uplo, const int *n, const double *ap, double *s, double *scond, double *amax, int *info);
void cppequ_(const char *uplo, const int *n, const float _Complex *ap, float *s, float *scond, float *amax, int *info);
void zppequ_(const char *uplo, const int *n, const double _Complex *ap, double *s, double *scond, double *amax,
             int *info);
void spprfs_(char *uplo, int *n, int *nrhs, float *ap, float *afp, float *b, int *ldb, float *x, int *ldx, float *ferr,
             float *berr, float *work, int *iwork, int *info);
void dpprfs_(char *uplo, int *n, int *nrhs, double *ap, double *afp, double *b, int *ldb, double *x, int *ldx,
             double *ferr, double *berr, double *work, int *iwork, int *info);
void cpprfs_(char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *afp, float _Complex *b, int *ldb,
             float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void zpprfs_(char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *afp, double _Complex *b, int *ldb,
             double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void spptrf_(const char *uplo, const int *n, float *ap, int *info);
void dpptrf_(const char *uplo, const int *n, double *ap, int *info);
void cpptrf_(const char *uplo, const int *n, float _Complex *ap, int *info);
void zpptrf_(const char *uplo, const int *n, double _Complex *ap, int *info);
void spptri_(const char *uplo, const int *n, float *ap, int *info);
void dpptri_(const char *uplo, const int *n, double *ap, int *info);
void cpptri_(const char *uplo, const int *n, float _Complex *ap, int *info);
void zpptri_(const char *uplo, const int *n, double _Complex *ap, int *info);
void spptrs_(const char *uplo, const int *n, const int *nrhs, const float *ap, float *b, const int *ldb, int *info);
void dpptrs_(const char *uplo, const int *n, const int *nrhs, const double *ap, double *b, const int *ldb, int *info);
void cpptrs_(const char *uplo, const int *n, const int *nrhs, const float _Complex *ap, float _Complex *b,
             const int *ldb, int *info);
void zpptrs_(const char *uplo, const int *n, const int *nrhs, const double _Complex *ap, double _Complex *b,
             const int *ldb, int *info);

/* Additional complex computational routines used by drivers and dedicated tests */
void ctbrfs_(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab,
             float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work,
             float *rwork, int *info);
void ztbrfs_(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab,
             double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr,
             double _Complex *work, double *rwork, int *info);
void cptcon_(const int *n, const float *d, const float _Complex *e, const float *anorm, float *rcond, float *work,
             int *info);
void cpttrf_(int *n, float *d, float _Complex *e, int *info);
void cpttrs_(const char *uplo, const int *n, const int *nrhs, const float *d, const float _Complex *e,
             float _Complex *b, const int *ldb, int *info);
void slalsd_(char *uplo, int *smlsiz, int *n, int *nrhs, float *d, float *e, float *b, int *ldb, float *rcond,
             int *rank, float *work, int *iwork, int *info);
void dlalsd_(char *uplo, int *smlsiz, int *n, int *nrhs, double *d, double *e, double *b, int *ldb, double *rcond,
             int *rank, double *work, int *iwork, int *info);
void csytrf_rook_(const char *uplo, const int *n, float _Complex *a, const int *lda, int *ipiv, float _Complex *work,
                  const int *lwork, int *info);
void csytri2_(char *uplo, int *n, float _Complex *a, int *lda, const int *ipiv, float _Complex *work, int *lwork,
              int *info);
void zsytrf_rook_(const char *uplo, const int *n, double _Complex *a, const int *lda, int *ipiv, double _Complex *work,
                  const int *lwork, int *info);
void ctgevc_(char *side, char *howmny, int *select, int *n, const float _Complex *s, int *lds, const float _Complex *p,
             int *ldp, float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr, int *mm, int *m,
             float _Complex *work, float *rwork, int *info);
void stgsna_(char *job, char *howmny, int *select, int *n, const float *a, int *lda, const float *b, int *ldb,
             const float *vl, int *ldvl, const float *vr, int *ldvr, float *s, float *dif, int *mm, int *m, float *work,
             int *lwork, int *iwork, int *info);
void dtgsna_(char *job, char *howmny, int *select, int *n, const double *a, int *lda, const double *b, int *ldb,
             const double *vl, int *ldvl, const double *vr, int *ldvr, double *s, double *dif, int *mm, int *m,
             double *work, int *lwork, int *iwork, int *info);
void ctgsna_(char *job, char *howmny, int *select, int *n, const float _Complex *a, int *lda, const float _Complex *b,
             int *ldb, const float _Complex *vl, int *ldvl, const float _Complex *vr, int *ldvr, float *s, float *dif,
             int *mm, int *m, float _Complex *work, int *lwork, int *iwork, int *info);
void ztgevc_(char *side, char *howmny, int *select, int *n, const double _Complex *s, int *lds,
             const double _Complex *p, int *ldp, double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr,
             int *mm, int *m, double _Complex *work, double *rwork, int *info);
void ztgsna_(char *job, char *howmny, int *select, int *n, const double _Complex *a, int *lda, const double _Complex *b,
             int *ldb, const double _Complex *vl, int *ldvl, const double _Complex *vr, int *ldvr, double *s,
             double *dif, int *mm, int *m, double _Complex *work, int *lwork, int *iwork, int *info);

void spbcon_(const char *uplo, const int *n, const int *kd, const float *ab, const int *ldab, const float *anorm,
             float *rcond, float *work, int *iwork, int *info);
void dpbcon_(const char *uplo, const int *n, const int *kd, const double *ab, const int *ldab, const double *anorm,
             double *rcond, double *work, int *iwork, int *info);
void cpbcon_(const char *uplo, const int *n, const int *kd, const float _Complex *ab, const int *ldab,
             const float *anorm, float *rcond, float _Complex *work, int *iwork, int *info);
void zpbcon_(const char *uplo, const int *n, const int *kd, const double _Complex *ab, const int *ldab,
             const double *anorm, double *rcond, double _Complex *work, int *iwork, int *info);
void spbequ_(const char *uplo, const int *n, const int *kd, const float *ab, const int *ldab, float *s, float *scond,
             float *amax, int *info);
void dpbequ_(const char *uplo, const int *n, const int *kd, const double *ab, const int *ldab, double *s, double *scond,
             double *amax, int *info);
void cpbequ_(const char *uplo, const int *n, const int *kd, const float _Complex *ab, const int *ldab, float *s,
             float *scond, float *amax, int *info);
void zpbequ_(const char *uplo, const int *n, const int *kd, const double _Complex *ab, const int *ldab, double *s,
             double *scond, double *amax, int *info);
void spbtrf_(const char *uplo, const int *n, const int *kd, float *ab, const int *ldab, int *info);
void dpbtrf_(const char *uplo, const int *n, const int *kd, double *ab, const int *ldab, int *info);
void cpbtrf_(const char *uplo, const int *n, const int *kd, float _Complex *ab, const int *ldab, int *info);
void zpbtrf_(const char *uplo, const int *n, const int *kd, double _Complex *ab, const int *ldab, int *info);
void spbtrs_(const char *uplo, const int *n, const int *kd, const int *nrhs, const float *ab, const int *ldab, float *b,
             const int *ldb, int *info);
void dpbtrs_(const char *uplo, const int *n, const int *kd, const int *nrhs, const double *ab, const int *ldab,
             double *b, const int *ldb, int *info);
void cpbtrs_(const char *uplo, const int *n, const int *kd, const int *nrhs, const float _Complex *ab, const int *ldab,
             float _Complex *b, const int *ldb, int *info);
void zpbtrs_(const char *uplo, const int *n, const int *kd, const int *nrhs, const double _Complex *ab, const int *ldab,
             double _Complex *b, const int *ldb, int *info);

void ssbtrf_(char *uplo, int *n, int *kd, float *ab, int *ldab, int *info);
void dsbtrf_(char *uplo, int *n, int *kd, double *ab, int *ldab, int *info);
void chbtrf_(char *uplo, int *n, int *kd, float _Complex *ab, int *ldab, int *info);
void zhbtrf_(char *uplo, int *n, int *kd, double _Complex *ab, int *ldab, int *info);

void ssy2tr_(char *uplo, int *n, float *a, int *lda, float *b, int *ldb, int *info);
void dsy2tr_(char *uplo, int *n, double *a, int *lda, double *b, int *ldb, int *info);
void csy2tr_(char *uplo, int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb, int *info);
void zsy2tr_(char *uplo, int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb, int *info);

void sspcon_(char *uplo, int *n, const float *ap, const int *ipiv, float *anorm, float *rcond, float *work, int *iwork,
             int *info);
void dspcon_(char *uplo, int *n, const double *ap, const int *ipiv, double *anorm, double *rcond, double *work,
             int *iwork, int *info);
void cpcon_(char *uplo, int *n, float *ap, int *ipiv, float *anorm, float *rcond, float *work, int *info);
void zpcon_(const char *uplo, const int *n, double _Complex *ap, const int *ipiv, const double *anorm, double *rcond,
            const double _Complex *work, const double *rwork, int *info);
void ssycon_(char *uplo, int *n, float *A, int *lda, int *ipiv, float *anorm, float *rcond, float *work, int *iwork,
             int *info);
void dsycon_(char *uplo, int *n, double *A, int *lda, int *ipiv, double *anorm, double *rcond, double *work, int *iwork,
             int *info);
void ssyrfs_(char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv, float *b, int *ldb,
             float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
void sherfs_(const char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv, float *b,
             int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *lwork, int *iwork, int *info);
void dsyrfs_(const char *uplo, const int *n, const int *nrhs, const double *a, const int *lda, const double *af,
             const int *ldaf, const int *ipiv, const double *b, const int *ldb, double *x, const int *ldx, double *ferr,
             double *berr, double *work, int *iwork, int *info);
void cspcon_(char *uplo, int *n, float _Complex *ap, int *ipiv, float *anorm, float *rcond, float _Complex *work,
             int *info);
void zspcon_(char *uplo, int *n, double _Complex *ap, int *ipiv, double *anorm, double *rcond, double _Complex *work,
             int *info);
void chpcon_(char *uplo, int *n, float _Complex *ap, int *ipiv, float *anorm, float *rcond, float _Complex *work,
             float *rwork, int *info);
void zhpcon_(char *uplo, int *n, double _Complex *ap, int *ipiv, double *anorm, double *rcond, double _Complex *work,
             double *rwork, int *info);
void chprfs_(char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *afp, int *ipiv, float _Complex *b,
             int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork,
             int *info);
void zhprfs_(char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *afp, int *ipiv, double _Complex *b,
             int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork,
             int *info);
void sprfs_(const char *uplo, const int *n, const int *nrhs, const float *ap, const float *afp, const int *ipiv,
            const float *B, const int *ldb, float *X, const int *ldx, float *ferr, float *berr, float *work, int *iwork,
            int *info);
void ssprfs_(char *uplo, int *n, int *nrhs, float *ap, float *afp, int *ipiv, float *b, int *ldb, float *x, int *ldx,
             float *ferr, float *berr, float *work, int *iwork, int *info);
void dsprfs_(const char *uplo, const int *n, const int *nrhs, const double *ap, const double *afp, const int *ipiv,
             const double *b, const int *ldb, double *x, const int *ldx, double *ferr, double *berr, double *work,
             int *iwork, int *info);
void shprfs_(const char *uplo, int *n, int *nrhs, float *ap, float *afp, int *ipiv, float *b, int *ldb, float *x,
             int *ldx, float *ferr, float *berr, float *work, int *lwork, int *iwork, int *info);
void csprfs_(char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *afp, int *ipiv, float _Complex *b,
             int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork,
             int *info);
void zsprfs_(char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *afp, int *ipiv, double _Complex *b,
             int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork,
             int *info);
void ssptrf_(const char *uplo, const int *n, float *ap, int *ipiv, int *info);
void dsptrf_(const char *uplo, const int *n, double *ap, int *ipiv, int *info);
void csptrf_(char *uplo, int *n, float _Complex *ap, int *ipiv, int *info);
void zsptrf_(char *uplo, int *n, double _Complex *ap, int *ipiv, int *info);
void chptrf_(char *uplo, int *n, float _Complex *ap, int *ipiv, int *info);
void zhptrf_(char *uplo, int *n, double _Complex *ap, int *ipiv, int *info);
void ssptri_(const char *uplo, const int *n, float *ap, const int *ipiv, float *work, int *info);
void dsptri_(const char *uplo, const int *n, double *ap, const int *ipiv, double *work, int *info);
void csptri_(char *uplo, int *n, float _Complex *ap, int *ipiv, float _Complex *work, int *info);
void zsptri_(char *uplo, int *n, double _Complex *ap, int *ipiv, double _Complex *work, int *info);
void chptri_(char *uplo, int *n, float _Complex *ap, int *ipiv, float _Complex *work, int *info);
void zhptri_(char *uplo, int *n, double _Complex *ap, int *ipiv, double _Complex *work, int *info);
void ssptrs_(char *uplo, int *n, int *nrhs, float *ap, int *ipiv, float *b, int *ldb, int *info);
void dsptrs_(char *uplo, int *n, int *nrhs, double *ap, int *ipiv, double *b, int *ldb, int *info);
void csptrs_(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb, int *info);
void zsptrs_(char *uplo, int *n, int *nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int *ldb, int *info);
void chptrs_(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb, int *info);
void zhptrs_(char *uplo, int *n, int *nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int *ldb, int *info);
void ssytrf_(const char *uplo, const int *n, float *a, const int *lda, int *ipiv, float *work, const int *lwork,
             int *info);
void dsytrf_(const char *uplo, const int *n, double *a, const int *lda, int *ipiv, double *work, const int *lwork,
             int *info);
void ssytri_(const char *uplo, const int *n, float *a, const int *lda, const int *ipiv, float *work, int *info);
void dsytri_(const char *uplo, const int *n, double *a, const int *lda, const int *ipiv, double *work, int *info);
void ssytrs_(const char *uplo, const int *n, const int *nrhs, const float *a, const int *lda, const int *ipiv, float *b,
             const int *ldb, int *info);
void dsytrs_(const char *uplo, const int *n, const int *nrhs, const double *a, const int *lda, const int *ipiv,
             double *b, const int *ldb, int *info);
void ssytrf_aa_(const char *uplo, const int *n, float *a, const int *lda, int *ipiv, float *work, const int *lwork,
                int *info);
void ssytrf_rook_(const char *uplo, const int *n, float *a, const int *lda, int *ipiv, float *work, const int *lwork,
                  int *info);
void dsytrf_rook_(const char *uplo, const int *n, double *a, const int *lda, int *ipiv, double *work, const int *lwork,
                  int *info);
void ssytri2_(char *uplo, int *n, float *a, int *lda, int *ipiv, float *work, int *lwork, int *info);
void dsytri2_(char *uplo, int *n, double *a, int *lda, int *ipiv, double *work, int *lwork, int *info);
void checon_(char *uplo, int *n, float _Complex *a, int *lda, int *ipiv, float *anorm, float *rcond,
             float _Complex *work, int *info);
void cherfs_(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf, int *ipiv,
             float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work,
             float *rwork, int *info);
void chetrf_(char *uplo, int *n, float _Complex *a, int *lda, int *ipiv, float _Complex *work, int *lwork, int *info);
void chetrf_rook_(const char *uplo, const int *n, float _Complex *a, const int *lda, int *ipiv, float _Complex *work,
                  const int *lwork, int *info);
void chetri_(char *uplo, int *n, float _Complex *a, int *lda, int *ipiv, float _Complex *work, int *info);
void chetrs_(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, int *ipiv, float _Complex *b, int *ldb,
             int *info);
void csycon_(char *uplo, int *n, float _Complex *a, int *lda, int *ipiv, float *anorm, float *rcond,
             float _Complex *work, int *info);
void csyrfs_(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf, int *ipiv,
             float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work,
             float *rwork, int *info);
void csytrf_(char *uplo, int *n, float _Complex *a, int *lda, int *ipiv, float _Complex *work, int *lwork, int *info);
void csytri_(char *uplo, int *n, float _Complex *a, int *lda, const int *ipiv, float _Complex *work, int *info);
void csytrs_(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, int *ipiv, float _Complex *b, int *ldb,
             int *info);
void zsycon_(char *uplo, int *n, double _Complex *a, int *lda, int *ipiv, double *anorm, double *rcond,
             double _Complex *work, int *info);
void zsyrfs_(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf, int *ipiv,
             double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr,
             double _Complex *work, double *rwork, int *info);
void zhetrf_rook_(const char *uplo, const int *n, double _Complex *a, const int *lda, int *ipiv, double _Complex *work,
                  const int *lwork, int *info);
void zsytrf_(char *uplo, int *n, double _Complex *a, int *lda, int *ipiv, double _Complex *work, int *lwork, int *info);
void zsytri_(char *uplo, int *n, double _Complex *a, int *lda, const int *ipiv, double _Complex *work, int *info);
void zsytrs_(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, int *ipiv, double _Complex *b, int *ldb,
             int *info);
void shetrd_(const char *uplo, int *n, float *a, int *lda, float *d, float *e, float *tau, float *work, int *lwork,
             int *info);
void dhetrd_(const char *uplo, int *n, double *a, int *lda, double *d, double *e, double *tau, double *work, int *lwork,
             int *info);
void ssytrd_(const char *uplo, int *n, float *a, int *lda, float *d, float *e, float *tau, float *work, int *lwork,
             int *info);
void dsytrd_(const char *uplo, int *n, double *a, int *lda, double *d, double *e, double *tau, double *work, int *lwork,
             int *info);
void ssytd2_(char *uplo, int *n, float *a, int *lda, float *d, float *e, float *tau, int *info);
void dsytd2_(char *uplo, int *n, double *a, int *lda, double *d, double *e, double *tau, int *info);
void chegst_(int *itype, const char *uplo, int *n, float _Complex *a, int *lda, const float _Complex *b, int *ldb,
             int *info);
void chetrd_(const char *uplo, int *n, float _Complex *a, int *lda, float *d, float *e, float _Complex *tau,
             float _Complex *work, int *lwork, int *info);
void shetd2_(char *uplo, int *n, float *a, int *lda, float *d, float *e, float *tau, int *info);
void chetd2_(char *uplo, int *n, float _Complex *a, int *lda, float *d, float *e, float _Complex *tau, int *info);
void csygst_(int *itype, char *uplo, int *n, float _Complex *a, int *lda, const float _Complex *b, int *ldb, int *info);
void csytrd_(char *uplo, int *n, float _Complex *a, int *lda, float _Complex *d, float _Complex *e, float _Complex *tau,
             float _Complex *work, int *lwork, int *info);
void zhegst_(int *itype, const char *uplo, int *n, double _Complex *a, int *lda, const double _Complex *b, int *ldb,
             int *info);
void zhetrd_(const char *uplo, int *n, double _Complex *a, int *lda, double *d, double *e, double _Complex *tau,
             double _Complex *work, int *lwork, int *info);
void dhetd2_(char *uplo, int *n, double *a, int *lda, double *d, double *e, double *tau, int *info);
void zhetd2_(char *uplo, int *n, double _Complex *a, int *lda, double *d, double *e, double _Complex *tau, int *info);
void zsygst_(int *itype, char *uplo, int *n, double _Complex *a, int *lda, const double _Complex *b, int *ldb,
             int *info);
void zsytrd_(char *uplo, int *n, double _Complex *a, int *lda, double _Complex *d, double _Complex *e,
             double _Complex *tau, double _Complex *work, int *lwork, int *info);
void zhecon_(char *uplo, int *n, double _Complex *a, int *lda, int *ipiv, double *anorm, double *rcond,
             double _Complex *work, int *info);
void zherfs_(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf, int *ipiv,
             double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr,
             double _Complex *work, double *rwork, int *info);
void zhetrf_(char *uplo, int *n, double _Complex *a, int *lda, int *ipiv, double _Complex *work, int *lwork, int *info);
void zhetri_(char *uplo, int *n, double _Complex *a, int *lda, const int *ipiv, double _Complex *work, int *info);
void zhetrs_(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, int *ipiv, double _Complex *b, int *ldb,
             int *info);
float slange_(const char *norm, const int *m, const int *n, const float *a, const int *lda, float *work);
double dlange_(const char *norm, const int *m, const int *n, const double *a, const int *lda, double *work);
float slanhs_(const char *norm, const int *n, const float *a, const int *lda, float *work);
double dlanhs_(const char *norm, const int *n, const double *a, const int *lda, double *work);
float clanht_(char *norm, int *n, float *d, float _Complex *e);
double zlanht_(char *norm, int *n, double *d, double _Complex *e);
float clange_(const char *norm, const int *m, const int *n, const float _Complex *a, const int *lda, float *work);
double zlange_(const char *norm, const int *m, const int *n, const double _Complex *a, const int *lda, double *work);
float clanhs_(const char *norm, const int *n, const float _Complex *a, const int *lda, float *work);
double zlanhs_(const char *norm, const int *n, const double _Complex *a, const int *lda, double *work);

/* === Auto-generated no-underscore LAPACK C aliases === */
void cgerq2_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work, int *info);
void cgerqf_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work, int *lwork,
             int *info);
void ctzrzf_(int *m, int *n, float _Complex *A, int *lda, float _Complex *tau, float _Complex *work, int *lwork,
             int *info);
void cgtrfs_(char *trans, int *n, int *nrhs, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *dlf, float _Complex *df, float _Complex *duf, float _Complex *du2, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info); void cgtrfs(char *trans, int *n, int *nrhs, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *dlf, float _Complex *df, float _Complex *duf, float _Complex *du2, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void cpbrfs_(char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *afb, int *ldafb, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info); void cpbrfs(char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *afb, int *ldafb, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void cptrfs_(char *uplo, int *n, int *nrhs, float *d, float _Complex *e, float *df, float _Complex *ef, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info); void cptrfs(char *uplo, int *n, int *nrhs, float *d, float _Complex *e, float *df, float _Complex *ef, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void cungbr_(char *vect, int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau,
             float _Complex *work, int *lwork, int *info);
void zungbr_(char *vect, int *m, int *n, int *k, double _Complex *a, int *lda, double _Complex *tau,
             double _Complex *work, int *lwork, int *info);
void cungqr_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau, float _Complex *work,
             int *lwork, int *info);
void cungr2_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau, float _Complex *work,
             int *info);
void cungrq_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau, float _Complex *work,
             int *lwork, int *info);
void cunmbr_(char *vect, char *side, char *trans, int *m, int *n, int *k, float _Complex *a, int *lda,
             float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);
void cunmlq_(char *side, char *trans, int *m, int *n, int *k, const float _Complex *a, int *lda,
             const float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);
void cunmql_(char *side, char *trans, int *m, int *n, int *k, const float _Complex *a, int *lda,
             const float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);
void cunmqr_(const char *side, const char *trans, int *m, int *n, int *k, const float _Complex *a, int *lda,
             const float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);
void cunmr3_(char *side, char *trans, int *m, int *n, int *k, int *l, const float _Complex *a, int *lda,
             const float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *info);
void cunmrz_(char *side, char *trans, int *m, int *n, int *k, int *l, const float _Complex *a, int *lda,
             const float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);
void cunmrq_(char *side, char *trans, int *m, int *n, int *k, float _Complex *a, int *lda, float _Complex *tau,
             float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);
void dgerq2_(int *m, int *n, double *A, int *lda, double *tau, double *work, int *info);
void dtzrzf_(int *m, int *n, double *A, int *lda, double *tau, double *work, int *lwork, int *info);
void dorg2l_(int *m, int *n, int *k, double *a, int *lda, const double *tau, double *work, int *info);
void sorg2l_(int *m, int *n, int *k, float *a, int *lda, const float *tau, float *work, int *info);
void dorgl2_(int *m, int *n, int *k, double *a, int *lda, const double *tau, double *work, int *info);
void sorgl2_(int *m, int *n, int *k, float *a, int *lda, const float *tau, float *work, int *info);
void dorgr2_(int *m, int *n, int *k, double *a, int *lda, const double *tau, double *work, int *info);
void dorgbd_(const int *m, const int *n, double *a, const int *lda, double *work, const int *lwork, int *info);
void sorgbd_(const int *m, const int *n, float *a, const int *lda, float *work, const int *lwork, int *info);
void dgebrd_(const int *m, const int *n, double *a, const int *lda, double *d, double *e, double *tauq, double *taup,
             double *work, const int *lwork, int *info);
void sgebrd_(const int *m, const int *n, float *a, const int *lda, float *d, float *e, float *tauq, float *taup,
             float *work, const int *lwork, int *info);
void dgebd2_(int *m, int *n, double *a, int *lda, double *d, double *e, double *tauq, double *taup, double *work,
             int *info);
void sgebd2_(int *m, int *n, float *a, int *lda, float *d, float *e, float *tauq, float *taup, float *work, int *info);
void dorgbr_(const char *vect, const int *m, const int *n, const int *k, double *a, const int *lda, const double *tau,
             double *work, const int *lwork, int *info);
void sorgbr_(const char *vect, const int *m, const int *n, const int *k, float *a, const int *lda, const float *tau,
             float *work, const int *lwork, int *info);
void dormbr_(char *vect, char *side, char *trans, int *m, int *n, int *k, double *a, int *lda, double *tau, double *c,
             int *ldc, double *work, int *lwork, int *info);
void sormbr_(char *vect, char *side, char *trans, int *m, int *n, int *k, float *a, int *lda, float *tau, float *c,
             int *ldc, float *work, int *lwork, int *info);
void dpbrfs_(char *uplo, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *afb, int *ldafb, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info); void dpbrfs(char *uplo, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *afb, int *ldafb, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);
FBR_EXPORT void dsyevd_(const char *jobz, const char *uplo, const int *n, double *a, const int *lda, double *w,
                        double *work, const int *lwork, int *iwork, const int *liwork, int *info);
FBR_EXPORT void cheevd_(const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda, float *w,
                        float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork,
                        int *info);
FBR_EXPORT void dsyevx_(const char *jobz, const char *range, const char *uplo, const int *n, double *a, const int *lda,
                        const double *vl, const double *vu, const int *il, const int *iu, const double *abstol, int *m,
                        double *w, double *z, const int *ldz, double *work, const int *lwork, int *iwork, int *ifail,
                        int *info);
FBR_EXPORT void cheevx_(const char *jobz, const char *range, const char *uplo, int *n, float _Complex *a, int *lda,
                        float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float _Complex *z,
                        int *ldz, float _Complex *work, int *lwork, float *rwork, int *iwork, int *ifail, int *info);
void sgerq2_(int *m, int *n, float *A, int *lda, float *tau, float *work, int *info);
void stzrzf_(int *m, int *n, float *A, int *lda, float *tau, float *work, int *lwork, int *info);
void sorgr2_(int *m, int *n, int *k, float *a, int *lda, const float *tau, float *work, int *info);
void spbrfs_(char *uplo, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *afb, int *ldafb, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info); void spbrfs(char *uplo, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *afb, int *ldafb, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
FBR_EXPORT void ssyevd_(const char *jobz, const char *uplo, const int *n, float *a, const int *lda, float *w,
                        float *work, const int *lwork, int *iwork, const int *liwork, int *info);
FBR_EXPORT void zheevd_(const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda, double *w,
                        double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork,
                        int *info);
FBR_EXPORT void ssyevx_(const char *jobz, const char *range, const char *uplo, const int *n, float *a, const int *lda,
                        const float *vl, const float *vu, const int *il, const int *iu, const float *abstol, int *m,
                        float *w, float *z, const int *ldz, float *work, const int *lwork, int *iwork, int *ifail,
                        int *info);
FBR_EXPORT void zheevx_(const char *jobz, const char *range, const char *uplo, int *n, double _Complex *a, int *lda,
                        double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double _Complex *z,
                        int *ldz, double _Complex *work, int *lwork, double *rwork, int *iwork, int *ifail, int *info);
FBR_EXPORT void sspev_(char *jobz, char *uplo, int *n, float *ap, float *w, float *z, int *ldz, float *work, int *info);
FBR_EXPORT void dspev_(char *jobz, char *uplo, int *n, double *ap, double *w, double *z, int *ldz, double *work,
                       int *info);
FBR_EXPORT void chpev_(char *jobz, char *uplo, int *n, float _Complex *ap, float *w, float _Complex *z, int *ldz,
                       float _Complex *work, float *rwork, int *info);
FBR_EXPORT void zhpev_(char *jobz, char *uplo, int *n, double _Complex *ap, double *w, double _Complex *z, int *ldz,
                       double _Complex *work, double *rwork, int *info);
FBR_EXPORT void sspevd_(char *jobz, char *uplo, int *n, float *ap, float *w, float *z, int *ldz, float *work,
                        int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void dspevd_(char *jobz, char *uplo, int *n, double *ap, double *w, double *z, int *ldz, double *work,
                        int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void chpevd_(char *jobz, char *uplo, int *n, float _Complex *ap, float *w, float _Complex *z, int *ldz,
                        float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork,
                        int *info);
FBR_EXPORT void zhpevd_(char *jobz, char *uplo, int *n, double _Complex *ap, double *w, double _Complex *z, int *ldz,
                        double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork,
                        int *info);
FBR_EXPORT void sspevx_(char *jobz, char *range, char *uplo, int *n, float *ap, float *vl, float *vu, int *il, int *iu,
                        float *abstol, int *m, float *w, float *z, int *ldz, float *work, int *iwork, int *ifail,
                        int *info);
FBR_EXPORT void dspevx_(char *jobz, char *range, char *uplo, int *n, double *ap, double *vl, double *vu, int *il,
                        int *iu, double *abstol, int *m, double *w, double *z, int *ldz, double *work, int *iwork,
                        int *ifail, int *info);
FBR_EXPORT void chpevx_(char *jobz, char *range, char *uplo, int *n, float _Complex *ap, float *vl, float *vu, int *il,
                        int *iu, float *abstol, int *m, float *w, float _Complex *z, int *ldz, float _Complex *work,
                        float *rwork, int *iwork, int *ifail, int *info);
FBR_EXPORT void zhpevx_(char *jobz, char *range, char *uplo, int *n, double _Complex *ap, double *vl, double *vu,
                        int *il, int *iu, double *abstol, int *m, double *w, double _Complex *z, int *ldz,
                        double _Complex *work, double *rwork, int *iwork, int *ifail, int *info);
FBR_EXPORT void ssbev_(char *jobz, char *uplo, int *n, int *kd, float *ab, int *ldab, float *w, float *z, int *ldz,
                       float *work, int *info);
FBR_EXPORT void dsbev_(char *jobz, char *uplo, int *n, int *kd, double *ab, int *ldab, double *w, double *z, int *ldz,
                       double *work, int *info);
FBR_EXPORT void chbev_(char *jobz, char *uplo, int *n, int *kd, float _Complex *ab, int *ldab, float *w,
                       float _Complex *z, int *ldz, float _Complex *work, float *rwork, int *info);
FBR_EXPORT void zhbev_(char *jobz, char *uplo, int *n, int *kd, double _Complex *ab, int *ldab, double *w,
                       double _Complex *z, int *ldz, double _Complex *work, double *rwork, int *info);
FBR_EXPORT void ssbevd_(char *jobz, char *uplo, int *n, int *kd, float *ab, int *ldab, float *w, float *z, int *ldz,
                        float *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void dsbevd_(char *jobz, char *uplo, int *n, int *kd, double *ab, int *ldab, double *w, double *z, int *ldz,
                        double *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void chbevd_(char *jobz, char *uplo, int *n, int *kd, float _Complex *ab, int *ldab, float *w,
                        float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork, int *lrwork,
                        int *iwork, int *liwork, int *info);
FBR_EXPORT void zhbevd_(char *jobz, char *uplo, int *n, int *kd, double _Complex *ab, int *ldab, double *w,
                        double _Complex *z, int *ldz, double _Complex *work, int *lwork, double *rwork, int *lrwork,
                        int *iwork, int *liwork, int *info);
FBR_EXPORT void ssbevx_(char *jobz, char *range, char *uplo, int *n, int *kd, float *ab, int *ldab, float *q, int *ldq,
                        float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float *z, int *ldz,
                        float *work, int *iwork, int *ifail, int *info);
FBR_EXPORT void dsbevx_(char *jobz, char *range, char *uplo, int *n, int *kd, double *ab, int *ldab, double *q,
                        int *ldq, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w,
                        double *z, int *ldz, double *work, int *iwork, int *ifail, int *info);
FBR_EXPORT void chbevx_(char *jobz, char *range, char *uplo, int *n, int *kd, float _Complex *ab, int *ldab,
                        float _Complex *q, int *ldq, float *vl, float *vu, int *il, int *iu, float *abstol, int *m,
                        float *w, float _Complex *z, int *ldz, float _Complex *work, float *rwork, int *iwork,
                        int *ifail, int *info);
FBR_EXPORT void zhbevx_(char *jobz, char *range, char *uplo, int *n, int *kd, double _Complex *ab, int *ldab,
                        double _Complex *q, int *ldq, double *vl, double *vu, int *il, int *iu, double *abstol, int *m,
                        double *w, double _Complex *z, int *ldz, double _Complex *work, double *rwork, int *iwork,
                        int *ifail, int *info);
FBR_EXPORT void ssygv_(int *itype, const char *jobz, const char *uplo, int *n, float *a, int *lda, float *b, int *ldb,
                       float *w, float *work, int *lwork, int *info);
FBR_EXPORT void dsygv_(int *itype, const char *jobz, const char *uplo, int *n, double *a, int *lda, double *b, int *ldb,
                       double *w, double *work, int *lwork, int *info);
FBR_EXPORT void csygv_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda,
                       float _Complex *b, int *ldb, float *w, float _Complex *work, int *lwork, float *rwork,
                       int *info);
FBR_EXPORT void zsygv_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda,
                       double _Complex *b, int *ldb, double *w, double _Complex *work, int *lwork, double *rwork,
                       int *info);
FBR_EXPORT void ssygvd_(int *itype, const char *jobz, const char *uplo, int *n, float *a, int *lda, float *b, int *ldb,
                        float *w, float *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void dsygvd_(int *itype, const char *jobz, const char *uplo, int *n, double *a, int *lda, double *b,
                        int *ldb, double *w, double *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void csygvd_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda,
                        float _Complex *b, int *ldb, float *w, float _Complex *work, int *lwork, float *rwork,
                        int *lrwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void zsygvd_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda,
                        double _Complex *b, int *ldb, double *w, double _Complex *work, int *lwork, double *rwork,
                        int *lrwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void ssygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, float *a, int *lda,
                        float *b, int *ldb, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w,
                        float *z, int *ldz, float *work, int *lwork, int *iwork, int *ifail, int *info);
FBR_EXPORT void dsygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, double *a, int *lda,
                        double *b, int *ldb, double *vl, double *vu, int *il, int *iu, double *abstol, int *m,
                        double *w, double *z, int *ldz, double *work, int *lwork, int *iwork, int *ifail, int *info);
FBR_EXPORT void csygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, float _Complex *a,
                        int *lda, float _Complex *b, int *ldb, float *vl, float *vu, int *il, int *iu, float *abstol,
                        int *m, float *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork,
                        int *iwork, int *ifail, int *info);
FBR_EXPORT void zsygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, double _Complex *a,
                        int *lda, double _Complex *b, int *ldb, double *vl, double *vu, int *il, int *iu,
                        double *abstol, int *m, double *w, double _Complex *z, int *ldz, double _Complex *work,
                        int *lwork, double *rwork, int *iwork, int *ifail, int *info);
FBR_EXPORT void chegv_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda,
                       float _Complex *b, int *ldb, float *w, float _Complex *work, int *lwork, float *rwork,
                       int *info);
FBR_EXPORT void zhegv_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda,
                       double _Complex *b, int *ldb, double *w, double _Complex *work, int *lwork, double *rwork,
                       int *info);
FBR_EXPORT void chegvd_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda,
                        float _Complex *b, int *ldb, float *w, float _Complex *work, int *lwork, float *rwork,
                        int *lrwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void zhegvd_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda,
                        double _Complex *b, int *ldb, double *w, double _Complex *work, int *lwork, double *rwork,
                        int *lrwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void chegvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, float _Complex *a,
                        int *lda, float _Complex *b, int *ldb, float *vl, float *vu, int *il, int *iu, float *abstol,
                        int *m, float *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork,
                        int *iwork, int *ifail, int *info);
FBR_EXPORT void zhegvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, double _Complex *a,
                        int *lda, double _Complex *b, int *ldb, double *vl, double *vu, int *il, int *iu,
                        double *abstol, int *m, double *w, double _Complex *z, int *ldz, double _Complex *work,
                        int *lwork, double *rwork, int *iwork, int *ifail, int *info);
FBR_EXPORT void sspgv_(int *itype, char *jobz, char *uplo, int *n, float *ap, float *bp, float *w, float *z, int *ldz,
                       float *work, int *info);
FBR_EXPORT void dspgv_(int *itype, char *jobz, char *uplo, int *n, double *ap, double *bp, double *w, double *z,
                       int *ldz, double *work, int *info);
FBR_EXPORT void chpgv_(int *itype, char *jobz, char *uplo, int *n, float _Complex *ap, float _Complex *bp, float *w,
                       float _Complex *z, int *ldz, float _Complex *work, float *rwork, int *info);
FBR_EXPORT void zhpgv_(int *itype, char *jobz, char *uplo, int *n, double _Complex *ap, double _Complex *bp, double *w,
                       double _Complex *z, int *ldz, double _Complex *work, double *rwork, int *info);
FBR_EXPORT void sspgvd_(int *itype, char *jobz, char *uplo, int *n, float *ap, float *bp, float *w, float *z, int *ldz,
                        float *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void dspgvd_(int *itype, char *jobz, char *uplo, int *n, double *ap, double *bp, double *w, double *z,
                        int *ldz, double *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void chpgvd_(int *itype, char *jobz, char *uplo, int *n, float _Complex *ap, float _Complex *bp, float *w,
                        float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork, int *lrwork,
                        int *iwork, int *liwork, int *info);
FBR_EXPORT void zhpgvd_(int *itype, char *jobz, char *uplo, int *n, double _Complex *ap, double _Complex *bp, double *w,
                        double _Complex *z, int *ldz, double _Complex *work, int *lwork, double *rwork, int *lrwork,
                        int *iwork, int *liwork, int *info);
FBR_EXPORT void sspgvx_(int *itype, char *jobz, char *range, char *uplo, int *n, float *ap, float *bp, float *vl,
                        float *vu, int *il, int *iu, float *abstol, int *m, float *w, float *z, int *ldz, float *work,
                        int *iwork, int *ifail, int *info);
FBR_EXPORT void dspgvx_(int *itype, char *jobz, char *range, char *uplo, int *n, double *ap, double *bp, double *vl,
                        double *vu, int *il, int *iu, double *abstol, int *m, double *w, double *z, int *ldz,
                        double *work, int *iwork, int *ifail, int *info);
FBR_EXPORT void chpgvx_(int *itype, char *jobz, char *range, char *uplo, int *n, float _Complex *ap, float _Complex *bp,
                        float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float _Complex *z,
                        int *ldz, float _Complex *work, float *rwork, int *iwork, int *ifail, int *info);
FBR_EXPORT void zhpgvx_(int *itype, char *jobz, char *range, char *uplo, int *n, double _Complex *ap,
                        double _Complex *bp, double *vl, double *vu, int *il, int *iu, double *abstol, int *m,
                        double *w, double _Complex *z, int *ldz, double _Complex *work, double *rwork, int *iwork,
                        int *ifail, int *info);
FBR_EXPORT void ssbgv_(char *jobz, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb,
                       float *w, float *z, int *ldz, float *work, int *info);
FBR_EXPORT void dsbgv_(char *jobz, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb, int *ldbb,
                       double *w, double *z, int *ldz, double *work, int *info);
FBR_EXPORT void chbgv_(char *jobz, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab,
                       float _Complex *bb, int *ldbb, float *w, float _Complex *z, int *ldz, float _Complex *work,
                       float *rwork, int *info);
FBR_EXPORT void zhbgv_(char *jobz, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab,
                       double _Complex *bb, int *ldbb, double *w, double _Complex *z, int *ldz, double _Complex *work,
                       double *rwork, int *info);
FBR_EXPORT void ssbgvd_(char *jobz, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb,
                        float *w, float *z, int *ldz, float *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void dsbgvd_(char *jobz, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb, int *ldbb,
                        double *w, double *z, int *ldz, double *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void chbgvd_(char *jobz, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab,
                        float _Complex *bb, int *ldbb, float *w, float _Complex *z, int *ldz, float _Complex *work,
                        int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void zhbgvd_(char *jobz, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab,
                        double _Complex *bb, int *ldbb, double *w, double _Complex *z, int *ldz, double _Complex *work,
                        int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void ssbgvx_(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb,
                        int *ldbb, float *q, int *ldq, float *vl, float *vu, int *il, int *iu, float *abstol, int *m,
                        float *w, float *z, int *ldz, float *work, int *iwork, int *ifail, int *info);
FBR_EXPORT void dsbgvx_(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab,
                        double *bb, int *ldbb, double *q, int *ldq, double *vl, double *vu, int *il, int *iu,
                        double *abstol, int *m, double *w, double *z, int *ldz, double *work, int *iwork, int *ifail,
                        int *info);
FBR_EXPORT void chbgvx_(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab,
                        float _Complex *bb, int *ldbb, float _Complex *q, int *ldq, float *vl, float *vu, int *il,
                        int *iu, float *abstol, int *m, float *w, float _Complex *z, int *ldz, float _Complex *work,
                        float *rwork, int *iwork, int *ifail, int *info);
FBR_EXPORT void zhbgvx_(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab,
                        double _Complex *bb, int *ldbb, double _Complex *q, int *ldq, double *vl, double *vu, int *il,
                        int *iu, double *abstol, int *m, double *w, double _Complex *z, int *ldz, double _Complex *work,
                        double *rwork, int *iwork, int *ifail, int *info);
void zgerq2_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work, int *info);
void zgerqf_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work, int *lwork,
             int *info);
void ztzrzf_(int *m, int *n, double _Complex *A, int *lda, double _Complex *tau, double _Complex *work, int *lwork,
             int *info);
void zgtrfs_(char *trans, int *n, int *nrhs, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *dlf, double _Complex *df, double _Complex *duf, double _Complex *du2, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info); void zgtrfs(char *trans, int *n, int *nrhs, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *dlf, double _Complex *df, double _Complex *duf, double _Complex *du2, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void clacrt_(int *n, float _Complex *cx, int *incx, float _Complex *cy, int *incy, float _Complex *c,
             float _Complex *s);
void zlacrt_(int *n, double _Complex *cx, int *incx, double _Complex *cy, int *incy, double _Complex *c,
             double _Complex *s);
void zpbrfs_(char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *afb, int *ldafb, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info); void zpbrfs(char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *afb, int *ldafb, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void zptcon_(const int *n, const double *d, const double _Complex *e, const double *anorm, double *rcond, double *work,
             int *info);
void zpttrf_(int *n, double *d, double _Complex *e, int *info);
void zpttrs_(const char *uplo, const int *n, const int *nrhs, const double *d, const double _Complex *e,
             double _Complex *b, const int *ldb, int *info);
void zptrfs_(char *uplo, int *n, int *nrhs, double *d, double _Complex *e, double *df, double _Complex *ef, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info); void zptrfs(char *uplo, int *n, int *nrhs, double *d, double _Complex *e, double *df, double _Complex *ef, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void zung2l_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau, double _Complex *work,
             int *info);
void zungl2_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau, double _Complex *work,
             int *info);
void zunglq_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau, double _Complex *work,
             int *lwork, int *info);
void zungql_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau, double _Complex *work,
             int *lwork, int *info);
void zunmbr_(char *vect, char *side, char *trans, int *m, int *n, int *k, double _Complex *a, int *lda,
             double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info);
void zunmql_(char *side, char *trans, int *m, int *n, int *k, const double _Complex *a, int *lda,
             const double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info);
void zunmlq_(char *side, char *trans, int *m, int *n, int *k, const double _Complex *a, int *lda,
             const double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info);
void zunmr3_(char *side, char *trans, int *m, int *n, int *k, int *l, const double _Complex *a, int *lda,
             const double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *info);
void zunmqr_(const char *side, const char *trans, int *m, int *n, int *k, const double _Complex *a, int *lda,
             const double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info);
void zunmrz_(char *side, char *trans, int *m, int *n, int *k, int *l, const double _Complex *a, int *lda,
             const double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info);
void zungr2_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau, double _Complex *work,
             int *info);
void zungrq_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau, double _Complex *work,
             int *lwork, int *info);
void zunmrq_(char *side, char *trans, int *m, int *n, int *k, double _Complex *a, int *lda, double _Complex *tau,
             double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info);
void dormr3_(char *side, char *trans, int *m, int *n, int *k, int *l, const double *a, int *lda, const double *tau,
             double *c, int *ldc, double *work, int *info);
void dormrz_(char *side, char *trans, int *m, int *n, int *k, int *l, const double *a, int *lda, const double *tau,
             double *c, int *ldc, double *work, int *lwork, int *info);
void sormr3_(char *side, char *trans, int *m, int *n, int *k, int *l, const float *a, int *lda, const float *tau,
             float *c, int *ldc, float *work, int *info);
void sormrz_(char *side, char *trans, int *m, int *n, int *k, int *l, const float *a, int *lda, const float *tau,
             float *c, int *ldc, float *work, int *lwork, int *info);
/* === End auto-generated === */
/* Auto-generated no-underscore LAPACK C aliases */
/* end Auto-generated no-underscore LAPACK C aliases */

/* Non-void return type LAPACK aliases (norm, machine param functions) */
double dlamch(const char *cmach);
double dlapy2(double *x, double *y);
double dlapy3(double *x, double *y, double *z);
int dlasq6(int *i0, int *n0, double *z, int *pp);
float slamch(const char *cmach);
float slapy2(float *x, float *y);
float slapy3(float *x, float *y, float *z);
int slasq6(int *i0, int *n0, float *z, int *pp);
double znrm2(const int *n_ptr, const double _Complex *x, const int *incx_ptr);
/* end non-void LAPACK aliases */

/* Forward declarations for recently-added implementations */
void ctrtrs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const float _Complex *a, int *lda, float _Complex *b, int *ldb, int *info);
void ztrtrs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const double _Complex *a, int *lda, double _Complex *b, int *ldb, int *info);
void stbtrs_(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *b, int *ldb, int *info);
void dtbtrs_(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *b, int *ldb, int *info);
void ctbtrs_(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *b, int *ldb, int *info);
void ztbtrs_(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *b, int *ldb, int *info);
void sggsvd_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, float *a, int *lda, float *b,
             int *ldb, float *alpha, float *beta, float *u, int *ldu, float *v, int *ldv, float *q, int *ldq,
             float *work, int *iwork, int *info);
void dggsvd_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, double *a, int *lda, double *b,
             int *ldb, double *alpha, double *beta, double *u, int *ldu, double *v, int *ldv, double *q, int *ldq,
             double *work, int *iwork, int *info);
void cggsvd_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, float _Complex *a, int *lda,
             float _Complex *b, int *ldb, float *alpha, float *beta, float _Complex *u, int *ldu, float _Complex *v,
             int *ldv, float _Complex *q, int *ldq, float _Complex *work, int *lwork, float *rwork, int *iwork,
             int *info);
void zggsvd_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, double _Complex *a, int *lda,
             double _Complex *b, int *ldb, double *alpha, double *beta, double _Complex *u, int *ldu,
             double _Complex *v, int *ldv, double _Complex *q, int *ldq, double _Complex *work, int *lwork,
             double *rwork, int *iwork, int *info);
void sggsvd3_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, float *a, int *lda, float *b,
              int *ldb, float *alpha, float *beta, float *u, int *ldu, float *v, int *ldv, float *q, int *ldq,
              float *work, int *lwork, int *iwork, int *info);
void dggsvd3_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, double *a, int *lda,
              double *b, int *ldb, double *alpha, double *beta, double *u, int *ldu, double *v, int *ldv, double *q,
              int *ldq, double *work, int *lwork, int *iwork, int *info);
void cggsvd3_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, float _Complex *a, int *lda,
              float _Complex *b, int *ldb, float *alpha, float *beta, float _Complex *u, int *ldu, float _Complex *v,
              int *ldv, float _Complex *q, int *ldq, float _Complex *work, int *lwork, float *rwork, int *iwork,
              int *info);
void zggsvd3_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, double _Complex *a, int *lda,
              double _Complex *b, int *ldb, double *alpha, double *beta, double _Complex *u, int *ldu,
              double _Complex *v, int *ldv, double _Complex *q, int *ldq, double _Complex *work, int *lwork,
              double *rwork, int *iwork, int *info);
void stgexc_(int *wantq, int *wantz, int *n, float *a, int *lda, float *b, int *ldb, float *q, int *ldq, float *z,
             int *ldz, int *ifst, int *ilst, float *work, int *lwork, int *info);
void dtgexc_(int *wantq, int *wantz, int *n, double *a, int *lda, double *b, int *ldb, double *q, int *ldq, double *z,
             int *ldz, int *ifst, int *ilst, double *work, int *lwork, int *info);
void stgsen_(const int *ijob, const int *wantq, const int *wantz, const int *select, const int *n, float *s,
             const int *lds, float *t, const int *ldt, float *alphar, float *alphai, float *beta, float *q,
             const int *ldq, float *z, const int *ldz, int *m, float *pl, float *pr, float *dif, float *work,
             const int *lwork, int *iwork, const int *liwork, int *info);
void dtgsen_(const int *ijob, const int *wantq, const int *wantz, const int *select, const int *n, double *s,
             const int *lds, double *t, const int *ldt, double *alphar, double *alphai, double *beta, double *q,
             const int *ldq, double *z, const int *ldz, int *m, double *pl, double *pr, double *dif, double *work,
             const int *lwork, int *iwork, const int *liwork, int *info);
void ztgexc_(int *wantq, int *wantz, int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb,
             double _Complex *q, int *ldq, double _Complex *z, int *ldz, int *ifst, int *ilst, int *info);
void ztgsen_(int *ijob, int *wantq, int *wantz, const int *select, int *n, double _Complex *a, int *lda,
             double _Complex *b, int *ldb, double _Complex *alpha, double *beta, double _Complex *q, int *ldq,
             double _Complex *z, int *ldz, int *m, double *pl, double *pr, double *dif, double _Complex *work,
             int *lwork, int *iwork, int *liwork, int *info);
void ztgsja_(const char *jobu, const char *jobv, const char *jobq, const int *m, const int *p, const int *n,
             const int *k, const int *l, double _Complex *a, const int *lda, double _Complex *b, const int *ldb,
             const double *tola, const double *tolb, double *alpha, double *beta, double _Complex *u, const int *ldu,
             double _Complex *v, const int *ldv, double _Complex *q, const int *ldq, double _Complex *work, int *ncycle,
             int *info);
void ztgsy2_(char *trans, int *ijob, int *m, int *n, const double _Complex *a, int *lda, const double _Complex *b,
             int *ldb, double _Complex *c, int *ldc, const double _Complex *d, int *ldd, const double _Complex *e,
             int *lde, double _Complex *f, int *ldf, double *scale, double *rdsum, double *rdscal, int *iwork, int *pq,
             int *info);
void ztgsyl_(char *trans, int *ijob, int *m, int *n, const double _Complex *a, int *lda, const double _Complex *b,
             int *ldb, double _Complex *c, int *ldc, const double _Complex *d, int *ldd, const double _Complex *e,
             int *lde, double _Complex *f, int *ldf, double *scale, double *dif, double _Complex *work, int *lwork,
             int *iwork, int *info);
void stgsy2_(char *trans, int *ijob, int *m, int *n, const float *a, int *lda, const float *b, int *ldb, float *c,
             int *ldc, const float *d, int *ldd, const float *e, int *lde, float *f, int *ldf, float *scale,
             float *rdsum, float *rdscal, int *iwork, int *pq, int *info);
void dtgsy2_(char *trans, int *ijob, int *m, int *n, const double *a, int *lda, const double *b, int *ldb, double *c,
             int *ldc, const double *d, int *ldd, const double *e, int *lde, double *f, int *ldf, double *scale,
             double *rdsum, double *rdscal, int *iwork, int *pq, int *info);
void stgsyl_(char *trans, int *ijob, int *m, int *n, const float *a, int *lda, const float *b, int *ldb, float *c,
             int *ldc, const float *d, int *ldd, const float *e, int *lde, float *f, int *ldf, float *scale, float *dif,
             float *work, int *lwork, int *iwork, int *info);
void dtgsyl_(char *trans, int *ijob, int *m, int *n, const double *a, int *lda, const double *b, int *ldb, double *c,
             int *ldc, const double *d, int *ldd, const double *e, int *lde, double *f, int *ldf, double *scale,
             double *dif, double *work, int *lwork, int *iwork, int *info);
void ctgexc_(int *wantq, int *wantz, int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb,
             float _Complex *q, int *ldq, float _Complex *z, int *ldz, int *ifst, int *ilst, int *info);
void ctgsen_(int *ijob, int *wantq, int *wantz, const int *select, int *n, float _Complex *a, int *lda,
             float _Complex *b, int *ldb, float _Complex *alpha, float *beta, float _Complex *q, int *ldq,
             float _Complex *z, int *ldz, int *m, float *pl, float *pr, float *dif, float _Complex *work, int *lwork,
             int *iwork, int *liwork, int *info);
void ctgsja_(const char *jobu, const char *jobv, const char *jobq, const int *m, const int *p, const int *n,
             const int *k, const int *l, float _Complex *a, const int *lda, float _Complex *b, const int *ldb,
             const float *tola, const float *tolb, float *alpha, float *beta, float _Complex *u, const int *ldu,
             float _Complex *v, const int *ldv, float _Complex *q, const int *ldq, float _Complex *work, int *ncycle,
             int *info);
void ctgsy2_(char *trans, int *ijob, int *m, int *n, const float _Complex *a, int *lda, const float _Complex *b,
             int *ldb, float _Complex *c, int *ldc, const float _Complex *d, int *ldd, const float _Complex *e,
             int *lde, float _Complex *f, int *ldf, float *scale, float *rdsum, float *rdscal, int *iwork, int *pq,
             int *info);
void ctgsyl_(char *trans, int *ijob, int *m, int *n, const float _Complex *a, int *lda, const float _Complex *b,
             int *ldb, float _Complex *c, int *ldc, const float _Complex *d, int *ldd, const float _Complex *e,
             int *lde, float _Complex *f, int *ldf, float *scale, float *dif, float _Complex *work, int *lwork,
             int *iwork, int *info);
void stprfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, float *ap, float *b, int *ldb,
             float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
void dtprfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, double *ap, double *b, int *ldb,
             double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);
void ctprfs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, float _Complex *ap, float _Complex *b, int *ldb,
             float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void ztprfs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, double _Complex *ap, double _Complex *b, int *ldb,
             double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void stptri_(const char *uplo, const char *diag, const int *n, float *ap, int *info);
void dtptri_(const char *uplo, const char *diag, const int *n, double *ap, int *info);
void stptrs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, float *ap, float *b, int *ldb, int *info);
void dtptrs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, double *ap, double *b, int *ldb, int *info);
void ctptrs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, float _Complex *ap, float _Complex *b, int *ldb, int *info);
void ztptrs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, double _Complex *ap, double _Complex *b, int *ldb, int *info);
void strcon_(const char *norm, const char *uplo, const char *diag, int *n, const float *a, int *lda, float *rcond,
             float *work, int *iwork, int *info);
void dtrcon_(const char *norm, const char *uplo, const char *diag, int *n, const double *a, int *lda, double *rcond,
             double *work, int *iwork, int *info);
void ctrcon_(const char *norm, const char *uplo, const char *diag, int *n, const float _Complex *a, int *lda,
             float *rcond, float _Complex *work, float *rwork, int *info);
void ztrcon_(const char *norm, const char *uplo, const char *diag, int *n, const double _Complex *a, int *lda,
             double *rcond, double _Complex *work, double *rwork, int *info);
void strtri_(const char *uplo, const char *diag, const int *n, float *a, const int *lda, int *info);
void dtrtri_(const char *uplo, const char *diag, const int *n, double *a, const int *lda, int *info);
void ctrtri_(const char *uplo, const char *diag, int *n, float _Complex *a, int *lda, int *info);
void ztrtri_(const char *uplo, const char *diag, int *n, double _Complex *a, int *lda, int *info);
void sbdqri_(int *n, float *d, float *e, float *u, int *ldu, float *v, int *ldv, float *work, int *info);
void sbdsdc_(char *uplo, char *compq, int *n, float *d, float *e, float *u, int *ldu, float *vt, int *ldvt, float *q,
             int *iq, float *work, int *iwork, int *info);
void sbdsqr_(const char *uplo, const int *n, const int *ncvt, const int *nru, const int *ncc, float *d, float *e,
             float *vt, const int *ldvt, float *u, const int *ldu, float *c, const int *ldc, float *work, int *info);
void sarno_(int *m, int *n, int *k, float *a, int *lda, float *v, int *ldv, float *h, int *ldh, float *work, int *info);
void darno_(int *m, int *n, int *k, double *a, int *lda, double *v, int *ldv, double *h, int *ldh, double *work,
            int *info);
void carno_(int *m, int *n, int *k, float _Complex *a, int *lda, float _Complex *v, int *ldv, float _Complex *h,
            int *ldh, float _Complex *work, int *info);
void ckry_(int *n, float _Complex *a, int *lda, float _Complex *x, int *incx, float _Complex *y, int *incy, int *k,
           float _Complex *aky, int *ldaky, float *rcond, float _Complex *work, int *info);
void ccher1_(char *uplo, int *n, float *alpha, float _Complex *x, int *incx, float _Complex *a, int *lda);
void ccher2_(char *uplo, int *n, float _Complex *alpha, float _Complex *x, int *incx, float _Complex *y, int *incy,
             float _Complex *a, int *lda);
void ccycl_(int *m, int *n, float _Complex *a, int *lda, int *shift, int *info);
void cgivnm_(float _Complex *a, float _Complex *b, float *c, float _Complex *s, float _Complex *r);
void clll_(int *m, int *n, float _Complex *a, int *lda, int *r, float *s, float _Complex *u, int *ldu,
           float _Complex *v, int *ldv, int *info);
void cmatexp_(int *n, float _Complex *a, int *lda, float _Complex *expa, int *ldexpa, int *info);
void cmatpow_(int *n, float _Complex *a, int *lda, float *p, float _Complex *result, int *ldresult, int *info);
void cpmd_(int *n, float _Complex *x, int *incx, float _Complex *y, int *incy, float *dist, int *info);
void cwilk_(char *side, char *uvs, int *m, int *n, float _Complex *c, float _Complex *v, float _Complex *pivot,
            int *info);
void cyrfs_(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf, int *ipiv,
            float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work,
            float *rwork, int *info);
void cbdqri_(int *n, float *d, float *e, float _Complex *u, int *ldu, float _Complex *v, int *ldv, float *work,
             int *info);
void cbdsqr_(char *uplo, int *n, int *ncvt, int *nru, int *ncc, float *d, float *e, float _Complex *vt, int *ldvt,
             float _Complex *u, int *ldu, float _Complex *c, int *ldc, float *rwork, int *info);
void zarno_(int *m, int *n, int *k, double _Complex *a, int *lda, double _Complex *v, int *ldv, double _Complex *h,
            int *ldh, double _Complex *work, int *info);
void zkry_(int *n, double _Complex *a, int *lda, double _Complex *x, int *incx, double _Complex *y, int *incy, int *k,
           double _Complex *aky, int *ldaky, double *rcond, double _Complex *work, int *info);
void zcher1_(char *uplo, int *n, double *alpha, double _Complex *x, int *incx, double _Complex *a, int *lda);
void zcher2_(char *uplo, int *n, double _Complex *alpha, double _Complex *x, int *incx, double _Complex *y, int *incy,
             double _Complex *a, int *lda);
void zcycl_(int *m, int *n, double _Complex *a, int *lda, int *shift, int *info);
void zlll_(int *m, int *n, double _Complex *a, int *lda, int *r, double *s, double _Complex *u, int *ldu,
           double _Complex *v, int *ldv, int *info);
void zmatexp_(int *n, double _Complex *a, int *lda, double _Complex *expa, int *ldexpa, int *info);
void zmatpow_(int *n, double _Complex *a, int *lda, double *p, double _Complex *result, int *ldresult, int *info);
void zbdqri_(int *n, double *d, double *e, double _Complex *u, int *ldu, double _Complex *v, int *ldv, double *work,
             int *info);
void dbdqri_(int *n, double *d, double *e, double *u, int *ldu, double *v, int *ldv, double *work, int *info);
void dbdsdc_(char *uplo, char *compq, int *n, double *d, double *e, double *u, int *ldu, double *vt, int *ldvt,
             double *q, int *iq, double *work, int *iwork, int *info);
void dbdsqr_(const char *uplo, const int *n, const int *ncvt, const int *nru, const int *ncc, double *d, double *e,
             double *vt, const int *ldvt, double *u, const int *ldu, double *c, const int *ldc, double *work,
             int *info);
void zbdsqr_(char *uplo, int *n, int *ncvt, int *nru, int *ncc, double *d, double *e, double _Complex *vt, int *ldvt,
             double _Complex *u, int *ldu, double _Complex *c, int *ldc, double *rwork, int *info);
void str2sy_(char *uplo, char *trans, int *n, float *a, int *lda, float *b, int *ldb, int *info);
void strexc_(const char *compq, const int *n, float *t, const int *ldt, float *q, const int *ldq, int *ifst, int *ilst,
             float *work, int *info);
void strfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, float *a, int *lda, float *b,
            int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
void strsen_(const char *compq, const char *select, const int *n, float *t, const int *ldt, float *q, const int *ldq,
             float *w, int *m, float *s, float *sep, float *work, const int *lwork, int *iwork, const int *liwork,
             int *info);
void dtr2sy_(char *uplo, char *diag, int *n, double *a, int *lda, double *b, int *ldb);
void dtrexc_(const char *compq, const int *n, double *t, const int *ldt, double *q, const int *ldq, int *ifst,
             int *ilst, double *work, int *info);
void dtrfs_(const char *uplo, const char *trans, const char *diag, const int *n, const int *nrhs, const double *a,
            const int *lda, const double *b, const int *ldb, double *x, const int *ldx, double *ferr, double *berr,
            double *work, int *iwork, int *info);
void dtrsen_(const char *compq, const char *select, const int *n, double *t, const int *ldt, double *q, const int *ldq,
             double *w, int *m, double *s, double *sep, double *work, const int *lwork, int *iwork, const int *liwork,
             int *info);
void strtf2_(const char *transr, const char *uplo, const char *diag, const int *n, float *a, const int *lda, int *info);
void dtrtf2_(const char *transr, const char *uplo, const char *diag, const int *n, double *a, const int *lda,
             int *info);
void ctr2sy_(char *uplo, char *diag, int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb);
void ctrexc_(const char *compq, const int *n, float _Complex *t, const int *ldt, float _Complex *q, const int *ldq,
             int *ifst, int *ilst, int *info);
void ctrsen_(const char *compq, const char *select, const int *n, float _Complex *t, const int *ldt, float _Complex *q,
             const int *ldq, float _Complex *w, int *m, float *s, float *sep, float _Complex *work, const int *lwork,
             int *iwork, const int *liwork, int *info);
void ztr2sy_(char *uplo, char *diag, int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb);
void ztrexc_(const char *compq, const int *n, double _Complex *t, const int *ldt, double _Complex *q, const int *ldq,
             int *ifst, int *ilst, int *info);
void ztrfs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b,
            int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork,
            int *info);
void ztrord_(const char *compq, int (*select)(const double _Complex *), const int *n, double _Complex *t,
             const int *ldt, double _Complex *q, const int *ldq, double _Complex *w, int *m, double *s, double *sep,
             double _Complex *work, const int *lwork, int *info);
void ztrsen_(const char *compq, const char *select, const int *n, double _Complex *t, const int *ldt,
             double _Complex *q, const int *ldq, double _Complex *w, int *m, double *s, double *sep,
             double _Complex *work, const int *lwork, int *iwork, const int *liwork, int *info);
void stbcon_(char *norm, char *uplo, char *diag, int *n, int *kd, float *ab, int *ldab, float *rcond, float *work, int *iwork, int *info);
void dtbcon_(char *norm, char *uplo, char *diag, int *n, int *kd, double *ab, int *ldab, double *rcond, double *work, int *iwork, int *info);
void ctbcon_(char *norm, char *uplo, char *diag, int *n, int *kd, float _Complex *ab, int *ldab, float *rcond,
             float _Complex *work, float *rwork, int *info);
void ctpcon_(char *norm, char *uplo, char *diag, int *n, float _Complex *ap, float *rcond, float _Complex *work,
             float *rwork, int *info);
void ctptri_(const char *uplo, const char *diag, const int *n, float _Complex *ap, int *info);
void ctrrfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const float _Complex *a,
             int *lda, const float _Complex *b, int *ldb, const float _Complex *x, int *ldx, float *ferr, float *berr,
             float _Complex *work, float *rwork, int *info);
void ctrevc_(char *side, char *howmny, int *select, int *n, const float _Complex *t, int *ldt, float _Complex *vl,
             int *ldvl, float _Complex *vr, int *ldvr, int *mm, int *m, float _Complex *work, float *rwork, int *info);
void ztbcon_(char *norm, char *uplo, char *diag, int *n, int *kd, double _Complex *ab, int *ldab, double *rcond,
             double _Complex *work, double *rwork, int *info);
void ztpcon_(char *norm, char *uplo, char *diag, int *n, double _Complex *ap, double *rcond, double _Complex *work,
             double *rwork, int *info);
void ztptri_(const char *uplo, const char *diag, const int *n, double _Complex *ap, int *info);
void stbrfs_(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *b, int *ldb,
             float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
void dtbrfs_(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *b,
             int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);
void strrfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const float *a, int *lda,
             const float *b, int *ldb, const float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork,
             int *info);
void dtrrfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const double *a, int *lda,
             const double *b, int *ldb, const double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork,
             int *info);
void ztrrfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const double _Complex *a,
             int *lda, const double _Complex *b, int *ldb, const double _Complex *x, int *ldx, double *ferr,
             double *berr, double _Complex *work, double *rwork, int *info);
FBR_EXPORT void slaqtr_(const int *ltran, const int *lreal, const int *n, const float *t, const int *ldt,
                        const float *b, const float *w, float *scale, float *x, float *work, int *info);
FBR_EXPORT void dlaqtr_(const int *ltran, const int *lreal, const int *n, const double *t, const int *ldt,
                        const double *b, const double *w, double *scale, double *x, double *work, int *info);
void strevc_(char *side, char *howmny, int *select, int *n, const float *t, int *ldt, float *vl, int *ldvl, float *vr,
             int *ldvr, int *mm, int *m, float *work, int *info);
void dtrevc_(char *side, char *howmny, int *select, int *n, const double *t, int *ldt, double *vl, int *ldvl,
             double *vr, int *ldvr, int *mm, int *m, double *work, int *info);
void ztrevc_(char *side, char *howmny, int *select, int *n, const double _Complex *t, int *ldt, double _Complex *vl,
             int *ldvl, double _Complex *vr, int *ldvr, int *mm, int *m, double _Complex *work, double *rwork,
             int *info);
void sptrfs_(const char *uplo, const char *trans, const char *diag, const int *n, const int *nrhs, const float *ap,
             const float *b, const int *ldb, float *x, const int *ldx, float *ferr, float *berr, float *work,
             int *info);
void dptrfs_(const char *uplo, const char *trans, const char *diag, const int *n, const int *nrhs, const double *ap,
             const double *b, const int *ldb, double *x, const int *ldx, double *ferr, double *berr, double *work,
             int *info);
void sptcon_(const int *n, const float *d, const float *e, const float *anorm, float *rcond, float *work, int *info);
void dptcon_(const int *n, const double *d, const double *e, const double *anorm, double *rcond, double *work,
             int *info);
void cptsv_(int *n, int *nrhs, float *d, float _Complex *e, float _Complex *b, int *ldb, int *info);
void zptsv_(int *n, int *nrhs, double *d, double _Complex *e, double _Complex *b, int *ldb, int *info);
void cptsvx_(char *fact, int *n, int *nrhs, float *d, float _Complex *e, float *df, float _Complex *ef,
             float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr,
             float _Complex *work, float *rwork, int *info);
void zptsvx_(char *fact, int *n, int *nrhs, double *d, double _Complex *e, double *df, double _Complex *ef,
             double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond, double *ferr, double *berr,
             double _Complex *work, double *rwork, int *info);
void sptsv_(const int *n, const int *nrhs, float *d, float *e, float *b, const int *ldb, int *info);
void dptsv_(const int *n, const int *nrhs, double *d, double *e, double *b, const int *ldb, int *info);
void sptsvx_(char *fact, int *n, int *nrhs, float *d, float *e, float *df, float *ef, float *b, int *ldb, float *x,
             int *ldx, float *rcond, float *ferr, float *berr, float *work, int *info);
void dptsvx_(char *fact, int *n, int *nrhs, double *d, double *e, double *df, double *ef, double *b, int *ldb,
             double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work, int *info);
void spttrf_(const int *n, float *d, float *e, int *info);
void dpttrf_(const int *n, double *d, double *e, int *info);
void spttrs_(const int *n, const int *nrhs, const float *d, const float *e, float *b, const int *ldb, int *info);
void dpttrs_(const int *n, const int *nrhs, const double *d, const double *e, double *b, const int *ldb, int *info);
void stpcon_(char *norm, char *uplo, char *diag, int *n, float *ap, float *rcond, float *work, int *iwork, int *info);
void dtpcon_(char *norm, char *uplo, char *diag, int *n, double *ap, double *rcond, double *work, int *iwork, int *info);
void sgecon_(const char *norm, int *n, const float *a, int *lda, float *anorm, float *rcond, float *work, int *iwork,
             int *info);
void dgecon_(const char *norm, int *n, const double *a, int *lda, double *anorm, double *rcond, double *work,
             int *iwork, int *info);
void sgerfs_(const char *trans, const int *n, const int *nrhs, const float *A, const int *lda, const float *AF,
             const int *ldaf, const int *ipiv, const float *B, const int *ldb, float *X, const int *ldx, float *ferr,
             float *berr, float *work, int *iwork, int *info);
void dgerfs_(const char *trans, const int *n, const int *nrhs, const double *A, const int *lda, const double *AF,
             const int *ldaf, const int *ipiv, const double *B, const int *ldb, double *X, const int *ldx, double *ferr,
             double *berr, double *work, int *iwork, int *info);
void cgerfs_(const char *trans, int *n, int *nrhs, const float _Complex *a, int *lda, const float _Complex *af,
             int *ldaf, int *ipiv, const float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr,
             float *berr, float _Complex *work, float *rwork, int *info);
void zgerfs_(const char *trans, int *n, int *nrhs, const double _Complex *a, int *lda, const double _Complex *af,
             int *ldaf, int *ipiv, const double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr,
             double *berr, double _Complex *work, double *rwork, int *info);
void sgerfsx_(char *trans, char *equed, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv,
              float *r, float *c, float *b, int *ldb, float *x, int *ldx, float *rcond, float *berr,
              int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp, int *nparams, float *params, float *work,
              int *iwork, int *info);
void dgerfsx_(char *trans, char *equed, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, int *ipiv,
              double *r, double *c, double *b, int *ldb, double *x, int *ldx, double *rcond, double *berr,
              int *n_err_bnds, double *err_bnds_norm, double *err_bnds_comp, int *nparams, double *params,
              double *work, int *iwork, int *info);
void cgerfsx_(char *trans, char *equed, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af,
              int *ldaf, int *ipiv, float *r, float *c, float _Complex *b, int *ldb, float _Complex *x, int *ldx,
              float *rcond, float *berr, int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp,
              int *nparams, float *params, float _Complex *work, float *rwork, int *info);
void zgerfsx_(char *trans, char *equed, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af,
              int *ldaf, int *ipiv, double *r, double *c, double _Complex *b, int *ldb, double _Complex *x,
              int *ldx, double *rcond, double *berr, int *n_err_bnds, double *err_bnds_norm,
              double *err_bnds_comp, int *nparams, double *params, double _Complex *work, double *rwork, int *info);
void cherfsx_(char *uplo, char *equed, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af,
              int *ldaf, int *ipiv, float *s, float _Complex *b, int *ldb, float _Complex *x, int *ldx,
              float *rcond, float *berr, int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp,
              int *nparams, float *params, float _Complex *work, float *rwork, int *info);
void zherfsx_(char *uplo, char *equed, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af,
              int *ldaf, int *ipiv, double *s, double _Complex *b, int *ldb, double _Complex *x, int *ldx,
              double *rcond, double *berr, int *n_err_bnds, double *err_bnds_norm, double *err_bnds_comp,
              int *nparams, double *params, double _Complex *work, double *rwork, int *info);
void ssyrfsx_(char *uplo, char *equed, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv,
              float *s, float *b, int *ldb, float *x, int *ldx, float *rcond, float *berr, int *n_err_bnds,
              float *err_bnds_norm, float *err_bnds_comp, int *nparams, float *params, float *work, int *iwork,
              int *info);
void dsyrfsx_(char *uplo, char *equed, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, int *ipiv,
              double *s, double *b, int *ldb, double *x, int *ldx, double *rcond, double *berr,
              int *n_err_bnds, double *err_bnds_norm, double *err_bnds_comp, int *n_params, double *params,
              double *work, int *iwork, int *info);
void csyrfsx_(char *uplo, char *equed, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af,
              int *ldaf, int *ipiv, float *s, float _Complex *b, int *ldb, float _Complex *x, int *ldx,
              float *rcond, float *berr, int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp,
              int *n_params, float *params, float _Complex *work, float *rwork, int *info);
void zsyrfsx_(char *uplo, char *equed, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af,
              int *ldaf, int *ipiv, double *s, double _Complex *b, int *ldb, double _Complex *x, int *ldx,
              double *rcond, double *berr, int *n_err_bnds, double *err_bnds_norm, double *err_bnds_comp,
              int *n_params, double *params, double _Complex *work, double *rwork, int *info);
void sorgtr_(char *uplo, int *n, float *a, int *lda, const float *tau, float *work, int *lwork, int *info);
void dorgtr_(char *uplo, int *n, double *a, int *lda, const double *tau, double *work, int *lwork, int *info);
void cungtr_(char *uplo, int *n, float _Complex *a, int *lda, const float _Complex *tau, float _Complex *work,
             int *lwork, int *info);
void cung2l_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau, float _Complex *work,
             int *info);
void cungl2_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau, float _Complex *work,
             int *info);
void cunglq_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau, float _Complex *work,
             int *lwork, int *info);
void cungql_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau, float _Complex *work,
             int *lwork, int *info);
void zungqr_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau, double _Complex *work,
             int *lwork, int *info);
void zungtr_(char *uplo, int *n, double _Complex *a, int *lda, const double _Complex *tau, double _Complex *work,
             int *lwork, int *info);
void dormtr_(char *side, char *uplo, char *trans, int *m, int *n, double *a, int *lda, double *tau, double *c, int *ldc,
             double *work, int *lwork, int *info);
void cgecon_(const char *norm, int *n, const float _Complex *a, int *lda, float *anorm, float *rcond,
             float _Complex *work, float *rwork, int *info);
void zgecon_(const char *norm, int *n, const double _Complex *a, int *lda, double *anorm, double *rcond,
             double _Complex *work, double *rwork, int *info);
void sgebal_(char *job, int *n, float *a, int *lda, int *ilo, int *ihi, float *scale, int *info);
void dgebal_(char *job, int *n, double *a, int *lda, int *ilo, int *ihi, double *scale, int *info);
void cgebal_(char *job, int *n, float _Complex *a, int *lda, int *ilo, int *ihi, float *scale, int *info);
void zgebal_(char *job, int *n, double _Complex *a, int *lda, int *ilo, int *ihi, double *scale, int *info);
void sgebak_(char *job, char *side, int *n, int *ilo, int *ihi, float *scale, int *m, float *v, int *ldv, int *info);
void dgebak_(char *job, char *side, int *n, int *ilo, int *ihi, double *scale, int *m, double *v, int *ldv, int *info);
void cgebak_(char *job, char *side, int *n, int *ilo, int *ihi, float *scale, int *m, float _Complex *v, int *ldv, int *info);
void sggbak_(const char *job, const char *side, const int *n, const int *ilo, const int *ihi, const float *lscale,
             const float *rscale, const int *m, float *v, const int *ldv, int *info);
void dggbak_(const char *job, const char *side, const int *n, const int *ilo, const int *ihi, const double *lscale,
             const double *rscale, const int *m, double *v, const int *ldv, int *info);
void cggbak_(const char *job, const char *side, const int *n, const int *ilo, const int *ihi, const float *lscale,
             const float *rscale, const int *m, float _Complex *v, const int *ldv, int *info);
void sggbal_(const char *job, const int *n, float *a, const int *lda, float *b, const int *ldb, int *ilo, int *ihi,
             float *lscale, float *rscale, float *work, int *info);
void dggbal_(const char *job, const int *n, double *a, const int *lda, double *b, const int *ldb, int *ilo, int *ihi,
             double *lscale, double *rscale, double *work, int *info);
void cggbal_(const char *job, const int *n, float _Complex *a, const int *lda, float _Complex *b, const int *ldb,
             int *ilo, int *ihi, float *lscale, float *rscale, float *work, int *info);
void sgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, float *a, int *lda, float *b, int *ldb,
             float *q, int *ldq, float *z, int *ldz, int *info);
void dgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, double *a, int *lda, double *b, int *ldb,
             double *q, int *ldq, double *z, int *ldz, int *info);
void cgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, float _Complex *a, int *lda,
             float _Complex *b, int *ldb, float _Complex *q, int *ldq, float _Complex *z, int *ldz, int *info);
void sggqrf_(int *n, int *m, int *p, float *a, int *lda, float *taua, float *b, int *ldb, float *taub, float *work,
             int *lwork, int *info);
void dggqrf_(int *n, int *m, int *p, double *a, int *lda, double *taua, double *b, int *ldb, double *taub, double *work,
             int *lwork, int *info);
void cggqrf_(int *n, int *m, int *p, float _Complex *a, int *lda, float _Complex *taua, float _Complex *b, int *ldb,
             float _Complex *taub, float _Complex *work, int *lwork, int *info);
void sggrqf_(int *m, int *p, int *n, float *a, int *lda, float *taua, float *b, int *ldb, float *taub, float *work,
             int *lwork, int *info);
void dggrqf_(int *m, int *p, int *n, double *a, int *lda, double *taua, double *b, int *ldb, double *taub, double *work,
             int *lwork, int *info);
void cggrqf_(int *m, int *p, int *n, float _Complex *a, int *lda, float _Complex *taua, float _Complex *b, int *ldb,
             float _Complex *taub, float _Complex *work, int *lwork, int *info);
void sggsvp_(const char *jobu, const char *jobv, const char *jobq, const int *m, const int *p, const int *n, float *a,
             const int *lda, float *b, const int *ldb, const float *tola, const float *tolb, int *k, int *l, float *u,
             const int *ldu, float *v, const int *ldv, float *q, const int *ldq, int *iwork, float *tau, float *work,
             int *info);
void dggsvp_(const char *jobu, const char *jobv, const char *jobq, const int *m, const int *p, const int *n, double *a,
             const int *lda, double *b, const int *ldb, const double *tola, const double *tolb, int *k, int *l,
             double *u, const int *ldu, double *v, const int *ldv, double *q, const int *ldq, int *iwork, double *tau,
             double *work, int *info);
void sggsvp3_(char *jobu, char *jobv, char *jobq, int *m, int *p, int *n, float *a, int *lda, float *b, int *ldb,
              float *tola, float *tolb, int *k, int *l, float *u, int *ldu, float *v, int *ldv, float *q, int *ldq,
              int *iwork, float *tau, float *work, int *lwork, int *info);
void dggsvp3_(char *jobu, char *jobv, char *jobq, int *m, int *p, int *n, double *a, int *lda, double *b, int *ldb,
              double *tola, double *tolb, int *k, int *l, double *u, int *ldu, double *v, int *ldv, double *q, int *ldq,
              int *iwork, double *tau, double *work, int *lwork, int *info);
void cggsvp3_(char *jobu, char *jobv, char *jobq, int *m, int *p, int *n, float _Complex *a, int *lda,
              float _Complex *b, int *ldb, float *tola, float *tolb, int *k, int *l, float _Complex *u, int *ldu,
              float _Complex *v, int *ldv, float _Complex *q, int *ldq, int *iwork, float *rwork, float _Complex *tau,
              float _Complex *work, int *lwork, int *info);
void chgeqz_(char *job, char *compq, char *compz, int *n, int *ilo, int *ihi, float _Complex *h, int *ldh,
             float _Complex *t, int *ldt, float _Complex *alpha, float _Complex *beta, float _Complex *q, int *ldq,
             float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork, int *info);
void chqr_(int *m, int *n, float _Complex *h, int *ldh, float _Complex *tau, int *info);
void chqr2_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work, int *info);
void chseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, float _Complex *h, int *ldh, float _Complex *w,
             float _Complex *z, int *ldz, float _Complex *work, int *lwork, int *info);
void clabrd_(int *m, int *n, int *nb, float _Complex *a, int *lda, float *d, float *e, float _Complex *tauq,
             float _Complex *taup, float _Complex *x, int *ldx, float _Complex *y, int *ldy);
void zlabrd_(int *m, int *n, int *nb, double _Complex *a, int *lda, double *d, double *e, double _Complex *tauq,
             double _Complex *taup, double _Complex *x, int *ldx, double _Complex *y, int *ldy);
void clahqr_(char *job, char *compz, int *n, int *ilo, int *ihi, float _Complex *h, int *ldh, float _Complex *w,
             int *iloz, int *ihiz, float _Complex *z, int *ldz, int *info);
void claqhb_(char *uplo, int *n, int *kd, float _Complex *ab, int *ldab, float *s, float *scond, float *amax,
             char *equed);
void zlaqhb_(char *uplo, int *n, int *kd, double _Complex *ab, int *ldab, double *s, double *scond, double *amax,
             char *equed);
void clascl2_(int *m, int *n, float *d, float _Complex *x, int *ldx);
void zlascl2_(int *m, int *n, double *d, double _Complex *x, int *ldx);
void dlabrd_(int *m, int *n, int *nb, double *a, int *lda, double *d, double *e, double *tauq, double *taup, double *x,
             int *ldx, double *y, int *ldy);
void dlaqhb_(const char *uplo, int *n, int *kd, double *ab, int *ldab, double *s, double *scond, double *amax,
             char *equed);
void dlascl2_(int *m, int *n, double *d, double *x, int *ldx);
void slabrd_(int *m, int *n, int *nb, float *a, int *lda, float *d, float *e, float *tauq, float *taup, float *x,
             int *ldx, float *y, int *ldy);
void slaqhb_(const char *uplo, int *n, int *kd, float *ab, int *ldab, float *s, float *scond, float *amax, char *equed);
void slascl2_(int *m, int *n, float *d, float *x, int *ldx);
void zgebak_(char *job, char *side, int *n, int *ilo, int *ihi, double *scale, int *m, double _Complex *v, int *ldv, int *info);
void zggbak_(const char *job, const char *side, const int *n, const int *ilo, const int *ihi, const double *lscale,
             const double *rscale, const int *m, double _Complex *v, const int *ldv, int *info);
void zggbal_(const char *job, const int *n, double _Complex *a, const int *lda, double _Complex *b, const int *ldb,
             int *ilo, int *ihi, double *lscale, double *rscale, double *work, int *info);
void zgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, double _Complex *a, int *lda,
             double _Complex *b, int *ldb, double _Complex *q, int *ldq, double _Complex *z, int *ldz, int *info);
void zggqrf_(int *n, int *m, int *p, double _Complex *a, int *lda, double _Complex *taua, double _Complex *b, int *ldb,
             double _Complex *taub, double _Complex *work, int *lwork, int *info);
void zggrqf_(int *m, int *p, int *n, double _Complex *a, int *lda, double _Complex *taua, double _Complex *b, int *ldb,
             double _Complex *taub, double _Complex *work, int *lwork, int *info);
void zggsvp3_(char *jobu, char *jobv, char *jobq, int *m, int *p, int *n, double _Complex *a, int *lda,
              double _Complex *b, int *ldb, double *tola, double *tolb, int *k, int *l, double _Complex *u, int *ldu,
              double _Complex *v, int *ldv, double _Complex *q, int *ldq, int *iwork, double *rwork,
              double _Complex *tau, double _Complex *work, int *lwork, int *info);
void shgeqz_(char *job, char *compq, char *compz, int *n, int *ilo, int *ihi, float *h, int *ldh, float *t, int *ldt,
             float *alphar, float *alphai, float *beta, float *q, int *ldq, float *z, int *ldz, float *work, int *lwork,
             int *info);
void dhgeqz_(char *job, char *compq, char *compz, int *n, int *ilo, int *ihi, double *h, int *ldh, double *t, int *ldt,
             double *alphar, double *alphai, double *beta, double *q, int *ldq, double *z, int *ldz, double *work,
             int *lwork, int *info);
void zhgeqz_(char *job, char *compq, char *compz, int *n, int *ilo, int *ihi, double _Complex *h, int *ldh,
             double _Complex *t, int *ldt, double _Complex *alpha, double _Complex *beta, double _Complex *q, int *ldq,
             double _Complex *z, int *ldz, double _Complex *work, int *lwork, double *rwork, int *info);
void zhqr_(int *m, int *n, double _Complex *h, int *ldh, double _Complex *tau, int *info);
void zhqr2_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work, int *info);
void zhseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, double _Complex *h, int *ldh, double _Complex *w,
             double _Complex *z, int *ldz, double _Complex *work, int *lwork, int *info);
void zlahqr_(char *job, char *compz, int *n, int *ilo, int *ihi, double _Complex *h, int *ldh, double _Complex *w,
             int *iloz, int *ihiz, double _Complex *z, int *ldz, int *info);
void sgbcon_(const char *norm, const int *n, const int *kl, const int *ku, const float *ab, const int *ldab,
             const int *ipiv, const float *anorm, float *rcond, float *work, int *iwork, int *info);
void dgbcon_(const char *norm, const int *n, const int *kl, const int *ku, const double *ab, const int *ldab,
             const int *ipiv, const double *anorm, double *rcond, double *work, int *iwork, int *info);
void cgbcon_(const char *norm, const int *n, const int *kl, const int *ku, const float _Complex *ab, const int *ldab,
             const int *ipiv, const float *anorm, float *rcond, float _Complex *work, int *iwork, int *info);
void zgbcon_(const char *norm, const int *n, const int *kl, const int *ku, const double _Complex *ab, const int *ldab,
             const int *ipiv, const double *anorm, double *rcond, double _Complex *work, int *iwork, int *info);
void sgbequ_(int *m, int *n, int *kl, int *ku, float *ab, int *ldab, float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info);
void dgbequ_(int *m, int *n, int *kl, int *ku, double *ab, int *ldab, double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info);
void cgbequ_(int *m, int *n, int *kl, int *ku, float _Complex *ab, int *ldab, float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info);
void zgbequ_(int *m, int *n, int *kl, int *ku, double _Complex *ab, int *ldab, double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info);
void sgbrfs_(const char *trans, int *n, int *kl, int *ku, int *nrhs, float *ab, int *ldab, float *afb, int *ldafb,
             int *ipiv, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork,
             int *info);
void dgbrfs_(const char *trans, int *n, int *kl, int *ku, int *nrhs, double *ab, int *ldab, double *afb, int *ldafb,
             int *ipiv, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork,
             int *info);
void cgbrfs_(char *trans, int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *ldab, float _Complex *afb,
             int *ldafb, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr,
             float _Complex *work, float *rwork, int *info);
void zgbrfs_(char *trans, int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *ldab, double _Complex *afb,
             int *ldafb, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr,
             double *berr, double _Complex *work, double *rwork, int *info);
void sgbtrf_(const int *m, const int *n, const int *kl, const int *ku, float *ab, const int *ldab, int *ipiv,
             int *info);
void dgbtrf_(const int *m, const int *n, const int *kl, const int *ku, double *ab, const int *ldab, int *ipiv,
             int *info);
void cgbtrf_(const int *m, const int *n, const int *kl, const int *ku, float _Complex *ab, const int *ldab, int *ipiv,
             int *info);
void zgbtrf_(const int *m, const int *n, const int *kl, const int *ku, double _Complex *ab, const int *ldab, int *ipiv,
             int *info);
void sgbtrs_(const char *trans, const int *n, const int *kl, const int *ku, const int *nrhs, const float *ab,
             const int *ldab, const int *ipiv, float *b, const int *ldb, int *info);
void dgbtrs_(const char *trans, const int *n, const int *kl, const int *ku, const int *nrhs, const double *ab,
             const int *ldab, const int *ipiv, double *b, const int *ldb, int *info);
void cgbtrs_(const char *trans, const int *n, const int *kl, const int *ku, const int *nrhs, const float _Complex *ab,
             const int *ldab, const int *ipiv, float _Complex *b, const int *ldb, int *info);
void zgbtrs_(const char *trans, const int *n, const int *kl, const int *ku, const int *nrhs, const double _Complex *ab,
             const int *ldab, const int *ipiv, double _Complex *b, const int *ldb, int *info);
void cgbtrs_new_(char *jobvl, char *jobvr, int *n, float _Complex *a, int *lda, float _Complex *w, float _Complex *vl,
                 int *ldvl, float _Complex *vr, int *ldvr, float _Complex *work, int *lwork, float *rwork, int *info);
void sgeequ_(int *m, int *n, const float *a, int *lda, float *r, float *c, float *rowcnd, float *colcnd, float *amax,
             int *info);
void dgeequ_(int *m, int *n, const double *a, int *lda, double *r, double *c, double *rowcnd, double *colcnd,
             double *amax, int *info);
void cgeequ_(int *m, int *n, const float _Complex *a, int *lda, float *r, float *c, float *rowcnd, float *colcnd,
             float *amax, int *info);
void zgeequ_(int *m, int *n, const double _Complex *a, int *lda, double *r, double *c, double *rowcnd, double *colcnd,
             double *amax, int *info);
void sgetf2_(const int *m, const int *n, float *a, const int *lda, float *work, const int *lwork, int *info);
void dgetf2_(const int *m, const int *n, double *a, const int *lda, double *work, const int *lwork, int *info);
void sgetfb_(const int *m, const int *n, const int *nb, float *a, const int *lda, int *ipiv, int *info);
void dgetfb_(const int *m, const int *n, const int *nb, double *a, const int *lda, int *ipiv, int *info);
void sgetrf_(int *m, int *n, float *a, int *lda, int *ipiv, int *info);
FBR_EXPORT void slaqr0_(int *wantt, int *wantz, int *n, int *ilo, int *ihi, float *h, int *ldh, float *wr, float *wi,
                        int *iloz, int *ihiz, float *z, int *ldz, float *work, int *lwork, int *info);
FBR_EXPORT void dlaqr0_(int *wantt, int *wantz, int *n, int *ilo, int *ihi, double *h, int *ldh, double *wr, double *wi,
                        int *iloz, int *ihiz, double *z, int *ldz, double *work, int *lwork, int *info);
FBR_EXPORT void slaqr1_(int *n, float *h, int *ldh, float *sr1, float *si1, float *sr2, float *si2, float *v);
FBR_EXPORT void dlaqr1_(int *n, double *h, int *ldh, double *sr1, double *si1, double *sr2, double *si2, double *v);
FBR_EXPORT void slaqr2_(int *wantt, int *wantz, int *n, int *ktop, int *kbot, int *nw, float *h, int *ldh, int *iloz,
                        int *ihiz, float *z, int *ldz, int *ns, int *nd, float *sr, float *si, float *v, int *ldv,
                        int *nh, float *t, int *ldt, int *nv, float *wv, int *ldwv, float *work, int *lwork);
FBR_EXPORT void dlaqr2_(int *wantt, int *wantz, int *n, int *ktop, int *kbot, int *nw, double *h, int *ldh, int *iloz,
                        int *ihiz, double *z, int *ldz, int *ns, int *nd, double *sr, double *si, double *v, int *ldv,
                        int *nh, double *t, int *ldt, int *nv, double *wv, int *ldwv, double *work, int *lwork);
FBR_EXPORT void slaqp2_(int *m, int *n, int *offset, float *a, int *lda, int *jpvt, float *tau, float *vn1, float *vn2,
                        float *work);
FBR_EXPORT void dlaqp2_(int *m, int *n, int *offset, double *a, int *lda, int *jpvt, double *tau, double *vn1,
                        double *vn2, double *work);
FBR_EXPORT void claqp2_(int *m, int *n, int *offset, float _Complex *a, int *lda, int *jpvt, float _Complex *tau,
                        float *vn1, float *vn2, float _Complex *work);
FBR_EXPORT void zlaqp2_(int *m, int *n, int *offset, double _Complex *a, int *lda, int *jpvt, double _Complex *tau,
                        double *vn1, double *vn2, double _Complex *work);
FBR_EXPORT void slaqps_(int *m, int *n, int *offset, int *nb, int *kb, float *a, int *lda, int *jpvt, float *tau,
                        float *vn1, float *vn2, float *auxv, float *f, int *ldf);
FBR_EXPORT void dlaqps_(int *m, int *n, int *offset, int *nb, int *kb, double *a, int *lda, int *jpvt, double *tau,
                        double *vn1, double *vn2, double *auxv, double *f, int *ldf);
FBR_EXPORT void claqps_(int *m, int *n, int *offset, int *nb, int *kb, float _Complex *a, int *lda, int *jpvt,
                        float _Complex *tau, float *vn1, float *vn2, float _Complex *auxv, float _Complex *f, int *ldf);
FBR_EXPORT void zlaqps_(int *m, int *n, int *offset, int *nb, int *kb, double _Complex *a, int *lda, int *jpvt,
                        double _Complex *tau, double *vn1, double *vn2, double _Complex *auxv, double _Complex *f,
                        int *ldf);
FBR_EXPORT void slarnv_(int *idist, int *iseed, int *n, float *x);
FBR_EXPORT void dlarnv_(int *idist, int *iseed, int *n, double *x);
FBR_EXPORT void clarnv_(int *idist, int *iseed, int *n, float _Complex *x);
FBR_EXPORT void zlarnv_(int *idist, int *iseed, int *n, double _Complex *x);
FBR_EXPORT void clarnt_(const char *uplo, const char *diag, const int *n, float _Complex *a, const int *lda, int *iseed,
                        const float _Complex *work, int *info);
FBR_EXPORT void zlarnt_(const char *uplo, const char *diag, const int *n, double _Complex *a, const int *lda,
                        int *iseed, const double *work, int *info);
FBR_EXPORT void slarz_(char *side, int *m, int *n, int *l, float *v, int *incv, float *tau, float *c, int *ldc,
                       float *work);
FBR_EXPORT void dlarz_(char *side, int *m, int *n, int *l, double *v, int *incv, double *tau, double *c, int *ldc,
                       double *work);
FBR_EXPORT void clarz_(char *side, int *m, int *n, int *l, float _Complex *v, int *incv, float _Complex *tau,
                       float _Complex *c, int *ldc, float _Complex *work);
FBR_EXPORT void zlarz_(char *side, int *m, int *n, int *l, double _Complex *v, int *incv, double _Complex *tau,
                       double _Complex *c, int *ldc, double _Complex *work);
FBR_EXPORT void slarzb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, int *l, float *v,
                        int *ldv, float *t, int *ldt, float *c, int *ldc, float *work, int *ldwork);
FBR_EXPORT void dlarzb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, int *l, double *v,
                        int *ldv, double *t, int *ldt, double *c, int *ldc, double *work, int *ldwork);
FBR_EXPORT void clarzb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, int *l,
                        float _Complex *v, int *ldv, float _Complex *t, int *ldt, float _Complex *c, int *ldc,
                        float _Complex *work, int *ldwork);
FBR_EXPORT void zlarzb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, int *l,
                        double _Complex *v, int *ldv, double _Complex *t, int *ldt, double _Complex *c, int *ldc,
                        double _Complex *work, int *ldwork);
FBR_EXPORT void slarzt_(char *direct, char *storev, int *n, int *k, float *v, int *ldv, float *tau, float *t, int *ldt);
FBR_EXPORT void dlarzt_(char *direct, char *storev, int *n, int *k, double *v, int *ldv, double *tau, double *t,
                        int *ldt);
FBR_EXPORT void clarzt_(char *direct, char *storev, int *n, int *k, float _Complex *v, int *ldv, float _Complex *tau,
                        float _Complex *t, int *ldt);
FBR_EXPORT void zlarzt_(char *direct, char *storev, int *n, int *k, double _Complex *v, int *ldv, double _Complex *tau,
                        double _Complex *t, int *ldt);
FBR_EXPORT void slatrz_(int *m, int *n, int *l, float *a, int *lda, float *tau, float *work);
FBR_EXPORT void dlatrz_(int *m, int *n, int *l, double *a, int *lda, double *tau, double *work);
FBR_EXPORT void clatrz_(int *m, int *n, int *l, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work);
FBR_EXPORT void zlatrz_(int *m, int *n, int *l, double _Complex *a, int *lda, double _Complex *tau,
                        double _Complex *work);
FBR_EXPORT void slatrd_(char *uplo, int *n, int *nb, float *a, int *lda, float *e, float *tau, float *w, int *ldw);
FBR_EXPORT void dlatrd_(char *uplo, int *n, int *nb, double *a, int *lda, double *e, double *tau, double *w, int *ldw);
FBR_EXPORT void clatrd_(char *uplo, int *n, int *nb, float _Complex *a, int *lda, float *e, float _Complex *tau,
                        float _Complex *w, int *ldw);
FBR_EXPORT void zlatrd_(char *uplo, int *n, int *nb, double _Complex *a, int *lda, double *e, double _Complex *tau,
                        double _Complex *w, int *ldw);
FBR_EXPORT void slatrs_(char *uplo, char *trans, char *diag, char *normin, int *n, float *a, int *lda, float *x,
                        float *scale, float *cnorm, int *info);
FBR_EXPORT void dlatrs_(char *uplo, char *trans, char *diag, char *normin, int *n, double *a, int *lda, double *x,
                        double *scale, double *cnorm, int *info);
FBR_EXPORT void clatrs_(char *uplo, char *trans, char *diag, char *normin, int *n, float _Complex *a, int *lda,
                        float _Complex *x, float *scale, float *cnorm, int *info);
FBR_EXPORT void zlatrs_(char *uplo, char *trans, char *diag, char *normin, int *n, double _Complex *a, int *lda,
                        double _Complex *x, double *scale, double *cnorm, int *info);
FBR_EXPORT void slatbs_(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, float *ab, int *ldab,
                        float *x, float *scale, float *cnorm, int *info);
FBR_EXPORT void dlatbs_(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, double *ab, int *ldab,
                        double *x, double *scale, double *cnorm, int *info);
FBR_EXPORT void clatbs_(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, float _Complex *ab,
                        int *ldab, float _Complex *x, float *scale, float *cnorm, int *info);
FBR_EXPORT void zlatbs_(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, double _Complex *ab,
                        int *ldab, double _Complex *x, double *scale, double *cnorm, int *info);
FBR_EXPORT void slatps_(char *uplo, char *trans, char *diag, char *normin, int *n, float *ap, float *x, float *scale,
                        float *cnorm, int *info);
FBR_EXPORT void dlatps_(char *uplo, char *trans, char *diag, char *normin, int *n, double *ap, double *x, double *scale,
                        double *cnorm, int *info);
FBR_EXPORT void clatps_(char *uplo, char *trans, char *diag, char *normin, int *n, float _Complex *ap,
                        float _Complex *x, float *scale, float *cnorm, int *info);
FBR_EXPORT void zlatps_(char *uplo, char *trans, char *diag, char *normin, int *n, double _Complex *ap,
                        double _Complex *x, double *scale, double *cnorm, int *info);
FBR_EXPORT void slatdf_(int *ijob, int *n, float *z, int *ldz, float *rhs, float *rdsum, float *rdscal, int *ipiv,
                        int *jpiv);
FBR_EXPORT void dlatdf_(int *ijob, int *n, double *z, int *ldz, double *rhs, double *rdsum, double *rdscal, int *ipiv,
                        int *jpiv);
FBR_EXPORT void clatdf_(int *ijob, int *n, float _Complex *z, int *ldz, float _Complex *rhs, float *rdsum,
                        float *rdscal, int *ipiv, int *jpiv);
FBR_EXPORT void zlatdf_(int *ijob, int *n, double _Complex *z, int *ldz, double _Complex *rhs, double *rdsum,
                        double *rdscal, int *ipiv, int *jpiv);
FBR_EXPORT void strsm_ex_(char *side, char *uplo, char *transa, char *diag, int *m, int *n, float *alpha, float *a,
                          int *lda, float *b, int *ldb, int *info);
FBR_EXPORT void dtrsm_ex_(char *side, char *uplo, char *transa, char *diag, int *m, int *n, double *alpha, double *a,
                          int *lda, double *b, int *ldb, int *info);
FBR_EXPORT void ctrsm_ex_(char *side, char *uplo, char *transa, char *diag, int *m, int *n, float _Complex *alpha,
                          float _Complex *a, int *lda, float _Complex *b, int *ldb, int *info);
FBR_EXPORT void ztrsm_ex_(char *side, char *uplo, char *transa, char *diag, int *m, int *n, double _Complex *alpha,
                          double _Complex *a, int *lda, double _Complex *b, int *ldb, int *info);
FBR_EXPORT void srscl_(int *n, float *sa, float *sx, int *incx);
FBR_EXPORT void drscl_(int *n, double *sa, double *sx, int *incx);
FBR_EXPORT void csrscl_(int *n, float *sa, float _Complex *sx, int *incx);
FBR_EXPORT void zdrscl_(int *n, double *sa, double _Complex *sx, int *incx);
FBR_EXPORT int ilaenv_(const int *ispec, const char *name, const char *opts, const int *n1, const int *n2,
                       const int *n3, const int *n4);
FBR_EXPORT int iladlc_(int *m, int *n, double *a, int *lda);
FBR_EXPORT int iladlr_(int *m, int *n, double *a, int *lda);
FBR_EXPORT int icmax1_(int *n, float _Complex *cx, int *incx);
FBR_EXPORT float scsum1_(int *n, float _Complex *cx, int *incx);
FBR_EXPORT double dzsum1_(int *n, double _Complex *cx, int *incx);

#endif


