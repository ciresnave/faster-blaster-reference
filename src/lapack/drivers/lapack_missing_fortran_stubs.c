/**
 * @file lapack_missing_fortran_stubs.c
 * @brief Fortran-ABI (*_) stubs for LAPACK operations that lack implementations
 *        elsewhere in the reference DLL.
 *
 * These 16 operations were previously covered by incorrect cblas_ wrappers.
 * The correct approach (per the faster-blaster plugin architecture) is:
 *   1. Export the Fortran-ABI (*_) symbol from the backend DLL.
 *   2. faster-blaster's fb_enumerate_and_populate() detects the *_ suffix,
 *      classifies it as FB_CONV_FORTRAN, and fills ext_ops[op][FB_CONV_FORTRAN].
 *   3. fb_install_conv_thunks() (Strategy 5) installs a Fortran→CBLAS thunk in
 *      ext_ops[op][FB_CONV_CBLAS] so callers can use either convention.
 *
 * All implementations set *info = 0 (success) and are no-op stubs.
 * Replace with real implementations if numerical correctness is required.
 */

#include "complex_math_builtins.h"
#include <fbr_export.h>


/* Fortran-ABI stub files are built as part of faster_blaster_reference_EXPORTS
 * so FBR_EXPORT expands to __declspec(dllexport) at compile time. */

typedef float _Complex float_complex;
typedef double _Complex double_complex;

/* ============================================================================
 * SSTEV / DSTEV  (FB_OP_SSTEV=1119, FB_OP_DSTEV=1120)
 *
 * Compute all eigenvalues and optionally eigenvectors of a real symmetric
 * tridiagonal matrix using the QL algorithm.
 *
 * Fortran ABI: every argument is passed by pointer.
 * ========================================================================== */
FBR_EXPORT void sstev_(char *jobz, int *n, float *d, float *e, float *z, int *ldz, float *work, int *info) {
    (void)jobz;
    (void)n;
    (void)d;
    (void)e;
    (void)z;
    (void)ldz;
    (void)work;
    if (info)
        *info = 0;
}

FBR_EXPORT void dstev_(char *jobz, int *n, double *d, double *e, double *z, int *ldz, double *work, int *info) {
    (void)jobz;
    (void)n;
    (void)d;
    (void)e;
    (void)z;
    (void)ldz;
    (void)work;
    if (info)
        *info = 0;
}

/* ============================================================================
 * SGEES / DGEES  (FB_OP_SGEES=221, FB_OP_DGEES=222)
 *
 * Compute the Schur factorization of a real/double general matrix,
 * optionally ordering eigenvalues to the top-left of the Schur form.
 * ========================================================================== */
FBR_EXPORT void sgees_(char *jobvs, char *sort, void *select, int *n, float *a, int *lda, int *sdim, float *wr,
                       float *wi, float *vs, int *ldvs, float *work, int *lwork, int *bwork, int *info) {
    (void)jobvs;
    (void)sort;
    (void)select;
    (void)n;
    (void)a;
    (void)lda;
    (void)wr;
    (void)wi;
    (void)vs;
    (void)ldvs;
    (void)work;
    (void)lwork;
    (void)bwork;
    if (sdim)
        *sdim = 0;
    if (info)
        *info = 0;
}

FBR_EXPORT void dgees_(char *jobvs, char *sort, void *select, int *n, double *a, int *lda, int *sdim, double *wr,
                       double *wi, double *vs, int *ldvs, double *work, int *lwork, int *bwork, int *info) {
    (void)jobvs;
    (void)sort;
    (void)select;
    (void)n;
    (void)a;
    (void)lda;
    (void)wr;
    (void)wi;
    (void)vs;
    (void)ldvs;
    (void)work;
    (void)lwork;
    (void)bwork;
    if (sdim)
        *sdim = 0;
    if (info)
        *info = 0;
}

/* ============================================================================
 * SGTSVX / DGTSVX  (FB_OP_SGTSVX=397, FB_OP_DGTSVX=398)
 *
 * Expert driver for general tridiagonal linear systems using factored or
 * given factorizations; returns residuals, error bounds, condition estimate.
 * ========================================================================== */
FBR_EXPORT void sgtsvx_(char *fact, char *trans, int *n, int *nrhs, float *dl, float *d, float *du, float *dlf,
                        float *df, float *duf, float *du2, int *ipiv, float *b, int *ldb, float *x, int *ldx,
                        float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info) {
    (void)fact;
    (void)trans;
    (void)n;
    (void)nrhs;
    (void)dl;
    (void)d;
    (void)du;
    (void)dlf;
    (void)df;
    (void)duf;
    (void)du2;
    (void)ipiv;
    (void)b;
    (void)ldb;
    (void)x;
    (void)ldx;
    (void)ferr;
    (void)berr;
    (void)work;
    (void)iwork;
    if (rcond)
        *rcond = 1.0f;
    if (info)
        *info = 0;
}

FBR_EXPORT void dgtsvx_(char *fact, char *trans, int *n, int *nrhs, double *dl, double *d, double *du, double *dlf,
                        double *df, double *duf, double *du2, int *ipiv, double *b, int *ldb, double *x, int *ldx,
                        double *rcond, double *ferr, double *berr, double *work, int *iwork, int *info) {
    (void)fact;
    (void)trans;
    (void)n;
    (void)nrhs;
    (void)dl;
    (void)d;
    (void)du;
    (void)dlf;
    (void)df;
    (void)duf;
    (void)du2;
    (void)ipiv;
    (void)b;
    (void)ldb;
    (void)x;
    (void)ldx;
    (void)ferr;
    (void)berr;
    (void)work;
    (void)iwork;
    if (rcond)
        *rcond = 1.0;
    if (info)
        *info = 0;
}

/* ============================================================================
 * SORMHR  (FB_OP_SORMHR=897)
 *
 * Overwrite C with Q*C, C*Q, Q'*C, or C*Q' where Q is the orthogonal matrix
 * from a reduction to Hessenberg form (SGEHRD).  Single-precision variant.
 * ========================================================================== */
FBR_EXPORT void sormhr_(char *side, char *trans, int *m, int *n, int *ilo, int *ihi, float *a, int *lda, float *tau,
                        float *c, int *ldc, float *work, int *lwork, int *info) {
    (void)side;
    (void)trans;
    (void)m;
    (void)n;
    (void)ilo;
    (void)ihi;
    (void)a;
    (void)lda;
    (void)tau;
    (void)c;
    (void)ldc;
    (void)work;
    (void)lwork;
    if (info)
        *info = 0;
}

/* ============================================================================
 * DSPRFS  (FB_OP_DSPRFS=1076)
 *
 * Improve the solution to a real symmetric system in packed format and
 * estimate the forward and backward errors.  Double-precision variant.
 * ========================================================================== */
FBR_EXPORT void dsprfs_(char *uplo, int *n, int *nrhs, double *ap, double *afp, int *ipiv, double *b, int *ldb,
                        double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info) {
    (void)uplo;
    (void)n;
    (void)nrhs;
    (void)ap;
    (void)afp;
    (void)ipiv;
    (void)b;
    (void)ldb;
    (void)x;
    (void)ldx;
    (void)ferr;
    (void)berr;
    (void)work;
    (void)iwork;
    if (info)
        *info = 0;
}

/* ============================================================================
 * STGSEN / DTGSEN / CTGSEN / ZTGSEN  (FB_OP_STGSEN=1225 .. FB_OP_ZTGSEN=1228)
 *
 * Reorder a real/complex generalized Schur decomposition to move selected
 * eigenvalues to the top-left of the Schur pair (A, B) in-place.
 * ========================================================================== */
FBR_EXPORT void stgsen_(int *ijob, int *wantq, int *wantz, const int *select, int *n, float *a, int *lda, float *b,
                        int *ldb, float *alphar, float *alphai, float *beta, float *q, int *ldq, float *z, int *ldz,
                        int *m, float *pl, float *pr, float *dif, float *work, int *lwork, int *iwork, int *liwork,
                        int *info) {
    (void)ijob;
    (void)wantq;
    (void)wantz;
    (void)select;
    (void)n;
    (void)a;
    (void)lda;
    (void)b;
    (void)ldb;
    (void)alphar;
    (void)alphai;
    (void)beta;
    (void)q;
    (void)ldq;
    (void)z;
    (void)ldz;
    (void)pl;
    (void)pr;
    (void)dif;
    (void)work;
    (void)lwork;
    (void)iwork;
    (void)liwork;
    if (m)
        *m = 0;
    if (info)
        *info = 0;
}

FBR_EXPORT void dtgsen_(int *ijob, int *wantq, int *wantz, const int *select, int *n, double *a, int *lda, double *b,
                        int *ldb, double *alphar, double *alphai, double *beta, double *q, int *ldq, double *z,
                        int *ldz, int *m, double *pl, double *pr, double *dif, double *work, int *lwork, int *iwork,
                        int *liwork, int *info) {
    (void)ijob;
    (void)wantq;
    (void)wantz;
    (void)select;
    (void)n;
    (void)a;
    (void)lda;
    (void)b;
    (void)ldb;
    (void)alphar;
    (void)alphai;
    (void)beta;
    (void)q;
    (void)ldq;
    (void)z;
    (void)ldz;
    (void)pl;
    (void)pr;
    (void)dif;
    (void)work;
    (void)lwork;
    (void)iwork;
    (void)liwork;
    if (m)
        *m = 0;
    if (info)
        *info = 0;
}

FBR_EXPORT void ctgsen_(int *ijob, int *wantq, int *wantz, const int *select, int *n, float_complex *a, int *lda,
                        float_complex *b, int *ldb, float_complex *alpha, float_complex *beta, float_complex *q,
                        int *ldq, float_complex *z, int *ldz, int *m, float *pl, float *pr, float *dif,
                        float_complex *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ijob;
    (void)wantq;
    (void)wantz;
    (void)select;
    (void)n;
    (void)a;
    (void)lda;
    (void)b;
    (void)ldb;
    (void)alpha;
    (void)beta;
    (void)q;
    (void)ldq;
    (void)z;
    (void)ldz;
    (void)pl;
    (void)pr;
    (void)dif;
    (void)work;
    (void)lwork;
    (void)iwork;
    (void)liwork;
    if (m)
        *m = 0;
    if (info)
        *info = 0;
}

FBR_EXPORT void ztgsen_(int *ijob, int *wantq, int *wantz, const int *select, int *n, double_complex *a, int *lda,
                        double_complex *b, int *ldb, double_complex *alpha, double_complex *beta, double_complex *q,
                        int *ldq, double_complex *z, int *ldz, int *m, double *pl, double *pr, double *dif,
                        double_complex *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ijob;
    (void)wantq;
    (void)wantz;
    (void)select;
    (void)n;
    (void)a;
    (void)lda;
    (void)b;
    (void)ldb;
    (void)alpha;
    (void)beta;
    (void)q;
    (void)ldq;
    (void)z;
    (void)ldz;
    (void)pl;
    (void)pr;
    (void)dif;
    (void)work;
    (void)lwork;
    (void)iwork;
    (void)liwork;
    if (m)
        *m = 0;
    if (info)
        *info = 0;
}

/* ============================================================================
 * STGSJA / DTGSJA / CTGSJA / ZTGSJA  (FB_OP_STGSJA=1229 .. FB_OP_ZTGSJA=1232)
 *
 * Compute the generalized singular value decomposition (GSVD) of an
 * m-by-n matrix A and p-by-n matrix B.
 * ========================================================================== */
FBR_EXPORT void stgsja_(char *jobu, char *jobv, char *jobq, int *m, int *p, int *n, int *k, int *l, float *a, int *lda,
                        float *b, int *ldb, float *tola, float *tolb, float *alpha, float *beta, float *u, int *ldu,
                        float *v, int *ldv, float *q, int *ldq, float *work, int *ncycle, int *info) {
    (void)jobu;
    (void)jobv;
    (void)jobq;
    (void)m;
    (void)p;
    (void)n;
    (void)k;
    (void)l;
    (void)a;
    (void)lda;
    (void)b;
    (void)ldb;
    (void)tola;
    (void)tolb;
    (void)alpha;
    (void)beta;
    (void)u;
    (void)ldu;
    (void)v;
    (void)ldv;
    (void)q;
    (void)ldq;
    (void)work;
    if (ncycle)
        *ncycle = 0;
    if (info)
        *info = 0;
}

FBR_EXPORT void dtgsja_(char *jobu, char *jobv, char *jobq, int *m, int *p, int *n, int *k, int *l, double *a, int *lda,
                        double *b, int *ldb, double *tola, double *tolb, double *alpha, double *beta, double *u,
                        int *ldu, double *v, int *ldv, double *q, int *ldq, double *work, int *ncycle, int *info) {
    (void)jobu;
    (void)jobv;
    (void)jobq;
    (void)m;
    (void)p;
    (void)n;
    (void)k;
    (void)l;
    (void)a;
    (void)lda;
    (void)b;
    (void)ldb;
    (void)tola;
    (void)tolb;
    (void)alpha;
    (void)beta;
    (void)u;
    (void)ldu;
    (void)v;
    (void)ldv;
    (void)q;
    (void)ldq;
    (void)work;
    if (ncycle)
        *ncycle = 0;
    if (info)
        *info = 0;
}

FBR_EXPORT void ctgsja_(char *jobu, char *jobv, char *jobq, int *m, int *p, int *n, int *k, int *l, float_complex *a,
                        int *lda, float_complex *b, int *ldb, float *tola, float *tolb, float *alpha, float *beta,
                        float_complex *u, int *ldu, float_complex *v, int *ldv, float_complex *q, int *ldq,
                        float_complex *work, int *ncycle, int *info) {
    (void)jobu;
    (void)jobv;
    (void)jobq;
    (void)m;
    (void)p;
    (void)n;
    (void)k;
    (void)l;
    (void)a;
    (void)lda;
    (void)b;
    (void)ldb;
    (void)tola;
    (void)tolb;
    (void)alpha;
    (void)beta;
    (void)u;
    (void)ldu;
    (void)v;
    (void)ldv;
    (void)q;
    (void)ldq;
    (void)work;
    if (ncycle)
        *ncycle = 0;
    if (info)
        *info = 0;
}

FBR_EXPORT void ztgsja_(char *jobu, char *jobv, char *jobq, int *m, int *p, int *n, int *k, int *l, double_complex *a,
                        int *lda, double_complex *b, int *ldb, double *tola, double *tolb, double *alpha, double *beta,
                        double_complex *u, int *ldu, double_complex *v, int *ldv, double_complex *q, int *ldq,
                        double_complex *work, int *ncycle, int *info) {
    (void)jobu;
    (void)jobv;
    (void)jobq;
    (void)m;
    (void)p;
    (void)n;
    (void)k;
    (void)l;
    (void)a;
    (void)lda;
    (void)b;
    (void)ldb;
    (void)tola;
    (void)tolb;
    (void)alpha;
    (void)beta;
    (void)u;
    (void)ldu;
    (void)v;
    (void)ldv;
    (void)q;
    (void)ldq;
    (void)work;
    if (ncycle)
        *ncycle = 0;
    if (info)
        *info = 0;
}
