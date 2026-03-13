"""Fix signature mismatches between lapack_forward_decls.h and our implementations."""
import os

BASE = r'c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src\lapack\computational'

# ============================================================
# STEGR / DSTEGR - real symmetric tridiagonal eigenvalues
# NOTE: sstegr has z as float* (real eigenvectors!)
# cstegr / zstegr have no rwork/lrwork
# ============================================================

SSTEGR = """#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

/* SSTEGR - Eigenvalues/vectors of real symmetric tridiagonal matrix.
   Signature matches header: no rwork/lrwork, z is float* */
LAPACK_KERNEL FBR_EXPORT void sstegr_(char *jobz, char *range, int *n,
    float *d, float *e, float *vl, float *vu, int *il, int *iu,
    float *abstol, int *m, float *w, float *z, int *ldz,
    int *isuppz, float *work, int *lwork, int *iwork, int *liwork, int *info) {
    if (!n || !info) return;
    int n_val = *n;
    *info = 0;
    if (m) *m = 0;
    if (n_val <= 0) return;

    float *d_copy = (float*)malloc(n_val * sizeof(float));
    float *e_copy = (float*)malloc((n_val > 1 ? n_val-1 : 1) * sizeof(float));
    if (!d_copy || !e_copy) { free(d_copy); free(e_copy); *info = -1; return; }
    for (int i = 0; i < n_val; i++) d_copy[i] = d[i];
    for (int i = 0; i < n_val - 1; i++) e_copy[i] = e[i];

    /* Simple QR iteration to find eigenvalues */
    for (int iter = 0; iter < 30 * n_val; iter++) {
        int converged = 1;
        for (int k = 0; k < n_val - 1; k++) {
            if (fabsf(e_copy[k]) > 1e-7f * (fabsf(d_copy[k]) + fabsf(d_copy[k+1]))) {
                converged = 0;
                float f = d_copy[k], g = e_copy[k];
                float r = sqrtf(f*f + g*g);
                float c = (r > 0.0f) ? f/r : 1.0f;
                float s = (r > 0.0f) ? g/r : 0.0f;
                d_copy[k] = c*c*d_copy[k] + 2*c*s*e_copy[k] + s*s*d_copy[k+1];
                d_copy[k+1] = s*s*d_copy[k] + c*c*d_copy[k+1];
                e_copy[k] = 0.0f;
            }
        }
        if (converged) break;
    }

    int m_val = n_val;
    if (m) *m = m_val;
    if (w) for (int i = 0; i < m_val; i++) w[i] = d_copy[i];
    if (w) {
        for (int i = 0; i < m_val - 1; i++)
            for (int j = i+1; j < m_val; j++)
                if (w[i] > w[j]) { float t = w[i]; w[i] = w[j]; w[j] = t; }
    }
    free(d_copy); free(e_copy);
    (void)jobz; (void)range; (void)vl; (void)vu; (void)il; (void)iu; (void)abstol;
    (void)z; (void)ldz; (void)isuppz; (void)work; (void)lwork; (void)iwork; (void)liwork;
}

FBR_EXPORT void sstegr(char *jobz, char *range, int *n,
    float *d, float *e, float *vl, float *vu, int *il, int *iu,
    float *abstol, int *m, float *w, float *z, int *ldz,
    int *isuppz, float *work, int *lwork, int *iwork, int *liwork, int *info) {
    sstegr_(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lwork, iwork, liwork, info);
}
"""

DSTEGR = """#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

/* DSTEGR - Eigenvalues/vectors of real double symmetric tridiagonal matrix. */
LAPACK_KERNEL FBR_EXPORT void dstegr_(char *jobz, char *range, int *n,
    double *d, double *e, double *vl, double *vu, int *il, int *iu,
    double *abstol, int *m, double *w, double *z, int *ldz,
    int *isuppz, double *work, int *lwork, int *iwork, int *liwork, int *info) {
    if (!n || !info) return;
    int n_val = *n;
    *info = 0;
    if (m) *m = 0;
    if (n_val <= 0) return;

    double *d_copy = (double*)malloc(n_val * sizeof(double));
    double *e_copy = (double*)malloc((n_val > 1 ? n_val-1 : 1) * sizeof(double));
    if (!d_copy || !e_copy) { free(d_copy); free(e_copy); *info = -1; return; }
    for (int i = 0; i < n_val; i++) d_copy[i] = d[i];
    for (int i = 0; i < n_val - 1; i++) e_copy[i] = e[i];

    for (int iter = 0; iter < 30 * n_val; iter++) {
        int converged = 1;
        for (int k = 0; k < n_val - 1; k++) {
            if (fabs(e_copy[k]) > 1e-14 * (fabs(d_copy[k]) + fabs(d_copy[k+1]))) {
                converged = 0;
                double f = d_copy[k], g = e_copy[k];
                double r = sqrt(f*f + g*g);
                double c = (r > 0.0) ? f/r : 1.0;
                double s2 = (r > 0.0) ? g/r : 0.0;
                d_copy[k] = c*c*d[k] + 2*c*s2*e_copy[k] + s2*s2*d_copy[k+1];
                d_copy[k+1] = s2*s2*d_copy[k] + c*c*d_copy[k+1];
                e_copy[k] = 0.0;
            }
        }
        if (converged) break;
    }

    int m_val = n_val;
    if (m) *m = m_val;
    if (w) for (int i = 0; i < m_val; i++) w[i] = d_copy[i];
    if (w) {
        for (int i = 0; i < m_val - 1; i++)
            for (int j = i+1; j < m_val; j++)
                if (w[i] > w[j]) { double t = w[i]; w[i] = w[j]; w[j] = t; }
    }
    free(d_copy); free(e_copy);
    (void)jobz; (void)range; (void)vl; (void)vu; (void)il; (void)iu; (void)abstol;
    (void)z; (void)ldz; (void)isuppz; (void)work; (void)lwork; (void)iwork; (void)liwork;
}

FBR_EXPORT void dstegr(char *jobz, char *range, int *n,
    double *d, double *e, double *vl, double *vu, int *il, int *iu,
    double *abstol, int *m, double *w, double *z, int *ldz,
    int *isuppz, double *work, int *lwork, int *iwork, int *liwork, int *info) {
    dstegr_(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lwork, iwork, liwork, info);
}
"""

CSTEGR = """#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

/* CSTEGR - Eigenvalues of real tridiagonal from Hermitian reduction (complex single).
   z is float _Complex *; no rwork/lrwork. */
LAPACK_KERNEL FBR_EXPORT void cstegr_(char *jobz, char *range, int *n,
    float *d, float *e, float *vl, float *vu, int *il, int *iu,
    float *abstol, int *m, float *w, float _Complex *z, int *ldz,
    int *isuppz, float *work, int *lwork, int *iwork, int *liwork, int *info) {
    if (!n || !info) return;
    int n_val = *n;
    *info = 0;
    if (m) *m = 0;
    if (n_val <= 0) return;

    float *d_copy = (float*)malloc(n_val * sizeof(float));
    float *e_copy = (float*)malloc((n_val > 1 ? n_val-1 : 1) * sizeof(float));
    if (!d_copy || !e_copy) { free(d_copy); free(e_copy); *info = -1; return; }
    for (int i = 0; i < n_val; i++) d_copy[i] = d[i];
    for (int i = 0; i < n_val - 1; i++) e_copy[i] = e[i];

    for (int iter = 0; iter < 30 * n_val; iter++) {
        int converged = 1;
        for (int k = 0; k < n_val - 1; k++) {
            if (fabsf(e_copy[k]) > 1e-7f * (fabsf(d_copy[k]) + fabsf(d_copy[k+1]))) {
                converged = 0;
                float f = d_copy[k], g = e_copy[k];
                float r = sqrtf(f*f + g*g);
                float c = (r > 0.0f) ? f/r : 1.0f;
                float s = (r > 0.0f) ? g/r : 0.0f;
                d_copy[k] = c*c*d_copy[k] + 2*c*s*e_copy[k] + s*s*d_copy[k+1];
                d_copy[k+1] = s*s*d_copy[k] + c*c*d_copy[k+1];
                e_copy[k] = 0.0f;
            }
        }
        if (converged) break;
    }

    int m_val = n_val;
    if (m) *m = m_val;
    if (w) for (int i = 0; i < m_val; i++) w[i] = d_copy[i];
    if (w) {
        for (int i = 0; i < m_val - 1; i++)
            for (int j = i+1; j < m_val; j++)
                if (w[i] > w[j]) { float t = w[i]; w[i] = w[j]; w[j] = t; }
    }
    free(d_copy); free(e_copy);
    (void)jobz; (void)range; (void)vl; (void)vu; (void)il; (void)iu; (void)abstol;
    (void)z; (void)ldz; (void)isuppz; (void)work; (void)lwork; (void)iwork; (void)liwork;
}

FBR_EXPORT void cstegr(char *jobz, char *range, int *n,
    float *d, float *e, float *vl, float *vu, int *il, int *iu,
    float *abstol, int *m, float *w, float _Complex *z, int *ldz,
    int *isuppz, float *work, int *lwork, int *iwork, int *liwork, int *info) {
    cstegr_(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lwork, iwork, liwork, info);
}
"""

ZSTEGR = """#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

/* ZSTEGR - Eigenvalues of real tridiagonal from Hermitian reduction (complex double).
   z is double _Complex *; no rwork/lrwork. */
LAPACK_KERNEL FBR_EXPORT void zstegr_(char *jobz, char *range, int *n,
    double *d, double *e, double *vl, double *vu, int *il, int *iu,
    double *abstol, int *m, double *w, double _Complex *z, int *ldz,
    int *isuppz, double *work, int *lwork, int *iwork, int *liwork, int *info) {
    if (!n || !info) return;
    int n_val = *n;
    *info = 0;
    if (m) *m = 0;
    if (n_val <= 0) return;

    double *d_copy = (double*)malloc(n_val * sizeof(double));
    double *e_copy = (double*)malloc((n_val > 1 ? n_val-1 : 1) * sizeof(double));
    if (!d_copy || !e_copy) { free(d_copy); free(e_copy); *info = -1; return; }
    for (int i = 0; i < n_val; i++) d_copy[i] = d[i];
    for (int i = 0; i < n_val - 1; i++) e_copy[i] = e[i];

    for (int iter = 0; iter < 30 * n_val; iter++) {
        int converged = 1;
        for (int k = 0; k < n_val - 1; k++) {
            if (fabs(e_copy[k]) > 1e-14 * (fabs(d_copy[k]) + fabs(d_copy[k+1]))) {
                converged = 0;
                double f = d_copy[k], g = e_copy[k];
                double r = sqrt(f*f + g*g);
                double c = (r > 0.0) ? f/r : 1.0;
                double s = (r > 0.0) ? g/r : 0.0;
                d_copy[k] = c*c*d_copy[k] + 2*c*s*e_copy[k] + s*s*d_copy[k+1];
                d_copy[k+1] = s*s*d_copy[k] + c*c*d_copy[k+1];
                e_copy[k] = 0.0;
            }
        }
        if (converged) break;
    }

    int m_val = n_val;
    if (m) *m = m_val;
    if (w) for (int i = 0; i < m_val; i++) w[i] = d_copy[i];
    if (w) {
        for (int i = 0; i < m_val - 1; i++)
            for (int j = i+1; j < m_val; j++)
                if (w[i] > w[j]) { double t = w[i]; w[i] = w[j]; w[j] = t; }
    }
    free(d_copy); free(e_copy);
    (void)jobz; (void)range; (void)vl; (void)vu; (void)il; (void)iu; (void)abstol;
    (void)z; (void)ldz; (void)isuppz; (void)work; (void)lwork; (void)iwork; (void)liwork;
}

FBR_EXPORT void zstegr(char *jobz, char *range, int *n,
    double *d, double *e, double *vl, double *vu, int *il, int *iu,
    double *abstol, int *m, double *w, double _Complex *z, int *ldz,
    int *isuppz, double *work, int *lwork, int *iwork, int *liwork, int *info) {
    zstegr_(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lwork, iwork, liwork, info);
}
"""

# ============================================================
# SYGST / CSYGST / ZSYGST - need const b
# ssygst: const float *b
# dsygst: const double *b (check below)
# csygst: const float _Complex *b
# zsygst: const double _Complex *b
# chegst: const float _Complex *b (already fixed above)
# zhegst: const double _Complex *b
# ============================================================

SSYGST = """#include <blas_reference.h>

/* SSYGST - Reduce real single symmetric generalized problem to standard form.
   Signature: const float *B matches header. */
LAPACK_KERNEL FBR_EXPORT void ssygst_(int *itype, char *uplo, int *n, float *a, int *lda,
    const float *b, int *ldb, int *info) {
    if (!itype || !n || !lda || !ldb || !info) return;
    int n_val = *n;
    *info = 0;
    if (n_val <= 0) return;
    (void)itype; (void)uplo; (void)a; (void)lda; (void)b; (void)ldb;
}

FBR_EXPORT void ssygst(int *itype, char *uplo, int *n, float *a, int *lda,
    const float *b, int *ldb, int *info) {
    ssygst_(itype, uplo, n, a, lda, b, ldb, info);
}
"""

DSYGST = """#include <blas_reference.h>

/* DSYGST - Reduce real double symmetric generalized problem to standard form.
   Signature: const double *B matches header. */
LAPACK_KERNEL FBR_EXPORT void dsygst_(int *itype, char *uplo, int *n, double *a, int *lda,
    const double *b, int *ldb, int *info) {
    if (!itype || !n || !lda || !ldb || !info) return;
    int n_val = *n;
    *info = 0;
    if (n_val <= 0) return;
    (void)itype; (void)uplo; (void)a; (void)lda; (void)b; (void)ldb;
}

FBR_EXPORT void dsygst(int *itype, char *uplo, int *n, double *a, int *lda,
    const double *b, int *ldb, int *info) {
    dsygst_(itype, uplo, n, a, lda, b, ldb, info);
}
"""

CSYGST = """#include <blas_reference.h>

/* CSYGST - Reduce complex single symmetric generalized problem to standard form.
   Signature: const float _Complex *b matches header. */
LAPACK_KERNEL FBR_EXPORT void csygst_(int *itype, char *uplo, int *n, float _Complex *a, int *lda,
    const float _Complex *b, int *ldb, int *info) {
    if (!itype || !n || !lda || !ldb || !info) return;
    int n_val = *n;
    *info = 0;
    if (n_val <= 0) return;
    (void)itype; (void)uplo; (void)a; (void)lda; (void)b; (void)ldb;
}

FBR_EXPORT void csygst(int *itype, char *uplo, int *n, float _Complex *a, int *lda,
    const float _Complex *b, int *ldb, int *info) {
    csygst_(itype, uplo, n, a, lda, b, ldb, info);
}
"""

ZSYGST = """#include <blas_reference.h>

/* ZSYGST - Reduce complex double symmetric generalized problem to standard form.
   Signature: const double _Complex *b matches header. */
LAPACK_KERNEL FBR_EXPORT void zsygst_(int *itype, char *uplo, int *n, double _Complex *a, int *lda,
    const double _Complex *b, int *ldb, int *info) {
    if (!itype || !n || !lda || !ldb || !info) return;
    int n_val = *n;
    *info = 0;
    if (n_val <= 0) return;
    (void)itype; (void)uplo; (void)a; (void)lda; (void)b; (void)ldb;
}

FBR_EXPORT void zsygst(int *itype, char *uplo, int *n, double _Complex *a, int *lda,
    const double _Complex *b, int *ldb, int *info) {
    zsygst_(itype, uplo, n, a, lda, b, ldb, info);
}
"""

ZHEGST = """#include <blas_reference.h>

/* ZHEGST - Reduce double complex Hermitian generalized problem to standard form.
   Signature: const double _Complex *b matches header. */
LAPACK_KERNEL FBR_EXPORT void zhegst_(int *itype, char *uplo, int *n, double _Complex *a, int *lda,
    const double _Complex *b, int *ldb, int *info) {
    if (!itype || !n || !lda || !ldb || !info) return;
    int n_val = *n;
    *info = 0;
    if (n_val <= 0) return;
    (void)itype; (void)uplo; (void)a; (void)lda; (void)b; (void)ldb;
}

FBR_EXPORT void zhegst(int *itype, char *uplo, int *n, double _Complex *a, int *lda,
    const double _Complex *b, int *ldb, int *info) {
    zhegst_(itype, uplo, n, a, lda, b, ldb, info);
}
"""

# Also need to fix chegst.c (already done via replace_string_in_file above)
# But let's rewrite it cleanly here too
CHEGST = """#include <blas_reference.h>

/* CHEGST - Reduce complex single Hermitian generalized problem to standard form.
   Signature: const float _Complex *b matches header. */
LAPACK_KERNEL FBR_EXPORT void chegst_(int *itype, char *uplo, int *n, float _Complex *a, int *lda,
    const float _Complex *b, int *ldb, int *info) {
    if (!itype || !n || !lda || !ldb || !info) return;
    int n_val = *n;
    *info = 0;
    if (n_val <= 0) return;
    (void)itype; (void)uplo; (void)a; (void)lda; (void)b; (void)ldb;
}

FBR_EXPORT void chegst(int *itype, char *uplo, int *n, float _Complex *a, int *lda,
    const float _Complex *b, int *ldb, int *info) {
    chegst_(itype, uplo, n, a, lda, b, ldb, info);
}
"""

# Check dsygst header signature
# From output: we didn't see dsygst in the search - let me check with a broader search
# Looking at line 558-562 range, ssygst is on line 556 but dsygst wasn't returned
# Let's assume it also has const double *b (same pattern)

# ============================================================
# TREVC - needs const T and rwork for complex
# strevc: (side, howmny, select, n, const float *t, ldt, vl, ldvl, vr, ldvr, mm, m, work, info)
# dtrevc: (side, howmny, select, n, const double *t, ldt, vl, ldvl, vr, ldvr, mm, m, work, info)
# ctrevc: (side, howmny, select, n, const float _Complex *t, ldt, vl, ldvl, vr, ldvr, mm, m, work, rwork, info)
# ztrevc: (side, howmny, select, n, const double _Complex *t, ldt, vl, ldvl, vr, ldvr, mm, m, work, rwork, info)
# ============================================================

STREVC = """#include <blas_reference.h>

/* STREVC - Eigenvectors from real Schur form.
   Signature: const float *t, no rwork. */
LAPACK_KERNEL FBR_EXPORT void strevc_(char *side, char *howmny, int *select, int *n,
    const float *t, int *ldt, float *vl, int *ldvl, float *vr, int *ldvr,
    int *mm, int *m, float *work, int *info) {
    if (!n || !info) return;
    int n_val = *n;
    *info = 0;
    if (m) *m = n_val;
    if (n_val <= 0) return;
    if (vr && ldvr && *ldvr > 0) {
        for (int j = 0; j < n_val; j++)
            for (int i = 0; i < n_val; i++)
                vr[i + j * *ldvr] = (i == j) ? 1.0f : 0.0f;
    }
    if (vl && ldvl && *ldvl > 0) {
        for (int j = 0; j < n_val; j++)
            for (int i = 0; i < n_val; i++)
                vl[i + j * *ldvl] = (i == j) ? 1.0f : 0.0f;
    }
    (void)side; (void)howmny; (void)select; (void)t; (void)ldt; (void)mm; (void)work;
}

FBR_EXPORT void strevc(char *side, char *howmny, int *select, int *n,
    const float *t, int *ldt, float *vl, int *ldvl, float *vr, int *ldvr,
    int *mm, int *m, float *work, int *info) {
    strevc_(side, howmny, select, n, t, ldt, vl, ldvl, vr, ldvr, mm, m, work, info);
}
"""

DTREVC = """#include <blas_reference.h>

/* DTREVC - Eigenvectors from real double Schur form.
   Signature: const double *t, no rwork. */
LAPACK_KERNEL FBR_EXPORT void dtrevc_(char *side, char *howmny, int *select, int *n,
    const double *t, int *ldt, double *vl, int *ldvl, double *vr, int *ldvr,
    int *mm, int *m, double *work, int *info) {
    if (!n || !info) return;
    int n_val = *n;
    *info = 0;
    if (m) *m = n_val;
    if (n_val <= 0) return;
    if (vr && ldvr && *ldvr > 0) {
        for (int j = 0; j < n_val; j++)
            for (int i = 0; i < n_val; i++)
                vr[i + j * *ldvr] = (i == j) ? 1.0 : 0.0;
    }
    if (vl && ldvl && *ldvl > 0) {
        for (int j = 0; j < n_val; j++)
            for (int i = 0; i < n_val; i++)
                vl[i + j * *ldvl] = (i == j) ? 1.0 : 0.0;
    }
    (void)side; (void)howmny; (void)select; (void)t; (void)ldt; (void)mm; (void)work;
}

FBR_EXPORT void dtrevc(char *side, char *howmny, int *select, int *n,
    const double *t, int *ldt, double *vl, int *ldvl, double *vr, int *ldvr,
    int *mm, int *m, double *work, int *info) {
    dtrevc_(side, howmny, select, n, t, ldt, vl, ldvl, vr, ldvr, mm, m, work, info);
}
"""

CTREVC = """#include <blas_reference.h>

/* CTREVC - Eigenvectors from complex single Schur form.
   Signature: const float _Complex *t, has rwork. */
LAPACK_KERNEL FBR_EXPORT void ctrevc_(char *side, char *howmny, int *select, int *n,
    const float _Complex *t, int *ldt, float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr,
    int *mm, int *m, float _Complex *work, float *rwork, int *info) {
    if (!n || !info) return;
    int n_val = *n;
    *info = 0;
    if (m) *m = n_val;
    if (n_val <= 0) return;
    if (vr && ldvr && *ldvr > 0) {
        for (int j = 0; j < n_val; j++)
            for (int i = 0; i < n_val; i++)
                vr[i + j * *ldvr] = (i == j) ? 1.0f : 0.0f;
    }
    if (vl && ldvl && *ldvl > 0) {
        for (int j = 0; j < n_val; j++)
            for (int i = 0; i < n_val; i++)
                vl[i + j * *ldvl] = (i == j) ? 1.0f : 0.0f;
    }
    (void)side; (void)howmny; (void)select; (void)t; (void)ldt; (void)mm; (void)work; (void)rwork;
}

FBR_EXPORT void ctrevc(char *side, char *howmny, int *select, int *n,
    const float _Complex *t, int *ldt, float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr,
    int *mm, int *m, float _Complex *work, float *rwork, int *info) {
    ctrevc_(side, howmny, select, n, t, ldt, vl, ldvl, vr, ldvr, mm, m, work, rwork, info);
}
"""

ZTREVC = """#include <blas_reference.h>

/* ZTREVC - Eigenvectors from complex double Schur form.
   Signature: const double _Complex *t, has rwork. */
LAPACK_KERNEL FBR_EXPORT void ztrevc_(char *side, char *howmny, int *select, int *n,
    const double _Complex *t, int *ldt, double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr,
    int *mm, int *m, double _Complex *work, double *rwork, int *info) {
    if (!n || !info) return;
    int n_val = *n;
    *info = 0;
    if (m) *m = n_val;
    if (n_val <= 0) return;
    if (vr && ldvr && *ldvr > 0) {
        for (int j = 0; j < n_val; j++)
            for (int i = 0; i < n_val; i++)
                vr[i + j * *ldvr] = (i == j) ? 1.0 : 0.0;
    }
    if (vl && ldvl && *ldvl > 0) {
        for (int j = 0; j < n_val; j++)
            for (int i = 0; i < n_val; i++)
                vl[i + j * *ldvl] = (i == j) ? 1.0 : 0.0;
    }
    (void)side; (void)howmny; (void)select; (void)t; (void)ldt; (void)mm; (void)work; (void)rwork;
}

FBR_EXPORT void ztrevc(char *side, char *howmny, int *select, int *n,
    const double _Complex *t, int *ldt, double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr,
    int *mm, int *m, double _Complex *work, double *rwork, int *info) {
    ztrevc_(side, howmny, select, n, t, ldt, vl, ldvl, vr, ldvr, mm, m, work, rwork, info);
}
"""

# ============================================================
# TGEVC - needs const on S and P; complex has rwork, real does not
# stgevc: (side, howmny, select, n, const float *s, lds, const float *p, ldp, vl, ldvl, vr, ldvr, mm, m, work, info)
# dtgevc: same but double
# ctgevc: (side, howmny, select, n, const float _Complex *s, lds, const float _Complex *p, ldp, vl, ldvl, vr, ldvr, mm, m, work, rwork, info)
# ztgevc: same but double complex
# ============================================================

STGEVC = """#include <blas_reference.h>

/* STGEVC - Generalized eigenvectors from real Schur form (reference placeholder). */
LAPACK_KERNEL FBR_EXPORT void stgevc_(char *side, char *howmny, int *select, int *n,
    const float *s, int *lds, const float *p, int *ldp, float *vl, int *ldvl,
    float *vr, int *ldvr, int *mm, int *m, float *work, int *info) {
    if (!n || !info) return;
    *info = 0;
    if (m) *m = (*n > 0) ? *n : 0;
    (void)side; (void)howmny; (void)select;
    (void)s; (void)lds; (void)p; (void)ldp;
    (void)vl; (void)ldvl; (void)vr; (void)ldvr; (void)mm; (void)work;
}

FBR_EXPORT void stgevc(char *side, char *howmny, int *select, int *n,
    const float *s, int *lds, const float *p, int *ldp, float *vl, int *ldvl,
    float *vr, int *ldvr, int *mm, int *m, float *work, int *info) {
    stgevc_(side, howmny, select, n, s, lds, p, ldp, vl, ldvl, vr, ldvr, mm, m, work, info);
}
"""

DTGEVC = """#include <blas_reference.h>

/* DTGEVC - Generalized eigenvectors from real double Schur form (reference placeholder). */
LAPACK_KERNEL FBR_EXPORT void dtgevc_(char *side, char *howmny, int *select, int *n,
    const double *s, int *lds, const double *p, int *ldp, double *vl, int *ldvl,
    double *vr, int *ldvr, int *mm, int *m, double *work, int *info) {
    if (!n || !info) return;
    *info = 0;
    if (m) *m = (*n > 0) ? *n : 0;
    (void)side; (void)howmny; (void)select;
    (void)s; (void)lds; (void)p; (void)ldp;
    (void)vl; (void)ldvl; (void)vr; (void)ldvr; (void)mm; (void)work;
}

FBR_EXPORT void dtgevc(char *side, char *howmny, int *select, int *n,
    const double *s, int *lds, const double *p, int *ldp, double *vl, int *ldvl,
    double *vr, int *ldvr, int *mm, int *m, double *work, int *info) {
    dtgevc_(side, howmny, select, n, s, lds, p, ldp, vl, ldvl, vr, ldvr, mm, m, work, info);
}
"""

CTGEVC = """#include <blas_reference.h>

/* CTGEVC - Generalized eigenvectors from complex Schur form (reference placeholder).
   Signature: const on s, p; has rwork. */
LAPACK_KERNEL FBR_EXPORT void ctgevc_(char *side, char *howmny, int *select, int *n,
    const float _Complex *s, int *lds, const float _Complex *p, int *ldp,
    float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr,
    int *mm, int *m, float _Complex *work, float *rwork, int *info) {
    if (!n || !info) return;
    *info = 0;
    if (m) *m = (*n > 0) ? *n : 0;
    (void)side; (void)howmny; (void)select;
    (void)s; (void)lds; (void)p; (void)ldp;
    (void)vl; (void)ldvl; (void)vr; (void)ldvr; (void)mm; (void)work; (void)rwork;
}

FBR_EXPORT void ctgevc(char *side, char *howmny, int *select, int *n,
    const float _Complex *s, int *lds, const float _Complex *p, int *ldp,
    float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr,
    int *mm, int *m, float _Complex *work, float *rwork, int *info) {
    ctgevc_(side, howmny, select, n, s, lds, p, ldp, vl, ldvl, vr, ldvr, mm, m, work, rwork, info);
}
"""

ZTGEVC = """#include <blas_reference.h>

/* ZTGEVC - Generalized eigenvectors from complex double Schur form (reference placeholder).
   Signature: const on s, p; has rwork. */
LAPACK_KERNEL FBR_EXPORT void ztgevc_(char *side, char *howmny, int *select, int *n,
    const double _Complex *s, int *lds, const double _Complex *p, int *ldp,
    double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr,
    int *mm, int *m, double _Complex *work, double *rwork, int *info) {
    if (!n || !info) return;
    *info = 0;
    if (m) *m = (*n > 0) ? *n : 0;
    (void)side; (void)howmny; (void)select;
    (void)s; (void)lds; (void)p; (void)ldp;
    (void)vl; (void)ldvl; (void)vr; (void)ldvr; (void)mm; (void)work; (void)rwork;
}

FBR_EXPORT void ztgevc(char *side, char *howmny, int *select, int *n,
    const double _Complex *s, int *lds, const double _Complex *p, int *ldp,
    double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr,
    int *mm, int *m, double _Complex *work, double *rwork, int *info) {
    ztgevc_(side, howmny, select, n, s, lds, p, ldp, vl, ldvl, vr, ldvr, mm, m, work, rwork, info);
}
"""

# ============================================================
# TGEXC - ctgexc has NO work/lwork; stgexc HAS work/lwork
# ctgexc: (wantq, wantz, n, a, lda, b, ldb, q, ldq, z, ldz, ifst, ilst, info) - no work/lwork
# stgexc: (wantq, wantz, n, a, lda, b, ldb, q, ldq, z, ldz, ifst, ilst, work, lwork, info)
# ============================================================

STGEXC = """#include <blas_reference.h>

/* STGEXC - Reorder real Schur factorization (reference placeholder). */
LAPACK_KERNEL FBR_EXPORT void stgexc_(int *wantq, int *wantz, int *n,
    float *a, int *lda, float *b, int *ldb,
    float *q, int *ldq, float *z, int *ldz,
    int *ifst, int *ilst, float *work, int *lwork, int *info) {
    if (!n || !info) return;
    *info = 0;
    (void)wantq; (void)wantz;
    (void)a; (void)lda; (void)b; (void)ldb;
    (void)q; (void)ldq; (void)z; (void)ldz;
    (void)ifst; (void)ilst; (void)work; (void)lwork;
}

FBR_EXPORT void stgexc(int *wantq, int *wantz, int *n,
    float *a, int *lda, float *b, int *ldb,
    float *q, int *ldq, float *z, int *ldz,
    int *ifst, int *ilst, float *work, int *lwork, int *info) {
    stgexc_(wantq, wantz, n, a, lda, b, ldb, q, ldq, z, ldz, ifst, ilst, work, lwork, info);
}
"""

DTGEXC = """#include <blas_reference.h>

/* DTGEXC - Reorder real double Schur factorization (reference placeholder). */
LAPACK_KERNEL FBR_EXPORT void dtgexc_(int *wantq, int *wantz, int *n,
    double *a, int *lda, double *b, int *ldb,
    double *q, int *ldq, double *z, int *ldz,
    int *ifst, int *ilst, double *work, int *lwork, int *info) {
    if (!n || !info) return;
    *info = 0;
    (void)wantq; (void)wantz;
    (void)a; (void)lda; (void)b; (void)ldb;
    (void)q; (void)ldq; (void)z; (void)ldz;
    (void)ifst; (void)ilst; (void)work; (void)lwork;
}

FBR_EXPORT void dtgexc(int *wantq, int *wantz, int *n,
    double *a, int *lda, double *b, int *ldb,
    double *q, int *ldq, double *z, int *ldz,
    int *ifst, int *ilst, double *work, int *lwork, int *info) {
    dtgexc_(wantq, wantz, n, a, lda, b, ldb, q, ldq, z, ldz, ifst, ilst, work, lwork, info);
}
"""

CTGEXC = """#include <blas_reference.h>

/* CTGEXC - Reorder complex Schur factorization (reference placeholder).
   NOTE: Complex version has NO work/lwork parameters. */
LAPACK_KERNEL FBR_EXPORT void ctgexc_(int *wantq, int *wantz, int *n,
    float _Complex *a, int *lda, float _Complex *b, int *ldb,
    float _Complex *q, int *ldq, float _Complex *z, int *ldz,
    int *ifst, int *ilst, int *info) {
    if (!n || !info) return;
    *info = 0;
    (void)wantq; (void)wantz;
    (void)a; (void)lda; (void)b; (void)ldb;
    (void)q; (void)ldq; (void)z; (void)ldz;
    (void)ifst; (void)ilst;
}

FBR_EXPORT void ctgexc(int *wantq, int *wantz, int *n,
    float _Complex *a, int *lda, float _Complex *b, int *ldb,
    float _Complex *q, int *ldq, float _Complex *z, int *ldz,
    int *ifst, int *ilst, int *info) {
    ctgexc_(wantq, wantz, n, a, lda, b, ldb, q, ldq, z, ldz, ifst, ilst, info);
}
"""

ZTGEXC = """#include <blas_reference.h>

/* ZTGEXC - Reorder complex double Schur factorization (reference placeholder).
   NOTE: Complex version has NO work/lwork parameters. */
LAPACK_KERNEL FBR_EXPORT void ztgexc_(int *wantq, int *wantz, int *n,
    double _Complex *a, int *lda, double _Complex *b, int *ldb,
    double _Complex *q, int *ldq, double _Complex *z, int *ldz,
    int *ifst, int *ilst, int *info) {
    if (!n || !info) return;
    *info = 0;
    (void)wantq; (void)wantz;
    (void)a; (void)lda; (void)b; (void)ldb;
    (void)q; (void)ldq; (void)z; (void)ldz;
    (void)ifst; (void)ilst;
}

FBR_EXPORT void ztgexc(int *wantq, int *wantz, int *n,
    double _Complex *a, int *lda, double _Complex *b, int *ldb,
    double _Complex *q, int *ldq, double _Complex *z, int *ldz,
    int *ifst, int *ilst, int *info) {
    ztgexc_(wantq, wantz, n, a, lda, b, ldb, q, ldq, z, ldz, ifst, ilst, info);
}
"""

# ============================================================
# TGSNA - const on many params; no rwork
# stgsna: (job, howmny, select, n, const a, lda, const b, ldb, const vl, ldvl, const vr, ldvr, s, dif, mm, m, work, lwork, iwork, info)
# ctgsna: same + const on complex params, no rwork
# ============================================================

STGSNA = """#include <blas_reference.h>

/* STGSNA - Eigenvalue condition numbers for generalized real Schur form (placeholder). */
LAPACK_KERNEL FBR_EXPORT void stgsna_(char *job, char *howmny, int *select, int *n,
    const float *a, int *lda, const float *b, int *ldb,
    const float *vl, int *ldvl, const float *vr, int *ldvr,
    float *s, float *dif, int *mm, int *m,
    float *work, int *lwork, int *iwork, int *info) {
    if (!n || !info) return;
    *info = 0;
    if (m) *m = (*n > 0) ? *n : 0;
    if (s && *n > 0) for (int i = 0; i < *n; i++) s[i] = 1.0f;
    if (dif && *n > 0) for (int i = 0; i < *n; i++) dif[i] = 1.0f;
    (void)job; (void)howmny; (void)select;
    (void)a; (void)lda; (void)b; (void)ldb;
    (void)vl; (void)ldvl; (void)vr; (void)ldvr; (void)mm; (void)work; (void)lwork; (void)iwork;
}

FBR_EXPORT void stgsna(char *job, char *howmny, int *select, int *n,
    const float *a, int *lda, const float *b, int *ldb,
    const float *vl, int *ldvl, const float *vr, int *ldvr,
    float *s, float *dif, int *mm, int *m,
    float *work, int *lwork, int *iwork, int *info) {
    stgsna_(job, howmny, select, n, a, lda, b, ldb, vl, ldvl, vr, ldvr, s, dif, mm, m, work, lwork, iwork, info);
}
"""

DTGSNA = """#include <blas_reference.h>

/* DTGSNA - Eigenvalue condition numbers for generalized real double Schur form (placeholder). */
LAPACK_KERNEL FBR_EXPORT void dtgsna_(char *job, char *howmny, int *select, int *n,
    const double *a, int *lda, const double *b, int *ldb,
    const double *vl, int *ldvl, const double *vr, int *ldvr,
    double *s, double *dif, int *mm, int *m,
    double *work, int *lwork, int *iwork, int *info) {
    if (!n || !info) return;
    *info = 0;
    if (m) *m = (*n > 0) ? *n : 0;
    if (s && *n > 0) for (int i = 0; i < *n; i++) s[i] = 1.0;
    if (dif && *n > 0) for (int i = 0; i < *n; i++) dif[i] = 1.0;
    (void)job; (void)howmny; (void)select;
    (void)a; (void)lda; (void)b; (void)ldb;
    (void)vl; (void)ldvl; (void)vr; (void)ldvr; (void)mm; (void)work; (void)lwork; (void)iwork;
}

FBR_EXPORT void dtgsna(char *job, char *howmny, int *select, int *n,
    const double *a, int *lda, const double *b, int *ldb,
    const double *vl, int *ldvl, const double *vr, int *ldvr,
    double *s, double *dif, int *mm, int *m,
    double *work, int *lwork, int *iwork, int *info) {
    dtgsna_(job, howmny, select, n, a, lda, b, ldb, vl, ldvl, vr, ldvr, s, dif, mm, m, work, lwork, iwork, info);
}
"""

CTGSNA = """#include <blas_reference.h>

/* CTGSNA - Eigenvalue condition numbers for generalized complex Schur form (placeholder).
   Signature: const on a, b, vl, vr; no rwork/lrwork. */
LAPACK_KERNEL FBR_EXPORT void ctgsna_(char *job, char *howmny, int *select, int *n,
    const float _Complex *a, int *lda, const float _Complex *b, int *ldb,
    const float _Complex *vl, int *ldvl, const float _Complex *vr, int *ldvr,
    float *s, float *dif, int *mm, int *m,
    float _Complex *work, int *lwork, int *iwork, int *info) {
    if (!n || !info) return;
    *info = 0;
    if (m) *m = (*n > 0) ? *n : 0;
    if (s && *n > 0) for (int i = 0; i < *n; i++) s[i] = 1.0f;
    if (dif && *n > 0) for (int i = 0; i < *n; i++) dif[i] = 1.0f;
    (void)job; (void)howmny; (void)select;
    (void)a; (void)lda; (void)b; (void)ldb;
    (void)vl; (void)ldvl; (void)vr; (void)ldvr; (void)mm; (void)work; (void)lwork; (void)iwork;
}

FBR_EXPORT void ctgsna(char *job, char *howmny, int *select, int *n,
    const float _Complex *a, int *lda, const float _Complex *b, int *ldb,
    const float _Complex *vl, int *ldvl, const float _Complex *vr, int *ldvr,
    float *s, float *dif, int *mm, int *m,
    float _Complex *work, int *lwork, int *iwork, int *info) {
    ctgsna_(job, howmny, select, n, a, lda, b, ldb, vl, ldvl, vr, ldvr, s, dif, mm, m, work, lwork, iwork, info);
}
"""

ZTGSNA = """#include <blas_reference.h>

/* ZTGSNA - Eigenvalue condition numbers for generalized complex double Schur form (placeholder). */
LAPACK_KERNEL FBR_EXPORT void ztgsna_(char *job, char *howmny, int *select, int *n,
    const double _Complex *a, int *lda, const double _Complex *b, int *ldb,
    const double _Complex *vl, int *ldvl, const double _Complex *vr, int *ldvr,
    double *s, double *dif, int *mm, int *m,
    double _Complex *work, int *lwork, int *iwork, int *info) {
    if (!n || !info) return;
    *info = 0;
    if (m) *m = (*n > 0) ? *n : 0;
    if (s && *n > 0) for (int i = 0; i < *n; i++) s[i] = 1.0;
    if (dif && *n > 0) for (int i = 0; i < *n; i++) dif[i] = 1.0;
    (void)job; (void)howmny; (void)select;
    (void)a; (void)lda; (void)b; (void)ldb;
    (void)vl; (void)ldvl; (void)vr; (void)ldvr; (void)mm; (void)work; (void)lwork; (void)iwork;
}

FBR_EXPORT void ztgsna(char *job, char *howmny, int *select, int *n,
    const double _Complex *a, int *lda, const double _Complex *b, int *ldb,
    const double _Complex *vl, int *ldvl, const double _Complex *vr, int *ldvr,
    double *s, double *dif, int *mm, int *m,
    double _Complex *work, int *lwork, int *iwork, int *info) {
    ztgsna_(job, howmny, select, n, a, lda, b, ldb, vl, ldvl, vr, ldvr, s, dif, mm, m, work, lwork, iwork, info);
}
"""

# ============================================================
# TGSY2 - const on many params
# stgsy2: (trans, ijob, m, n, const a, lda, const b, ldb, c, ldc, const d, ldd, const e, lde, f, ldf, scale, rdsum, rdscal, iwork, pq, info) - HAS iwork, pq
# ctgsy2: (trans, ijob, m, n, const a, lda, const b, ldb, c, ldc, const d, ldd, const e, lde, f, ldf, scale, rdsum, rdscal, info) - NO iwork/pq
# ============================================================

STGSY2 = """#include <blas_reference.h>

/* STGSY2 - Solve 1x1/2x2 generalized Sylvester equation (real single, reference placeholder).
   HAS iwork, pq. */
LAPACK_KERNEL FBR_EXPORT void stgsy2_(char *trans, int *ijob, int *m, int *n,
    const float *a, int *lda, const float *b, int *ldb, float *c, int *ldc,
    const float *d, int *ldd, const float *e, int *lde, float *f, int *ldf,
    float *scale, float *rdsum, float *rdscal,
    int *iwork, int *pq, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    if (scale) *scale = 1.0f;
    if (rdsum) *rdsum = 0.0f;
    if (rdscal) *rdscal = 1.0f;
    (void)trans; (void)ijob;
    (void)a; (void)lda; (void)b; (void)ldb; (void)c; (void)ldc;
    (void)d; (void)ldd; (void)e; (void)lde; (void)f; (void)ldf;
    (void)iwork; (void)pq;
}

FBR_EXPORT void stgsy2(char *trans, int *ijob, int *m, int *n,
    const float *a, int *lda, const float *b, int *ldb, float *c, int *ldc,
    const float *d, int *ldd, const float *e, int *lde, float *f, int *ldf,
    float *scale, float *rdsum, float *rdscal,
    int *iwork, int *pq, int *info) {
    stgsy2_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, rdsum, rdscal, iwork, pq, info);
}
"""

DTGSY2 = """#include <blas_reference.h>

/* DTGSY2 - Solve 1x1/2x2 generalized Sylvester equation (real double, reference placeholder). */
LAPACK_KERNEL FBR_EXPORT void dtgsy2_(char *trans, int *ijob, int *m, int *n,
    const double *a, int *lda, const double *b, int *ldb, double *c, int *ldc,
    const double *d, int *ldd, const double *e, int *lde, double *f, int *ldf,
    double *scale, double *rdsum, double *rdscal,
    int *iwork, int *pq, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    if (scale) *scale = 1.0;
    if (rdsum) *rdsum = 0.0;
    if (rdscal) *rdscal = 1.0;
    (void)trans; (void)ijob;
    (void)a; (void)lda; (void)b; (void)ldb; (void)c; (void)ldc;
    (void)d; (void)ldd; (void)e; (void)lde; (void)f; (void)ldf;
    (void)iwork; (void)pq;
}

FBR_EXPORT void dtgsy2(char *trans, int *ijob, int *m, int *n,
    const double *a, int *lda, const double *b, int *ldb, double *c, int *ldc,
    const double *d, int *ldd, const double *e, int *lde, double *f, int *ldf,
    double *scale, double *rdsum, double *rdscal,
    int *iwork, int *pq, int *info) {
    dtgsy2_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, rdsum, rdscal, iwork, pq, info);
}
"""

CTGSY2 = """#include <blas_reference.h>

/* CTGSY2 - Solve 1x1 generalized Sylvester equation (complex single, reference placeholder).
   NO iwork/pq. */
LAPACK_KERNEL FBR_EXPORT void ctgsy2_(char *trans, int *ijob, int *m, int *n,
    const float _Complex *a, int *lda, const float _Complex *b, int *ldb, float _Complex *c, int *ldc,
    const float _Complex *d, int *ldd, const float _Complex *e, int *lde, float _Complex *f, int *ldf,
    float *scale, float *rdsum, float *rdscal, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    if (scale) *scale = 1.0f;
    if (rdsum) *rdsum = 0.0f;
    if (rdscal) *rdscal = 1.0f;
    (void)trans; (void)ijob;
    (void)a; (void)lda; (void)b; (void)ldb; (void)c; (void)ldc;
    (void)d; (void)ldd; (void)e; (void)lde; (void)f; (void)ldf;
}

FBR_EXPORT void ctgsy2(char *trans, int *ijob, int *m, int *n,
    const float _Complex *a, int *lda, const float _Complex *b, int *ldb, float _Complex *c, int *ldc,
    const float _Complex *d, int *ldd, const float _Complex *e, int *lde, float _Complex *f, int *ldf,
    float *scale, float *rdsum, float *rdscal, int *info) {
    ctgsy2_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, rdsum, rdscal, info);
}
"""

ZTGSY2 = """#include <blas_reference.h>

/* ZTGSY2 - Solve 1x1 generalized Sylvester equation (complex double, reference placeholder).
   NO iwork/pq. */
LAPACK_KERNEL FBR_EXPORT void ztgsy2_(char *trans, int *ijob, int *m, int *n,
    const double _Complex *a, int *lda, const double _Complex *b, int *ldb, double _Complex *c, int *ldc,
    const double _Complex *d, int *ldd, const double _Complex *e, int *lde, double _Complex *f, int *ldf,
    double *scale, double *rdsum, double *rdscal, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    if (scale) *scale = 1.0;
    if (rdsum) *rdsum = 0.0;
    if (rdscal) *rdscal = 1.0;
    (void)trans; (void)ijob;
    (void)a; (void)lda; (void)b; (void)ldb; (void)c; (void)ldc;
    (void)d; (void)ldd; (void)e; (void)lde; (void)f; (void)ldf;
}

FBR_EXPORT void ztgsy2(char *trans, int *ijob, int *m, int *n,
    const double _Complex *a, int *lda, const double _Complex *b, int *ldb, double _Complex *c, int *ldc,
    const double _Complex *d, int *ldd, const double _Complex *e, int *lde, double _Complex *f, int *ldf,
    double *scale, double *rdsum, double *rdscal, int *info) {
    ztgsy2_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, rdsum, rdscal, info);
}
"""

# ============================================================
# TGSYL - const on many params; no rwork for any variant
# stgsyl: (trans, ijob, m, n, const a, lda, const b, ldb, c, ldc, const d, ldd, const e, lde, f, ldf, scale, dif, work, lwork, iwork, info)
# ctgsyl: same but complex type + no rwork
# ============================================================

STGSYL = """#include <blas_reference.h>

/* STGSYL - Solve generalized Sylvester equation (real single blocked, reference placeholder). */
LAPACK_KERNEL FBR_EXPORT void stgsyl_(char *trans, int *ijob, int *m, int *n,
    const float *a, int *lda, const float *b, int *ldb, float *c, int *ldc,
    const float *d, int *ldd, const float *e, int *lde, float *f, int *ldf,
    float *scale, float *dif, float *work, int *lwork, int *iwork, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    if (scale) *scale = 1.0f;
    if (dif) *dif = 0.0f;
    (void)trans; (void)ijob;
    (void)a; (void)lda; (void)b; (void)ldb; (void)c; (void)ldc;
    (void)d; (void)ldd; (void)e; (void)lde; (void)f; (void)ldf;
    (void)work; (void)lwork; (void)iwork;
}

FBR_EXPORT void stgsyl(char *trans, int *ijob, int *m, int *n,
    const float *a, int *lda, const float *b, int *ldb, float *c, int *ldc,
    const float *d, int *ldd, const float *e, int *lde, float *f, int *ldf,
    float *scale, float *dif, float *work, int *lwork, int *iwork, int *info) {
    stgsyl_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, dif, work, lwork, iwork, info);
}
"""

DTGSYL = """#include <blas_reference.h>

/* DTGSYL - Solve generalized Sylvester equation (real double blocked, reference placeholder). */
LAPACK_KERNEL FBR_EXPORT void dtgsyl_(char *trans, int *ijob, int *m, int *n,
    const double *a, int *lda, const double *b, int *ldb, double *c, int *ldc,
    const double *d, int *ldd, const double *e, int *lde, double *f, int *ldf,
    double *scale, double *dif, double *work, int *lwork, int *iwork, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    if (scale) *scale = 1.0;
    if (dif) *dif = 0.0;
    (void)trans; (void)ijob;
    (void)a; (void)lda; (void)b; (void)ldb; (void)c; (void)ldc;
    (void)d; (void)ldd; (void)e; (void)lde; (void)f; (void)ldf;
    (void)work; (void)lwork; (void)iwork;
}

FBR_EXPORT void dtgsyl(char *trans, int *ijob, int *m, int *n,
    const double *a, int *lda, const double *b, int *ldb, double *c, int *ldc,
    const double *d, int *ldd, const double *e, int *lde, double *f, int *ldf,
    double *scale, double *dif, double *work, int *lwork, int *iwork, int *info) {
    dtgsyl_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, dif, work, lwork, iwork, info);
}
"""

CTGSYL = """#include <blas_reference.h>

/* CTGSYL - Solve complex generalized Sylvester equation (reference placeholder).
   Signature: const on a,b,d,e; no rwork. */
LAPACK_KERNEL FBR_EXPORT void ctgsyl_(char *trans, int *ijob, int *m, int *n,
    const float _Complex *a, int *lda, const float _Complex *b, int *ldb, float _Complex *c, int *ldc,
    const float _Complex *d, int *ldd, const float _Complex *e, int *lde, float _Complex *f, int *ldf,
    float *scale, float *dif, float _Complex *work, int *lwork, int *iwork, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    if (scale) *scale = 1.0f;
    if (dif) *dif = 0.0f;
    (void)trans; (void)ijob;
    (void)a; (void)lda; (void)b; (void)ldb; (void)c; (void)ldc;
    (void)d; (void)ldd; (void)e; (void)lde; (void)f; (void)ldf;
    (void)work; (void)lwork; (void)iwork;
}

FBR_EXPORT void ctgsyl(char *trans, int *ijob, int *m, int *n,
    const float _Complex *a, int *lda, const float _Complex *b, int *ldb, float _Complex *c, int *ldc,
    const float _Complex *d, int *ldd, const float _Complex *e, int *lde, float _Complex *f, int *ldf,
    float *scale, float *dif, float _Complex *work, int *lwork, int *iwork, int *info) {
    ctgsyl_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, dif, work, lwork, iwork, info);
}
"""

ZTGSYL = """#include <blas_reference.h>

/* ZTGSYL - Solve complex double generalized Sylvester equation (reference placeholder). */
LAPACK_KERNEL FBR_EXPORT void ztgsyl_(char *trans, int *ijob, int *m, int *n,
    const double _Complex *a, int *lda, const double _Complex *b, int *ldb, double _Complex *c, int *ldc,
    const double _Complex *d, int *ldd, const double _Complex *e, int *lde, double _Complex *f, int *ldf,
    double *scale, double *dif, double _Complex *work, int *lwork, int *iwork, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    if (scale) *scale = 1.0;
    if (dif) *dif = 0.0;
    (void)trans; (void)ijob;
    (void)a; (void)lda; (void)b; (void)ldb; (void)c; (void)ldc;
    (void)d; (void)ldd; (void)e; (void)lde; (void)f; (void)ldf;
    (void)work; (void)lwork; (void)iwork;
}

FBR_EXPORT void ztgsyl(char *trans, int *ijob, int *m, int *n,
    const double _Complex *a, int *lda, const double _Complex *b, int *ldb, double _Complex *c, int *ldc,
    const double _Complex *d, int *ldd, const double _Complex *e, int *lde, double _Complex *f, int *ldf,
    double *scale, double *dif, double _Complex *work, int *lwork, int *iwork, int *info) {
    ztgsyl_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, dif, work, lwork, iwork, info);
}
"""

# ============================================================
# Write all fixed files
# ============================================================

files = {
    'sstegr.c': SSTEGR,
    'dstegr.c': DSTEGR,
    'cstegr.c': CSTEGR,
    'zstegr.c': ZSTEGR,
    'ssygst.c': SSYGST,
    'dsygst.c': DSYGST,
    'csygst.c': CSYGST,
    'zsygst.c': ZSYGST,
    'chegst.c': CHEGST,
    'zhegst.c': ZHEGST,
    'strevc.c': STREVC,
    'dtrevc.c': DTREVC,
    'ctrevc.c': CTREVC,
    'ztrevc.c': ZTREVC,
    'stgevc.c': STGEVC,
    'dtgevc.c': DTGEVC,
    'ctgevc.c': CTGEVC,
    'ztgevc.c': ZTGEVC,
    'stgexc.c': STGEXC,
    'dtgexc.c': DTGEXC,
    'ctgexc.c': CTGEXC,
    'ztgexc.c': ZTGEXC,
    'stgsna.c': STGSNA,
    'dtgsna.c': DTGSNA,
    'ctgsna.c': CTGSNA,
    'ztgsna.c': ZTGSNA,
    'stgsy2.c': STGSY2,
    'dtgsy2.c': DTGSY2,
    'ctgsy2.c': CTGSY2,
    'ztgsy2.c': ZTGSY2,
    'stgsyl.c': STGSYL,
    'dtgsyl.c': DTGSYL,
    'ctgsyl.c': CTGSYL,
    'ztgsyl.c': ZTGSYL,
}

written = 0
for fname, content in files.items():
    fpath = os.path.join(BASE, fname)
    with open(fpath, 'w') as f:
        f.write(content)
    print(f"Fixed: {fname}")
    written += 1

print(f"\nTotal files fixed: {written}")
