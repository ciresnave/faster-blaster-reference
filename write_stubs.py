#!/usr/bin/env python3
"""Implement 12 LAPACK stubs"""
import os

base = r'c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src\lapack\computational'

files = {

'zgttrf.c': r"""#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* ZGTTRF - LU factorization of double complex general tridiagonal matrix */
LAPACK_KERNEL FBR_EXPORT void zgttrf_(int *n, double _Complex *dl, double _Complex *d,
    double _Complex *du, double _Complex *du2, int *ipiv, int *info) {
    int n_val = *n;
    *info = 0;
    if (n_val < 0) { *info = -1; return; }
    if (n_val == 0) return;

    for (int i = 0; i < n_val - 2; i++) {
        __real__(du2[i]) = 0.0;
        __imag__(du2[i]) = 0.0;
    }

    for (int i = 0; i < n_val; i++) {
        ipiv[i] = i + 1;
        if (i + 1 < n_val) {
            double dl_abs2 = __real__(dl[i])*__real__(dl[i]) + __imag__(dl[i])*__imag__(dl[i]);
            double d_abs2  = __real__(d[i]) *__real__(d[i])  + __imag__(d[i]) *__imag__(d[i]);
            if (dl_abs2 > d_abs2) {
                double _Complex tmp = d[i];
                d[i] = dl[i]; dl[i] = tmp;
                ipiv[i] = i + 2;
                if (i + 1 < n_val - 1) {
                    du2[i] = du[i]; du[i] = du[i+1];
                }
            }
        }
        double d_abs2 = __real__(d[i])*__real__(d[i]) + __imag__(d[i])*__imag__(d[i]);
        if (d_abs2 == 0.0) {
            if (*info == 0) *info = i + 1;
            return;
        }
        if (i + 1 < n_val) {
            double denom = d_abs2;
            double dl_re = __real__(dl[i]), dl_im = __imag__(dl[i]);
            double d_re  = __real__(d[i]),  d_im  = __imag__(d[i]);
            __real__(dl[i]) = (dl_re*d_re + dl_im*d_im) / denom;
            __imag__(dl[i]) = (dl_im*d_re - dl_re*d_im) / denom;
            double mul_re = __real__(dl[i])*__real__(du[i]) - __imag__(dl[i])*__imag__(du[i]);
            double mul_im = __real__(dl[i])*__imag__(du[i]) + __imag__(dl[i])*__real__(du[i]);
            __real__(d[i+1]) -= mul_re;
            __imag__(d[i+1]) -= mul_im;
        }
    }
}

FBR_EXPORT void zgttrf(int *n, double _Complex *dl, double _Complex *d,
    double _Complex *du, double _Complex *du2, int *ipiv, int *info) {
    zgttrf_(n, dl, d, du, du2, ipiv, info);
}
""",

'zgttrs.c': r"""#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* ZGTTRS - Solve double complex general tridiagonal system */
LAPACK_KERNEL FBR_EXPORT void zgttrs_(const char *trans, const int *n, const int *nrhs,
    double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *du2,
    const int *ipiv, double _Complex *B, const int *ldb, int *info) {
    int n_val = *n, nrhs_val = *nrhs, ldb_val = *ldb;
    *info = 0;
    if (n_val <= 0 || nrhs_val <= 0) return;

    for (int i = 0; i < n_val; i++) {
        int piv = ipiv[i] - 1;
        if (piv != i) {
            for (int j = 0; j < nrhs_val; j++) {
                double _Complex tmp = B[i + j*ldb_val];
                B[i + j*ldb_val] = B[piv + j*ldb_val];
                B[piv + j*ldb_val] = tmp;
            }
        }
    }

    for (int i = 0; i < n_val - 1; i++) {
        for (int j = 0; j < nrhs_val; j++) {
            double br_re = __real__(B[i + j*ldb_val]), br_im = __imag__(B[i + j*ldb_val]);
            double dl_re = __real__(dl[i]), dl_im = __imag__(dl[i]);
            __real__(B[i+1 + j*ldb_val]) -= dl_re*br_re - dl_im*br_im;
            __imag__(B[i+1 + j*ldb_val]) -= dl_re*br_im + dl_im*br_re;
        }
    }

    for (int j = 0; j < nrhs_val; j++) {
        {
            double d_re = __real__(d[n_val-1]), d_im = __imag__(d[n_val-1]);
            double denom = d_re*d_re + d_im*d_im;
            double b_re = __real__(B[n_val-1 + j*ldb_val]);
            double b_im = __imag__(B[n_val-1 + j*ldb_val]);
            __real__(B[n_val-1 + j*ldb_val]) = (b_re*d_re + b_im*d_im) / denom;
            __imag__(B[n_val-1 + j*ldb_val]) = (b_im*d_re - b_re*d_im) / denom;
        }
        if (n_val > 1) {
            double b_re = __real__(B[n_val-2 + j*ldb_val]) - (__real__(du[n_val-2])*__real__(B[n_val-1 + j*ldb_val]) - __imag__(du[n_val-2])*__imag__(B[n_val-1 + j*ldb_val]));
            double b_im = __imag__(B[n_val-2 + j*ldb_val]) - (__real__(du[n_val-2])*__imag__(B[n_val-1 + j*ldb_val]) + __imag__(du[n_val-2])*__real__(B[n_val-1 + j*ldb_val]));
            double d_re = __real__(d[n_val-2]), d_im = __imag__(d[n_val-2]);
            double denom = d_re*d_re + d_im*d_im;
            __real__(B[n_val-2 + j*ldb_val]) = (b_re*d_re + b_im*d_im) / denom;
            __imag__(B[n_val-2 + j*ldb_val]) = (b_im*d_re - b_re*d_im) / denom;
        }
        for (int i = n_val - 3; i >= 0; i--) {
            double bx_re = __real__(B[i+1 + j*ldb_val]), bx_im = __imag__(B[i+1 + j*ldb_val]);
            double by_re = __real__(B[i+2 + j*ldb_val]), by_im = __imag__(B[i+2 + j*ldb_val]);
            double b_re = __real__(B[i + j*ldb_val])
                - (__real__(du[i])*bx_re - __imag__(du[i])*bx_im)
                - (__real__(du2[i])*by_re - __imag__(du2[i])*by_im);
            double b_im = __imag__(B[i + j*ldb_val])
                - (__real__(du[i])*bx_im + __imag__(du[i])*bx_re)
                - (__real__(du2[i])*by_im + __imag__(du2[i])*by_re);
            double d_re = __real__(d[i]), d_im = __imag__(d[i]);
            double denom = d_re*d_re + d_im*d_im;
            __real__(B[i + j*ldb_val]) = (b_re*d_re + b_im*d_im) / denom;
            __imag__(B[i + j*ldb_val]) = (b_im*d_re - b_re*d_im) / denom;
        }
    }
}

FBR_EXPORT void zgttrs(const char *trans, const int *n, const int *nrhs,
    double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *du2,
    const int *ipiv, double _Complex *B, const int *ldb, int *info) {
    zgttrs_(trans, n, nrhs, dl, d, du, du2, ipiv, B, ldb, info);
}
""",

'cpttrf.c': r"""#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* CPTTRF - Cholesky factorization of complex Hermitian positive definite tridiagonal matrix.
   d (real) is the diagonal; e (complex) is the subdiagonal. */
LAPACK_KERNEL FBR_EXPORT void cpttrf_(int *n, float *d, float _Complex *e, int *info) {
    int n_val = *n;
    *info = 0;
    if (n_val <= 0) return;

    for (int i = 0; i < n_val - 1; i++) {
        if (d[i] <= 0.0f) {
            *info = i + 1;
            return;
        }
        /* e[i] = e[i] / d[i]  (complex / real) */
        float inv_d = 1.0f / d[i];
        __real__(e[i]) *= inv_d;
        __imag__(e[i]) *= inv_d;
        /* d[i+1] -= |e[i]|^2 * d[i] = (e[i]*d[i]) * conj(e[i]) */
        float e_re = __real__(e[i]), e_im = __imag__(e[i]);
        d[i+1] -= (e_re*e_re + e_im*e_im) * d[i];
    }
    if (d[n_val-1] <= 0.0f) {
        *info = n_val;
    }
}

FBR_EXPORT void cpttrf(int *n, float *d, float _Complex *e, int *info) {
    cpttrf_(n, d, e, info);
}
""",

'cpttrs.c': r"""#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* CPTTRS - Solve complex Hermitian positive definite tridiagonal system
   using factorization from CPTTRF. */
LAPACK_KERNEL FBR_EXPORT void cpttrs_(const char *uplo, const int *n, const int *nrhs,
    const float *d, const float _Complex *e, float _Complex *B, const int *ldb, int *info) {
    int n_val = *n, nrhs_val = *nrhs, ldb_val = *ldb;
    *info = 0;
    if (n_val <= 0 || nrhs_val <= 0) return;

    for (int j = 0; j < nrhs_val; j++) {
        /* Forward: L*y = b, where L has subdiagonal e */
        for (int i = 1; i < n_val; i++) {
            float e_re = __real__(e[i-1]), e_im = __imag__(e[i-1]);
            float b_re = __real__(B[i-1 + j*ldb_val]), b_im = __imag__(B[i-1 + j*ldb_val]);
            __real__(B[i + j*ldb_val]) -= e_re*b_re - e_im*b_im;
            __imag__(B[i + j*ldb_val]) -= e_re*b_im + e_im*b_re;
        }
        /* Scale by D (real diagonal) */
        for (int i = 0; i < n_val; i++) {
            if (d[i] != 0.0f) {
                float inv_d = 1.0f / d[i];
                __real__(B[i + j*ldb_val]) *= inv_d;
                __imag__(B[i + j*ldb_val]) *= inv_d;
            }
        }
        /* Backward: L^H*x = y, where L^H has superdiagonal conj(e) */
        for (int i = n_val - 2; i >= 0; i--) {
            /* B[i] -= conj(e[i]) * B[i+1] */
            float ce_re =  __real__(e[i]), ce_im = -__imag__(e[i]);  /* conj(e[i]) */
            float b_re = __real__(B[i+1 + j*ldb_val]), b_im = __imag__(B[i+1 + j*ldb_val]);
            __real__(B[i + j*ldb_val]) -= ce_re*b_re - ce_im*b_im;
            __imag__(B[i + j*ldb_val]) -= ce_re*b_im + ce_im*b_re;
        }
    }
}

FBR_EXPORT void cpttrs(const char *uplo, const int *n, const int *nrhs,
    const float *d, const float _Complex *e, float _Complex *B, const int *ldb, int *info) {
    cpttrs_(uplo, n, nrhs, d, e, B, ldb, info);
}
""",

'zpttrf.c': r"""#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* ZPTTRF - Cholesky factorization of double complex Hermitian positive definite tridiagonal. */
LAPACK_KERNEL FBR_EXPORT void zpttrf_(int *n, double *d, double _Complex *e, int *info) {
    int n_val = *n;
    *info = 0;
    if (n_val <= 0) return;

    for (int i = 0; i < n_val - 1; i++) {
        if (d[i] <= 0.0) {
            *info = i + 1;
            return;
        }
        double inv_d = 1.0 / d[i];
        __real__(e[i]) *= inv_d;
        __imag__(e[i]) *= inv_d;
        double e_re = __real__(e[i]), e_im = __imag__(e[i]);
        d[i+1] -= (e_re*e_re + e_im*e_im) * d[i];
    }
    if (d[n_val-1] <= 0.0) {
        *info = n_val;
    }
}

FBR_EXPORT void zpttrf(int *n, double *d, double _Complex *e, int *info) {
    zpttrf_(n, d, e, info);
}
""",

'zpttrs.c': r"""#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* ZPTTRS - Solve double complex Hermitian positive definite tridiagonal system. */
LAPACK_KERNEL FBR_EXPORT void zpttrs_(const char *uplo, const int *n, const int *nrhs,
    const double *d, const double _Complex *e, double _Complex *B, const int *ldb, int *info) {
    int n_val = *n, nrhs_val = *nrhs, ldb_val = *ldb;
    *info = 0;
    if (n_val <= 0 || nrhs_val <= 0) return;

    for (int j = 0; j < nrhs_val; j++) {
        for (int i = 1; i < n_val; i++) {
            double e_re = __real__(e[i-1]), e_im = __imag__(e[i-1]);
            double b_re = __real__(B[i-1 + j*ldb_val]), b_im = __imag__(B[i-1 + j*ldb_val]);
            __real__(B[i + j*ldb_val]) -= e_re*b_re - e_im*b_im;
            __imag__(B[i + j*ldb_val]) -= e_re*b_im + e_im*b_re;
        }
        for (int i = 0; i < n_val; i++) {
            if (d[i] != 0.0) {
                double inv_d = 1.0 / d[i];
                __real__(B[i + j*ldb_val]) *= inv_d;
                __imag__(B[i + j*ldb_val]) *= inv_d;
            }
        }
        for (int i = n_val - 2; i >= 0; i--) {
            double ce_re =  __real__(e[i]), ce_im = -__imag__(e[i]);
            double b_re = __real__(B[i+1 + j*ldb_val]), b_im = __imag__(B[i+1 + j*ldb_val]);
            __real__(B[i + j*ldb_val]) -= ce_re*b_re - ce_im*b_im;
            __imag__(B[i + j*ldb_val]) -= ce_re*b_im + ce_im*b_re;
        }
    }
}

FBR_EXPORT void zpttrs(const char *uplo, const int *n, const int *nrhs,
    const double *d, const double _Complex *e, double _Complex *B, const int *ldb, int *info) {
    zpttrs_(uplo, n, nrhs, d, e, B, ldb, info);
}
""",

'dgelq2.c': r"""#include <blas_reference.h>

/* DGELQ2 - Unblocked LQ factorization (double precision). */
LAPACK_KERNEL FBR_EXPORT void dgelq2_(int *m, int *n, double *A, int *lda, double *tau,
    double *work, int *info) {
    int m_val = *m, n_val = *n, lda_val = *lda;
    int minmn = (m_val < n_val) ? m_val : n_val;
    *info = 0;
    if (m_val <= 0 || n_val <= 0) return;

    for (int k = 0; k < minmn; k++) {
        double alpha = A[k + k*lda_val];
        double norm = 0.0;
        for (int j = k + 1; j < n_val; j++) {
            norm += A[k + j*lda_val] * A[k + j*lda_val];
        }
        norm = sqrt(norm);

        if (norm == 0.0 && alpha >= 0.0) {
            tau[k] = 0.0;
            continue;
        }

        double sigma = (alpha < 0.0) ? sqrt(alpha*alpha + norm*norm)
                                     : -sqrt(alpha*alpha + norm*norm);
        tau[k] = (sigma - alpha) / sigma;
        double inv = 1.0 / (alpha - sigma);
        for (int j = k + 1; j < n_val; j++) A[k + j*lda_val] *= inv;
        A[k + k*lda_val] = sigma;

        for (int i = k + 1; i < m_val; i++) {
            double beta = A[i + k*lda_val];
            for (int j = k + 1; j < n_val; j++) beta += A[i + j*lda_val] * A[k + j*lda_val];
            beta *= tau[k];
            A[i + k*lda_val] -= beta;
            for (int j = k + 1; j < n_val; j++) A[i + j*lda_val] -= beta * A[k + j*lda_val];
        }
    }
    (void)work;
}

FBR_EXPORT void dgelq2(int *m, int *n, double *A, int *lda, double *tau, double *work, int *info) {
    dgelq2_(m, n, A, lda, tau, work, info);
}
""",

'dgeql2.c': r"""#include <blas_reference.h>

/* DGEQL2 - Unblocked QL factorization (double precision). */
LAPACK_KERNEL FBR_EXPORT void dgeql2_(int *m, int *n, double *A, int *lda, double *tau,
    double *work, int *info) {
    int m_val = *m, n_val = *n, lda_val = *lda;
    int minmn = (m_val < n_val) ? m_val : n_val;
    *info = 0;
    if (m_val <= 0 || n_val <= 0) return;

    for (int k = minmn - 1; k >= 0; k--) {
        int row = m_val - minmn + k;
        int col = n_val - minmn + k;
        double alpha = A[row + col*lda_val];
        double norm = 0.0;
        for (int i = 0; i < row; i++) norm += A[i + col*lda_val] * A[i + col*lda_val];
        norm = sqrt(norm);

        if (norm == 0.0 && alpha >= 0.0) { tau[k] = 0.0; continue; }

        double sigma = (alpha < 0.0) ? sqrt(alpha*alpha + norm*norm)
                                     : -sqrt(alpha*alpha + norm*norm);
        tau[k] = (sigma - alpha) / sigma;
        double inv = 1.0 / (alpha - sigma);
        for (int i = 0; i < row; i++) A[i + col*lda_val] *= inv;
        A[row + col*lda_val] = sigma;

        for (int j = 0; j < col; j++) {
            double beta = A[row + j*lda_val];
            for (int i = 0; i < row; i++) beta += A[i + col*lda_val] * A[i + j*lda_val];
            beta *= tau[k];
            A[row + j*lda_val] -= beta;
            for (int i = 0; i < row; i++) A[i + j*lda_val] -= beta * A[i + col*lda_val];
        }
    }
    (void)work;
}

FBR_EXPORT void dgeql2(int *m, int *n, double *A, int *lda, double *tau, double *work, int *info) {
    dgeql2_(m, n, A, lda, tau, work, info);
}
""",

'dgerq2.c': r"""#include <blas_reference.h>

/* DGERQ2 - Unblocked RQ factorization (double precision). */
LAPACK_KERNEL FBR_EXPORT void dgerq2_(int *m, int *n, double *A, int *lda, double *tau,
    double *work, int *info) {
    int m_val = *m, n_val = *n, lda_val = *lda;
    int minmn = (m_val < n_val) ? m_val : n_val;
    *info = 0;
    if (m_val <= 0 || n_val <= 0) return;

    for (int k = minmn - 1; k >= 0; k--) {
        int row = m_val - minmn + k;
        int col = n_val - minmn + k;
        double alpha = A[row + col*lda_val];
        double norm = 0.0;
        for (int j = 0; j < col; j++) norm += A[row + j*lda_val] * A[row + j*lda_val];
        norm = sqrt(norm);

        if (norm == 0.0 && alpha >= 0.0) { tau[k] = 0.0; continue; }

        double sigma = (alpha < 0.0) ? sqrt(alpha*alpha + norm*norm)
                                     : -sqrt(alpha*alpha + norm*norm);
        tau[k] = (sigma - alpha) / sigma;
        double inv = 1.0 / (alpha - sigma);
        for (int j = 0; j < col; j++) A[row + j*lda_val] *= inv;
        A[row + col*lda_val] = sigma;

        for (int i = 0; i < row; i++) {
            double beta = A[i + col*lda_val];
            for (int j = 0; j < col; j++) beta += A[i + j*lda_val] * A[row + j*lda_val];
            beta *= tau[k];
            A[i + col*lda_val] -= beta;
            for (int j = 0; j < col; j++) A[i + j*lda_val] -= beta * A[row + j*lda_val];
        }
    }
    (void)work;
}

FBR_EXPORT void dgerq2(int *m, int *n, double *A, int *lda, double *tau, double *work, int *info) {
    dgerq2_(m, n, A, lda, tau, work, info);
}
""",

'sgelq2.c': r"""#include <blas_reference.h>

/* SGELQ2 - Unblocked LQ factorization (single precision). */
LAPACK_KERNEL FBR_EXPORT void sgelq2_(int *m, int *n, float *A, int *lda, float *tau,
    float *work, int *info) {
    int m_val = *m, n_val = *n, lda_val = *lda;
    int minmn = (m_val < n_val) ? m_val : n_val;
    *info = 0;
    if (m_val <= 0 || n_val <= 0) return;

    for (int k = 0; k < minmn; k++) {
        float alpha = A[k + k*lda_val];
        float norm = 0.0f;
        for (int j = k + 1; j < n_val; j++) norm += A[k + j*lda_val] * A[k + j*lda_val];
        norm = sqrtf(norm);

        if (norm == 0.0f && alpha >= 0.0f) { tau[k] = 0.0f; continue; }

        float sigma = (alpha < 0.0f) ? sqrtf(alpha*alpha + norm*norm)
                                     : -sqrtf(alpha*alpha + norm*norm);
        tau[k] = (sigma - alpha) / sigma;
        float inv = 1.0f / (alpha - sigma);
        for (int j = k + 1; j < n_val; j++) A[k + j*lda_val] *= inv;
        A[k + k*lda_val] = sigma;

        for (int i = k + 1; i < m_val; i++) {
            float beta = A[i + k*lda_val];
            for (int j = k + 1; j < n_val; j++) beta += A[i + j*lda_val] * A[k + j*lda_val];
            beta *= tau[k];
            A[i + k*lda_val] -= beta;
            for (int j = k + 1; j < n_val; j++) A[i + j*lda_val] -= beta * A[k + j*lda_val];
        }
    }
    (void)work;
}

FBR_EXPORT void sgelq2(int *m, int *n, float *A, int *lda, float *tau, float *work, int *info) {
    sgelq2_(m, n, A, lda, tau, work, info);
}
""",

'sgeql2.c': r"""#include <blas_reference.h>

/* SGEQL2 - Unblocked QL factorization (single precision). */
LAPACK_KERNEL FBR_EXPORT void sgeql2_(int *m, int *n, float *A, int *lda, float *tau,
    float *work, int *info) {
    int m_val = *m, n_val = *n, lda_val = *lda;
    int minmn = (m_val < n_val) ? m_val : n_val;
    *info = 0;
    if (m_val <= 0 || n_val <= 0) return;

    for (int k = minmn - 1; k >= 0; k--) {
        int row = m_val - minmn + k;
        int col = n_val - minmn + k;
        float alpha = A[row + col*lda_val];
        float norm = 0.0f;
        for (int i = 0; i < row; i++) norm += A[i + col*lda_val] * A[i + col*lda_val];
        norm = sqrtf(norm);

        if (norm == 0.0f && alpha >= 0.0f) { tau[k] = 0.0f; continue; }

        float sigma = (alpha < 0.0f) ? sqrtf(alpha*alpha + norm*norm)
                                     : -sqrtf(alpha*alpha + norm*norm);
        tau[k] = (sigma - alpha) / sigma;
        float inv = 1.0f / (alpha - sigma);
        for (int i = 0; i < row; i++) A[i + col*lda_val] *= inv;
        A[row + col*lda_val] = sigma;

        for (int j = 0; j < col; j++) {
            float beta = A[row + j*lda_val];
            for (int i = 0; i < row; i++) beta += A[i + col*lda_val] * A[i + j*lda_val];
            beta *= tau[k];
            A[row + j*lda_val] -= beta;
            for (int i = 0; i < row; i++) A[i + j*lda_val] -= beta * A[i + col*lda_val];
        }
    }
    (void)work;
}

FBR_EXPORT void sgeql2(int *m, int *n, float *A, int *lda, float *tau, float *work, int *info) {
    sgeql2_(m, n, A, lda, tau, work, info);
}
""",

'sgerq2.c': r"""#include <blas_reference.h>

/* SGERQ2 - Unblocked RQ factorization (single precision). */
LAPACK_KERNEL FBR_EXPORT void sgerq2_(int *m, int *n, float *A, int *lda, float *tau,
    float *work, int *info) {
    int m_val = *m, n_val = *n, lda_val = *lda;
    int minmn = (m_val < n_val) ? m_val : n_val;
    *info = 0;
    if (m_val <= 0 || n_val <= 0) return;

    for (int k = minmn - 1; k >= 0; k--) {
        int row = m_val - minmn + k;
        int col = n_val - minmn + k;
        float alpha = A[row + col*lda_val];
        float norm = 0.0f;
        for (int j = 0; j < col; j++) norm += A[row + j*lda_val] * A[row + j*lda_val];
        norm = sqrtf(norm);

        if (norm == 0.0f && alpha >= 0.0f) { tau[k] = 0.0f; continue; }

        float sigma = (alpha < 0.0f) ? sqrtf(alpha*alpha + norm*norm)
                                     : -sqrtf(alpha*alpha + norm*norm);
        tau[k] = (sigma - alpha) / sigma;
        float inv = 1.0f / (alpha - sigma);
        for (int j = 0; j < col; j++) A[row + j*lda_val] *= inv;
        A[row + col*lda_val] = sigma;

        for (int i = 0; i < row; i++) {
            float beta = A[i + col*lda_val];
            for (int j = 0; j < col; j++) beta += A[i + j*lda_val] * A[row + j*lda_val];
            beta *= tau[k];
            A[i + col*lda_val] -= beta;
            for (int j = 0; j < col; j++) A[i + j*lda_val] -= beta * A[row + j*lda_val];
        }
    }
    (void)work;
}

FBR_EXPORT void sgerq2(int *m, int *n, float *A, int *lda, float *tau, float *work, int *info) {
    sgerq2_(m, n, A, lda, tau, work, info);
}
""",
}

for fname, content in files.items():
    fpath = os.path.join(base, fname)
    with open(fpath, 'w', encoding='utf-8') as f:
        f.write(content.lstrip('\n'))
    print(f"Wrote {fname}")

print("All 12 files written successfully")
