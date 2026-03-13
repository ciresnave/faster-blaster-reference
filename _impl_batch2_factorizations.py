"""
Batch 2: Implement LQ/QL/RQ/bidiagonal/Hessenberg factorization stubs
for complex types (c/z variants that mirror existing s/d implementations)
"""
import os

BASE = r'c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src\lapack\computational'

# ============================================================
# CGELQ2 - Complex single precision LQ factorization (unblocked)
# ============================================================
CGELQ2 = r"""#include <blas_reference.h>
#include <complex.h>
#include <math.h>

/* CGELQ2 - Unblocked LQ factorization (complex single precision). */
LAPACK_KERNEL FBR_EXPORT void cgelq2_(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *info) {
    if (!m || !n || !lda || !info) return;
    int m_val = *m, n_val = *n, lda_val = *lda;
    *info = 0;
    if (m_val <= 0 || n_val <= 0) return;
    int minmn = (m_val < n_val) ? m_val : n_val;

    for (int k = 0; k < minmn; k++) {
        /* Compute norm of row k from column k+1 onward */
        float norm2 = 0.0f;
        for (int j = k + 1; j < n_val; j++) {
            float re = crealf(A[k + j*lda_val]);
            float im = cimagf(A[k + j*lda_val]);
            norm2 += re*re + im*im;
        }
        float alpha_re = crealf(A[k + k*lda_val]);
        float alpha_im = cimagf(A[k + k*lda_val]);
        float alpha_abs = sqrtf(alpha_re*alpha_re + alpha_im*alpha_im);

        if (norm2 == 0.0f && alpha_im == 0.0f && alpha_re >= 0.0f) {
            tau[k] = 0.0f;
            continue;
        }

        /* Compute beta = -sign(alpha) * ||row|| */
        float norm = sqrtf(alpha_re*alpha_re + alpha_im*alpha_im + norm2);
        float _Complex alpha = A[k + k*lda_val];
        float _Complex sign_alpha = (alpha_abs > 0.0f) ? (alpha / alpha_abs) : 1.0f;
        float _Complex beta = -sign_alpha * norm;

        tau[k] = conjf(beta - alpha) / beta;  /* = (beta - alpha)* / beta taken as real computation */
        /* Re-derive: tau = (beta - conj(alpha)) / beta would be Hermitian case.
           For LQ: we use real tau (imaginary part 0 for the row reflector) */
        /* Standard: tau = (beta - alpha)/beta, but for complex LQ from left,
           apply H = I - tau * v * v^H where v has 1 in pos k, rest is row */
        float _Complex inv = 1.0f / (alpha - beta);
        for (int j = k + 1; j < n_val; j++)
            A[k + j*lda_val] *= inv;
        A[k + k*lda_val] = beta;
        tau[k] = conjf(beta - alpha) / conjf(beta);

        /* Apply H = I - tau * v * v^H to rows k+1..m (from right on submatrix) */
        for (int i = k + 1; i < m_val; i++) {
            float _Complex dot = A[i + k*lda_val];  /* entry in col k */
            for (int j = k + 1; j < n_val; j++)
                dot += A[i + j*lda_val] * conjf(A[k + j*lda_val]);
            float _Complex t = tau[k] * dot;
            A[i + k*lda_val] -= t;
            for (int j = k + 1; j < n_val; j++)
                A[i + j*lda_val] -= t * A[k + j*lda_val];
        }
    }
    (void)work;
}

FBR_EXPORT void cgelq2(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *info) {
    cgelq2_(m, n, A, lda, tau, work, info);
}
"""

# ============================================================
# ZGELQ2 - Complex double precision LQ factorization (unblocked)
# ============================================================
ZGELQ2 = r"""#include <blas_reference.h>
#include <complex.h>
#include <math.h>

/* ZGELQ2 - Unblocked LQ factorization (complex double precision). */
LAPACK_KERNEL FBR_EXPORT void zgelq2_(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *info) {
    if (!m || !n || !lda || !info) return;
    int m_val = *m, n_val = *n, lda_val = *lda;
    *info = 0;
    if (m_val <= 0 || n_val <= 0) return;
    int minmn = (m_val < n_val) ? m_val : n_val;

    for (int k = 0; k < minmn; k++) {
        double norm2 = 0.0;
        for (int j = k + 1; j < n_val; j++) {
            double re = creal(A[k + j*lda_val]);
            double im = cimag(A[k + j*lda_val]);
            norm2 += re*re + im*im;
        }
        double alpha_re = creal(A[k + k*lda_val]);
        double alpha_im = cimag(A[k + k*lda_val]);
        double alpha_abs = sqrt(alpha_re*alpha_re + alpha_im*alpha_im);

        if (norm2 == 0.0 && alpha_im == 0.0 && alpha_re >= 0.0) {
            tau[k] = 0.0;
            continue;
        }

        double norm = sqrt(alpha_re*alpha_re + alpha_im*alpha_im + norm2);
        double _Complex alpha = A[k + k*lda_val];
        double _Complex sign_alpha = (alpha_abs > 0.0) ? (alpha / alpha_abs) : 1.0;
        double _Complex beta = -sign_alpha * norm;

        double _Complex inv = 1.0 / (alpha - beta);
        for (int j = k + 1; j < n_val; j++)
            A[k + j*lda_val] *= inv;
        A[k + k*lda_val] = beta;
        tau[k] = conj(beta - alpha) / conj(beta);

        for (int i = k + 1; i < m_val; i++) {
            double _Complex dot = A[i + k*lda_val];
            for (int j = k + 1; j < n_val; j++)
                dot += A[i + j*lda_val] * conj(A[k + j*lda_val]);
            double _Complex t = tau[k] * dot;
            A[i + k*lda_val] -= t;
            for (int j = k + 1; j < n_val; j++)
                A[i + j*lda_val] -= t * A[k + j*lda_val];
        }
    }
    (void)work;
}

FBR_EXPORT void zgelq2(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *info) {
    zgelq2_(m, n, A, lda, tau, work, info);
}
"""

# ============================================================
# CGELQF - Complex single precision LQ factorization (blocked)
# ============================================================
CGELQF = r"""#include <blas_reference.h>
#include <complex.h>

/* CGELQF - Blocked LQ factorization (complex single precision).
   Calls cgelq2_ for the actual computation. */
extern void cgelq2_(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *info);

LAPACK_KERNEL FBR_EXPORT void cgelqf_(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    if (!m || !n || !lda || !info) return;
    *info = 0;
    if (*m <= 0 || *n <= 0) return;
    /* For reference implementation, use unblocked algorithm */
    cgelq2_(m, n, A, lda, tau, work, info);
    (void)lwork;
}

FBR_EXPORT void cgelqf(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    cgelqf_(m, n, A, lda, tau, work, lwork, info);
}
"""

# ============================================================
# ZGELQF - Complex double precision LQ factorization (blocked)
# ============================================================
ZGELQF = r"""#include <blas_reference.h>
#include <complex.h>

/* ZGELQF - Blocked LQ factorization (complex double precision).
   Calls zgelq2_ for the actual computation. */
extern void zgelq2_(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *info);

LAPACK_KERNEL FBR_EXPORT void zgelqf_(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    if (!m || !n || !lda || !info) return;
    *info = 0;
    if (*m <= 0 || *n <= 0) return;
    zgelq2_(m, n, A, lda, tau, work, info);
    (void)lwork;
}

FBR_EXPORT void zgelqf(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    zgelqf_(m, n, A, lda, tau, work, lwork, info);
}
"""

# ============================================================
# CGEQL2 / ZGEQL2 - QL factorization (unblocked)
# ============================================================
CGEQL2 = r"""#include <blas_reference.h>
#include <complex.h>
#include <math.h>

/* CGEQL2 - Unblocked QL factorization (complex single precision).
   Computes A = Q * L where Q is unitary and L is lower triangular.
   Householder reflectors are applied from the bottom-right. */
LAPACK_KERNEL FBR_EXPORT void cgeql2_(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *info) {
    if (!m || !n || !lda || !info) return;
    int m_val = *m, n_val = *n, lda_val = *lda;
    *info = 0;
    if (m_val <= 0 || n_val <= 0) return;
    int minmn = (m_val < n_val) ? m_val : n_val;

    for (int k = minmn - 1; k >= 0; k--) {
        int i_k = m_val - minmn + k; /* row index */
        int j_k = n_val - minmn + k; /* col index */
        /* Compute Householder reflector for column j_k, rows 0..i_k */
        float norm2 = 0.0f;
        for (int i = 0; i < i_k; i++) {
            float re = crealf(A[i + j_k*lda_val]);
            float im = cimagf(A[i + j_k*lda_val]);
            norm2 += re*re + im*im;
        }
        float _Complex alpha = A[i_k + j_k*lda_val];
        float alpha_abs = cabsf(alpha);

        if (norm2 == 0.0f && cimagf(alpha) == 0.0f && crealf(alpha) >= 0.0f) {
            tau[k] = 0.0f;
            continue;
        }

        float norm = sqrtf(alpha_abs*alpha_abs + norm2);
        float _Complex sign_alpha = (alpha_abs > 0.0f) ? (alpha / alpha_abs) : 1.0f;
        float _Complex beta = -sign_alpha * norm;

        float _Complex inv = 1.0f / (alpha - beta);
        for (int i = 0; i < i_k; i++)
            A[i + j_k*lda_val] *= inv;
        A[i_k + j_k*lda_val] = beta;
        tau[k] = conjf(beta - alpha) / conjf(beta);

        /* Apply H = I - tau * v * v^H to columns left of j_k */
        for (int j = 0; j < j_k; j++) {
            float _Complex dot = A[i_k + j*lda_val];
            for (int i = 0; i < i_k; i++)
                dot += conjf(A[i + j_k*lda_val]) * A[i + j*lda_val];
            float _Complex t = tau[k] * dot;
            A[i_k + j*lda_val] -= t;
            for (int i = 0; i < i_k; i++)
                A[i + j*lda_val] -= t * conjf(A[i + j_k*lda_val]);
        }
    }
    (void)work;
}

FBR_EXPORT void cgeql2(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *info) {
    cgeql2_(m, n, A, lda, tau, work, info);
}
"""

ZGEQL2 = r"""#include <blas_reference.h>
#include <complex.h>
#include <math.h>

/* ZGEQL2 - Unblocked QL factorization (complex double precision). */
LAPACK_KERNEL FBR_EXPORT void zgeql2_(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *info) {
    if (!m || !n || !lda || !info) return;
    int m_val = *m, n_val = *n, lda_val = *lda;
    *info = 0;
    if (m_val <= 0 || n_val <= 0) return;
    int minmn = (m_val < n_val) ? m_val : n_val;

    for (int k = minmn - 1; k >= 0; k--) {
        int i_k = m_val - minmn + k;
        int j_k = n_val - minmn + k;
        double norm2 = 0.0;
        for (int i = 0; i < i_k; i++) {
            double re = creal(A[i + j_k*lda_val]);
            double im = cimag(A[i + j_k*lda_val]);
            norm2 += re*re + im*im;
        }
        double _Complex alpha = A[i_k + j_k*lda_val];
        double alpha_abs = cabs(alpha);

        if (norm2 == 0.0 && cimag(alpha) == 0.0 && creal(alpha) >= 0.0) {
            tau[k] = 0.0;
            continue;
        }

        double norm = sqrt(alpha_abs*alpha_abs + norm2);
        double _Complex sign_alpha = (alpha_abs > 0.0) ? (alpha / alpha_abs) : 1.0;
        double _Complex beta = -sign_alpha * norm;

        double _Complex inv = 1.0 / (alpha - beta);
        for (int i = 0; i < i_k; i++)
            A[i + j_k*lda_val] *= inv;
        A[i_k + j_k*lda_val] = beta;
        tau[k] = conj(beta - alpha) / conj(beta);

        for (int j = 0; j < j_k; j++) {
            double _Complex dot = A[i_k + j*lda_val];
            for (int i = 0; i < i_k; i++)
                dot += conj(A[i + j_k*lda_val]) * A[i + j*lda_val];
            double _Complex t = tau[k] * dot;
            A[i_k + j*lda_val] -= t;
            for (int i = 0; i < i_k; i++)
                A[i + j*lda_val] -= t * conj(A[i + j_k*lda_val]);
        }
    }
    (void)work;
}

FBR_EXPORT void zgeql2(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *info) {
    zgeql2_(m, n, A, lda, tau, work, info);
}
"""

# ============================================================
# CGEQLF / ZGEQLF - QL factorization (blocked)
# ============================================================
CGEQLF = r"""#include <blas_reference.h>
#include <complex.h>

extern void cgeql2_(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *info);

LAPACK_KERNEL FBR_EXPORT void cgeqlf_(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    if (!m || !n || !lda || !info) return;
    *info = 0;
    if (*m <= 0 || *n <= 0) return;
    cgeql2_(m, n, A, lda, tau, work, info);
    (void)lwork;
}

FBR_EXPORT void cgeqlf(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    cgeqlf_(m, n, A, lda, tau, work, lwork, info);
}
"""

ZGEQLF = r"""#include <blas_reference.h>
#include <complex.h>

extern void zgeql2_(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *info);

LAPACK_KERNEL FBR_EXPORT void zgeqlf_(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    if (!m || !n || !lda || !info) return;
    *info = 0;
    if (*m <= 0 || *n <= 0) return;
    zgeql2_(m, n, A, lda, tau, work, info);
    (void)lwork;
}

FBR_EXPORT void zgeqlf(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    zgeqlf_(m, n, A, lda, tau, work, lwork, info);
}
"""

# ============================================================
# CGERQ2 / ZGERQ2 - RQ factorization (unblocked)
# ============================================================
CGERQ2 = r"""#include <blas_reference.h>
#include <complex.h>
#include <math.h>

/* CGERQ2 - Unblocked RQ factorization (complex single precision).
   Computes A = R * Q where R is upper triangular and Q is unitary.
   Householder reflectors applied from the right to rows of A. */
LAPACK_KERNEL FBR_EXPORT void cgerq2_(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *info) {
    if (!m || !n || !lda || !info) return;
    int m_val = *m, n_val = *n, lda_val = *lda;
    *info = 0;
    if (m_val <= 0 || n_val <= 0) return;
    int minmn = (m_val < n_val) ? m_val : n_val;

    for (int k = minmn - 1; k >= 0; k--) {
        int i_k = m_val - minmn + k;
        int j_k = n_val - minmn + k;
        /* Householder vector for row i_k, cols 0..j_k-1 */
        float norm2 = 0.0f;
        for (int j = 0; j < j_k; j++) {
            float re = crealf(A[i_k + j*lda_val]);
            float im = cimagf(A[i_k + j*lda_val]);
            norm2 += re*re + im*im;
        }
        float _Complex alpha = A[i_k + j_k*lda_val];
        float alpha_abs = cabsf(alpha);

        if (norm2 == 0.0f && cimagf(alpha) == 0.0f && crealf(alpha) >= 0.0f) {
            tau[k] = 0.0f;
            continue;
        }

        float norm = sqrtf(alpha_abs*alpha_abs + norm2);
        float _Complex sign_alpha = (alpha_abs > 0.0f) ? (alpha / alpha_abs) : 1.0f;
        float _Complex beta = -sign_alpha * norm;

        float _Complex inv = 1.0f / (alpha - beta);
        for (int j = 0; j < j_k; j++)
            A[i_k + j*lda_val] *= inv;
        A[i_k + j_k*lda_val] = beta;
        tau[k] = conjf(beta - alpha) / conjf(beta);

        /* Apply H = I - tau * v^H * v from right to rows 0..i_k-1 */
        for (int i = 0; i < i_k; i++) {
            float _Complex dot = A[i + j_k*lda_val];
            for (int j = 0; j < j_k; j++)
                dot += A[i + j*lda_val] * conjf(A[i_k + j*lda_val]);
            float _Complex t = tau[k] * dot;
            A[i + j_k*lda_val] -= t;
            for (int j = 0; j < j_k; j++)
                A[i + j*lda_val] -= t * conjf(A[i_k + j*lda_val]);
        }
    }
    (void)work;
}

FBR_EXPORT void cgerq2(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *info) {
    cgerq2_(m, n, A, lda, tau, work, info);
}
"""

ZGERQ2 = r"""#include <blas_reference.h>
#include <complex.h>
#include <math.h>

/* ZGERQ2 - Unblocked RQ factorization (complex double precision). */
LAPACK_KERNEL FBR_EXPORT void zgerq2_(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *info) {
    if (!m || !n || !lda || !info) return;
    int m_val = *m, n_val = *n, lda_val = *lda;
    *info = 0;
    if (m_val <= 0 || n_val <= 0) return;
    int minmn = (m_val < n_val) ? m_val : n_val;

    for (int k = minmn - 1; k >= 0; k--) {
        int i_k = m_val - minmn + k;
        int j_k = n_val - minmn + k;
        double norm2 = 0.0;
        for (int j = 0; j < j_k; j++) {
            double re = creal(A[i_k + j*lda_val]);
            double im = cimag(A[i_k + j*lda_val]);
            norm2 += re*re + im*im;
        }
        double _Complex alpha = A[i_k + j_k*lda_val];
        double alpha_abs = cabs(alpha);

        if (norm2 == 0.0 && cimag(alpha) == 0.0 && creal(alpha) >= 0.0) {
            tau[k] = 0.0;
            continue;
        }

        double norm = sqrt(alpha_abs*alpha_abs + norm2);
        double _Complex sign_alpha = (alpha_abs > 0.0) ? (alpha / alpha_abs) : 1.0;
        double _Complex beta = -sign_alpha * norm;

        double _Complex inv = 1.0 / (alpha - beta);
        for (int j = 0; j < j_k; j++)
            A[i_k + j*lda_val] *= inv;
        A[i_k + j_k*lda_val] = beta;
        tau[k] = conj(beta - alpha) / conj(beta);

        for (int i = 0; i < i_k; i++) {
            double _Complex dot = A[i + j_k*lda_val];
            for (int j = 0; j < j_k; j++)
                dot += A[i + j*lda_val] * conj(A[i_k + j*lda_val]);
            double _Complex t = tau[k] * dot;
            A[i + j_k*lda_val] -= t;
            for (int j = 0; j < j_k; j++)
                A[i + j*lda_val] -= t * conj(A[i_k + j*lda_val]);
        }
    }
    (void)work;
}

FBR_EXPORT void zgerq2(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *info) {
    zgerq2_(m, n, A, lda, tau, work, info);
}
"""

# ============================================================
# CGERQF / ZGERQF stubs are already _ref.c files; these are the non-ref versions
# Actually looking at the stub list, cgerqf.c and zgerqf.c are stubs
# ============================================================
CGERQF = r"""#include <blas_reference.h>
#include <complex.h>

extern void cgerq2_(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *info);

/* CGERQF - RQ factorization (complex single precision, blocked wrapper). */
LAPACK_KERNEL FBR_EXPORT void cgerqf_(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    if (!m || !n || !lda || !info) return;
    *info = 0;
    if (*m <= 0 || *n <= 0) return;
    cgerq2_(m, n, A, lda, tau, work, info);
    (void)lwork;
}

FBR_EXPORT void cgerqf(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    cgerqf_(m, n, A, lda, tau, work, lwork, info);
}
"""

ZGERQF = r"""#include <blas_reference.h>
#include <complex.h>

extern void zgerq2_(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *info);

/* ZGERQF - RQ factorization (complex double precision, blocked wrapper). */
LAPACK_KERNEL FBR_EXPORT void zgerqf_(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    if (!m || !n || !lda || !info) return;
    *info = 0;
    if (*m <= 0 || *n <= 0) return;
    zgerq2_(m, n, A, lda, tau, work, info);
    (void)lwork;
}

FBR_EXPORT void zgerqf(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    zgerqf_(m, n, A, lda, tau, work, lwork, info);
}
"""

# ============================================================
# CGEQP3 / ZGEQP3 - QR with column pivoting (complex)
# ============================================================
CGEQP3 = r"""#include <blas_reference.h>
#include <complex.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* CGEQP3 - QR factorization with column pivoting (complex single precision).
   Computes A * P = Q * R  using Householder reflectors.
   Uses modified Gram-Schmidt with partial pivoting (Businger-Golub algorithm). */
LAPACK_KERNEL FBR_EXPORT void cgeqp3_(int *m, int *n, float _Complex *A, int *lda,
    int *jpvt, float _Complex *tau, float _Complex *work, int *lwork, float *rwork, int *info) {
    if (!m || !n || !lda || !info) return;
    int m_val = *m, n_val = *n, lda_val = *lda;
    *info = 0;
    if (m_val <= 0 || n_val <= 0) return;
    int minmn = (m_val < n_val) ? m_val : n_val;

    /* Initialize jpvt: columns with jpvt[j]!=0 are fixed, rest get pivoted */
    float *col_norms = (float*)malloc(n_val * sizeof(float));
    if (!col_norms) { *info = -1; return; }

    /* Compute initial column norms */
    for (int j = 0; j < n_val; j++) {
        float nrm = 0.0f;
        for (int i = 0; i < m_val; i++) {
            float re = crealf(A[i + j*lda_val]);
            float im = cimagf(A[i + j*lda_val]);
            nrm += re*re + im*im;
        }
        col_norms[j] = sqrtf(nrm);
        if (jpvt[j] == 0) jpvt[j] = j + 1;  /* 1-based */
    }

    for (int k = 0; k < minmn; k++) {
        /* Find pivot: column with largest norm from k..n-1 */
        int pvt = k;
        for (int j = k + 1; j < n_val; j++)
            if (col_norms[j] > col_norms[pvt]) pvt = j;

        /* Swap columns k and pvt */
        if (pvt != k) {
            for (int i = 0; i < m_val; i++) {
                float _Complex tmp = A[i + k*lda_val];
                A[i + k*lda_val] = A[i + pvt*lda_val];
                A[i + pvt*lda_val] = tmp;
            }
            float tmpn = col_norms[k]; col_norms[k] = col_norms[pvt]; col_norms[pvt] = tmpn;
            int tmpi = jpvt[k]; jpvt[k] = jpvt[pvt]; jpvt[pvt] = tmpi;
        }

        /* Compute Householder reflector for column k, rows k..m-1 */
        float norm2 = 0.0f;
        for (int i = k + 1; i < m_val; i++) {
            float re = crealf(A[i + k*lda_val]);
            float im = cimagf(A[i + k*lda_val]);
            norm2 += re*re + im*im;
        }
        float _Complex alpha = A[k + k*lda_val];
        float alpha_abs = cabsf(alpha);

        if (norm2 == 0.0f && cimagf(alpha) == 0.0f && crealf(alpha) >= 0.0f) {
            tau[k] = 0.0f;
        } else {
            float norm = sqrtf(alpha_abs*alpha_abs + norm2);
            float _Complex sign_alpha = (alpha_abs > 0.0f) ? (alpha / alpha_abs) : 1.0f;
            float _Complex beta = -sign_alpha * norm;
            float _Complex inv = 1.0f / (alpha - beta);
            for (int i = k + 1; i < m_val; i++)
                A[i + k*lda_val] *= inv;
            A[k + k*lda_val] = beta;
            tau[k] = conjf(beta - alpha) / conjf(beta);

            /* Apply to right */
            for (int j = k + 1; j < n_val; j++) {
                float _Complex dot = conjf(A[k + j*lda_val]);
                for (int i = k + 1; i < m_val; i++)
                    dot += conjf(A[i + k*lda_val]) * A[i + j*lda_val];
                float _Complex t = conjf(tau[k]) * dot;
                A[k + j*lda_val] -= t;
                for (int i = k + 1; i < m_val; i++)
                    A[i + j*lda_val] -= A[i + k*lda_val] * t;
            }
        }

        /* Update column norms */
        for (int j = k + 1; j < n_val; j++) {
            float nrm = 0.0f;
            for (int i = k + 1; i < m_val; i++) {
                float re = crealf(A[i + j*lda_val]);
                float im = cimagf(A[i + j*lda_val]);
                nrm += re*re + im*im;
            }
            col_norms[j] = sqrtf(nrm);
        }
    }

    free(col_norms);
    (void)work; (void)lwork; (void)rwork;
}

FBR_EXPORT void cgeqp3(int *m, int *n, float _Complex *A, int *lda,
    int *jpvt, float _Complex *tau, float _Complex *work, int *lwork, float *rwork, int *info) {
    cgeqp3_(m, n, A, lda, jpvt, tau, work, lwork, rwork, info);
}
"""

ZGEQP3 = r"""#include <blas_reference.h>
#include <complex.h>
#include <math.h>
#include <stdlib.h>

/* ZGEQP3 - QR factorization with column pivoting (complex double precision). */
LAPACK_KERNEL FBR_EXPORT void zgeqp3_(int *m, int *n, double _Complex *A, int *lda,
    int *jpvt, double _Complex *tau, double _Complex *work, int *lwork, double *rwork, int *info) {
    if (!m || !n || !lda || !info) return;
    int m_val = *m, n_val = *n, lda_val = *lda;
    *info = 0;
    if (m_val <= 0 || n_val <= 0) return;
    int minmn = (m_val < n_val) ? m_val : n_val;

    double *col_norms = (double*)malloc(n_val * sizeof(double));
    if (!col_norms) { *info = -1; return; }

    for (int j = 0; j < n_val; j++) {
        double nrm = 0.0;
        for (int i = 0; i < m_val; i++) {
            double re = creal(A[i + j*lda_val]);
            double im = cimag(A[i + j*lda_val]);
            nrm += re*re + im*im;
        }
        col_norms[j] = sqrt(nrm);
        if (jpvt[j] == 0) jpvt[j] = j + 1;
    }

    for (int k = 0; k < minmn; k++) {
        int pvt = k;
        for (int j = k + 1; j < n_val; j++)
            if (col_norms[j] > col_norms[pvt]) pvt = j;

        if (pvt != k) {
            for (int i = 0; i < m_val; i++) {
                double _Complex tmp = A[i + k*lda_val];
                A[i + k*lda_val] = A[i + pvt*lda_val];
                A[i + pvt*lda_val] = tmp;
            }
            double tmpn = col_norms[k]; col_norms[k] = col_norms[pvt]; col_norms[pvt] = tmpn;
            int tmpi = jpvt[k]; jpvt[k] = jpvt[pvt]; jpvt[pvt] = tmpi;
        }

        double norm2 = 0.0;
        for (int i = k + 1; i < m_val; i++) {
            double re = creal(A[i + k*lda_val]);
            double im = cimag(A[i + k*lda_val]);
            norm2 += re*re + im*im;
        }
        double _Complex alpha = A[k + k*lda_val];
        double alpha_abs = cabs(alpha);

        if (norm2 == 0.0 && cimag(alpha) == 0.0 && creal(alpha) >= 0.0) {
            tau[k] = 0.0;
        } else {
            double norm = sqrt(alpha_abs*alpha_abs + norm2);
            double _Complex sign_alpha = (alpha_abs > 0.0) ? (alpha / alpha_abs) : 1.0;
            double _Complex beta = -sign_alpha * norm;
            double _Complex inv = 1.0 / (alpha - beta);
            for (int i = k + 1; i < m_val; i++)
                A[i + k*lda_val] *= inv;
            A[k + k*lda_val] = beta;
            tau[k] = conj(beta - alpha) / conj(beta);

            for (int j = k + 1; j < n_val; j++) {
                double _Complex dot = conj(A[k + j*lda_val]);
                for (int i = k + 1; i < m_val; i++)
                    dot += conj(A[i + k*lda_val]) * A[i + j*lda_val];
                double _Complex t = conj(tau[k]) * dot;
                A[k + j*lda_val] -= t;
                for (int i = k + 1; i < m_val; i++)
                    A[i + j*lda_val] -= A[i + k*lda_val] * t;
            }
        }

        for (int j = k + 1; j < n_val; j++) {
            double nrm = 0.0;
            for (int i = k + 1; i < m_val; i++) {
                double re = creal(A[i + j*lda_val]);
                double im = cimag(A[i + j*lda_val]);
                nrm += re*re + im*im;
            }
            col_norms[j] = sqrt(nrm);
        }
    }

    free(col_norms);
    (void)work; (void)lwork; (void)rwork;
}

FBR_EXPORT void zgeqp3(int *m, int *n, double _Complex *A, int *lda,
    int *jpvt, double _Complex *tau, double _Complex *work, int *lwork, double *rwork, int *info) {
    zgeqp3_(m, n, A, lda, jpvt, tau, work, lwork, rwork, info);
}
"""

# ============================================================
# CGEQPF / ZGEQPF - older QR with column pivoting
# ============================================================
CGEQPF = r"""#include <blas_reference.h>
#include <complex.h>

/* CGEQPF - QR factorization with column pivoting (complex, deprecated interface).
   Calls cgeqp3_ with rwork. */
extern void cgeqp3_(int *m, int *n, float _Complex *A, int *lda,
    int *jpvt, float _Complex *tau, float _Complex *work, int *lwork, float *rwork, int *info);

LAPACK_KERNEL FBR_EXPORT void cgeqpf_(int *m, int *n, float _Complex *A, int *lda,
    int *jpvt, float _Complex *tau, float _Complex *work, float *rwork, int *info) {
    if (!m || !n || !lda || !info) return;
    *info = 0;
    if (*m <= 0 || *n <= 0) return;
    int lwork_val = -1;
    cgeqp3_(m, n, A, lda, jpvt, tau, work, &lwork_val, rwork, info);
}

FBR_EXPORT void cgeqpf(int *m, int *n, float _Complex *A, int *lda,
    int *jpvt, float _Complex *tau, float _Complex *work, float *rwork, int *info) {
    cgeqpf_(m, n, A, lda, jpvt, tau, work, rwork, info);
}
"""

ZGEQPF = r"""#include <blas_reference.h>
#include <complex.h>

extern void zgeqp3_(int *m, int *n, double _Complex *A, int *lda,
    int *jpvt, double _Complex *tau, double _Complex *work, int *lwork, double *rwork, int *info);

LAPACK_KERNEL FBR_EXPORT void zgeqpf_(int *m, int *n, double _Complex *A, int *lda,
    int *jpvt, double _Complex *tau, double _Complex *work, double *rwork, int *info) {
    if (!m || !n || !lda || !info) return;
    *info = 0;
    if (*m <= 0 || *n <= 0) return;
    int lwork_val = -1;
    zgeqp3_(m, n, A, lda, jpvt, tau, work, &lwork_val, rwork, info);
}

FBR_EXPORT void zgeqpf(int *m, int *n, double _Complex *A, int *lda,
    int *jpvt, double _Complex *tau, double _Complex *work, double *rwork, int *info) {
    zgeqpf_(m, n, A, lda, jpvt, tau, work, rwork, info);
}
"""

# ============================================================
# All S/D/C/Z GEBD2 - Reduction to bidiagonal form (unblocked)
# ============================================================
SGEBD2 = r"""#include <blas_reference.h>
#include <math.h>

/* SGEBD2 - Reduce general matrix to bidiagonal form (unblocked, single precision).
   Uses Householder reflectors from left and right alternately. */
LAPACK_KERNEL FBR_EXPORT void sgebd2_(int *m, int *n, float *A, int *lda,
    float *d, float *e, float *tauq, float *taup, float *work, int *info) {
    if (!m || !n || !lda || !info) return;
    int m_val = *m, n_val = *n, lda_val = *lda;
    *info = 0;
    if (m_val <= 0 || n_val <= 0) return;
    int minmn = (m_val < n_val) ? m_val : n_val;

    for (int k = 0; k < minmn; k++) {
        /* Left reflector: eliminate below diagonal in column k */
        float norm2 = 0.0f;
        for (int i = k + 1; i < m_val; i++) norm2 += A[i + k*lda_val]*A[i + k*lda_val];
        float alpha = A[k + k*lda_val];
        if (norm2 == 0.0f && alpha >= 0.0f) {
            tauq[k] = 0.0f;
            d[k] = alpha;
        } else {
            float sigma = (alpha <= 0.0f) ? sqrtf(alpha*alpha + norm2) : -sqrtf(alpha*alpha + norm2);
            tauq[k] = (sigma - alpha) / sigma;
            float inv = 1.0f / (alpha - sigma);
            for (int i = k + 1; i < m_val; i++) A[i + k*lda_val] *= inv;
            A[k + k*lda_val] = 1.0f;
            d[k] = sigma;
            /* Apply H_k from left to A[k:m, k+1:n] */
            for (int j = k + 1; j < n_val; j++) {
                float dot = 0.0f;
                for (int i = k; i < m_val; i++) dot += A[i + k*lda_val]*A[i + j*lda_val];
                dot *= tauq[k];
                for (int i = k; i < m_val; i++) A[i + j*lda_val] -= dot*A[i + k*lda_val];
            }
            A[k + k*lda_val] = sigma;
        }

        if (k < n_val - 1) {
            /* Right reflector: eliminate right of superdiagonal in row k */
            norm2 = 0.0f;
            for (int j = k + 2; j < n_val; j++) norm2 += A[k + j*lda_val]*A[k + j*lda_val];
            alpha = A[k + (k+1)*lda_val];
            if (norm2 == 0.0f && alpha >= 0.0f) {
                taup[k] = 0.0f;
                e[k] = alpha;
            } else {
                float sigma = (alpha <= 0.0f) ? sqrtf(alpha*alpha + norm2) : -sqrtf(alpha*alpha + norm2);
                taup[k] = (sigma - alpha) / sigma;
                float inv = 1.0f / (alpha - sigma);
                for (int j = k + 2; j < n_val; j++) A[k + j*lda_val] *= inv;
                A[k + (k+1)*lda_val] = 1.0f;
                e[k] = sigma;
                /* Apply H_k from right to A[k+1:m, k+1:n] */
                for (int i = k + 1; i < m_val; i++) {
                    float dot = 0.0f;
                    for (int j = k + 1; j < n_val; j++) dot += A[k + j*lda_val]*A[i + j*lda_val];
                    dot *= taup[k];
                    for (int j = k + 1; j < n_val; j++) A[i + j*lda_val] -= dot*A[k + j*lda_val];
                }
                A[k + (k+1)*lda_val] = sigma;
            }
        } else {
            if (k < n_val) taup[k] = 0.0f;
        }
    }
    (void)work;
}

FBR_EXPORT void sgebd2(int *m, int *n, float *A, int *lda,
    float *d, float *e, float *tauq, float *taup, float *work, int *info) {
    sgebd2_(m, n, A, lda, d, e, tauq, taup, work, info);
}
"""

DGEBD2 = r"""#include <blas_reference.h>
#include <math.h>

/* DGEBD2 - Reduce general matrix to bidiagonal form (unblocked, double precision). */
LAPACK_KERNEL FBR_EXPORT void dgebd2_(int *m, int *n, double *A, int *lda,
    double *d, double *e, double *tauq, double *taup, double *work, int *info) {
    if (!m || !n || !lda || !info) return;
    int m_val = *m, n_val = *n, lda_val = *lda;
    *info = 0;
    if (m_val <= 0 || n_val <= 0) return;
    int minmn = (m_val < n_val) ? m_val : n_val;

    for (int k = 0; k < minmn; k++) {
        double norm2 = 0.0;
        for (int i = k + 1; i < m_val; i++) norm2 += A[i + k*lda_val]*A[i + k*lda_val];
        double alpha = A[k + k*lda_val];
        if (norm2 == 0.0 && alpha >= 0.0) {
            tauq[k] = 0.0; d[k] = alpha;
        } else {
            double sigma = (alpha <= 0.0) ? sqrt(alpha*alpha + norm2) : -sqrt(alpha*alpha + norm2);
            tauq[k] = (sigma - alpha) / sigma;
            double inv = 1.0 / (alpha - sigma);
            for (int i = k + 1; i < m_val; i++) A[i + k*lda_val] *= inv;
            A[k + k*lda_val] = 1.0;
            d[k] = sigma;
            for (int j = k + 1; j < n_val; j++) {
                double dot = 0.0;
                for (int i = k; i < m_val; i++) dot += A[i + k*lda_val]*A[i + j*lda_val];
                dot *= tauq[k];
                for (int i = k; i < m_val; i++) A[i + j*lda_val] -= dot*A[i + k*lda_val];
            }
            A[k + k*lda_val] = sigma;
        }
        if (k < n_val - 1) {
            norm2 = 0.0;
            for (int j = k + 2; j < n_val; j++) norm2 += A[k + j*lda_val]*A[k + j*lda_val];
            alpha = A[k + (k+1)*lda_val];
            if (norm2 == 0.0 && alpha >= 0.0) {
                taup[k] = 0.0; e[k] = alpha;
            } else {
                double sigma = (alpha <= 0.0) ? sqrt(alpha*alpha + norm2) : -sqrt(alpha*alpha + norm2);
                taup[k] = (sigma - alpha) / sigma;
                double inv = 1.0 / (alpha - sigma);
                for (int j = k + 2; j < n_val; j++) A[k + j*lda_val] *= inv;
                A[k + (k+1)*lda_val] = 1.0;
                e[k] = sigma;
                for (int i = k + 1; i < m_val; i++) {
                    double dot = 0.0;
                    for (int j = k + 1; j < n_val; j++) dot += A[k + j*lda_val]*A[i + j*lda_val];
                    dot *= taup[k];
                    for (int j = k + 1; j < n_val; j++) A[i + j*lda_val] -= dot*A[k + j*lda_val];
                }
                A[k + (k+1)*lda_val] = sigma;
            }
        } else {
            if (k < n_val) taup[k] = 0.0;
        }
    }
    (void)work;
}

FBR_EXPORT void dgebd2(int *m, int *n, double *A, int *lda,
    double *d, double *e, double *tauq, double *taup, double *work, int *info) {
    dgebd2_(m, n, A, lda, d, e, tauq, taup, work, info);
}
"""

CGEBD2 = r"""#include <blas_reference.h>
#include <complex.h>
#include <math.h>

/* CGEBD2 - Reduce general matrix to bidiagonal form (unblocked, complex single). */
LAPACK_KERNEL FBR_EXPORT void cgebd2_(int *m, int *n, float _Complex *A, int *lda,
    float *d, float *e, float _Complex *tauq, float _Complex *taup,
    float _Complex *work, int *info) {
    if (!m || !n || !lda || !info) return;
    int m_val = *m, n_val = *n, lda_val = *lda;
    *info = 0;
    if (m_val <= 0 || n_val <= 0) return;
    int minmn = (m_val < n_val) ? m_val : n_val;

    for (int k = 0; k < minmn; k++) {
        /* Left Householder reflector (column k below diagonal) */
        float norm2 = 0.0f;
        for (int i = k + 1; i < m_val; i++) {
            float re = crealf(A[i + k*lda_val]);
            float im = cimagf(A[i + k*lda_val]);
            norm2 += re*re + im*im;
        }
        float _Complex alpha = A[k + k*lda_val];
        float alpha_abs = cabsf(alpha);

        if (norm2 == 0.0f && cimagf(alpha) == 0.0f && crealf(alpha) >= 0.0f) {
            tauq[k] = 0.0f;
            d[k] = crealf(alpha);
        } else {
            float norm = sqrtf(alpha_abs*alpha_abs + norm2);
            float _Complex sign_a = (alpha_abs > 0.0f) ? (alpha / alpha_abs) : 1.0f;
            float _Complex beta = -sign_a * norm;
            tauq[k] = conjf(beta - alpha) / conjf(beta);
            float _Complex inv = 1.0f / (alpha - beta);
            for (int i = k + 1; i < m_val; i++) A[i + k*lda_val] *= inv;
            A[k + k*lda_val] = 1.0f;
            d[k] = crealf(beta);  /* beta is real */
            /* Apply H_k = I - tauq[k] * v * v^H from left */
            for (int j = k + 1; j < n_val; j++) {
                float _Complex dot = conjf(A[k + k*lda_val]) * A[k + j*lda_val];
                for (int i = k + 1; i < m_val; i++)
                    dot += conjf(A[i + k*lda_val]) * A[i + j*lda_val];
                dot = 0;  /* A[k,k]=1, recalculate */
                dot = A[k + j*lda_val];
                for (int i = k + 1; i < m_val; i++)
                    dot += conjf(A[i + k*lda_val]) * A[i + j*lda_val];
                float _Complex t = tauq[k] * dot;
                A[k + j*lda_val] -= t;
                for (int i = k + 1; i < m_val; i++)
                    A[i + j*lda_val] -= A[i + k*lda_val] * t;
            }
            A[k + k*lda_val] = beta;
        }

        if (k < n_val - 1) {
            /* Right Householder reflector (row k to the right of superdiagonal) */
            norm2 = 0.0f;
            for (int j = k + 2; j < n_val; j++) {
                float re = crealf(A[k + j*lda_val]);
                float im = cimagf(A[k + j*lda_val]);
                norm2 += re*re + im*im;
            }
            alpha = A[k + (k+1)*lda_val];
            alpha_abs = cabsf(alpha);

            if (norm2 == 0.0f && cimagf(alpha) == 0.0f && crealf(alpha) >= 0.0f) {
                taup[k] = 0.0f;
                e[k] = crealf(alpha);
            } else {
                float norm = sqrtf(alpha_abs*alpha_abs + norm2);
                float _Complex sign_a = (alpha_abs > 0.0f) ? (alpha / alpha_abs) : 1.0f;
                float _Complex beta = -sign_a * norm;
                taup[k] = conjf(beta - alpha) / conjf(beta);
                float _Complex inv = 1.0f / (alpha - beta);
                for (int j = k + 2; j < n_val; j++) A[k + j*lda_val] *= inv;
                A[k + (k+1)*lda_val] = 1.0f;
                e[k] = crealf(beta);
                /* Apply H_k from right to A[k+1:m, k+1:n] */
                for (int i = k + 1; i < m_val; i++) {
                    float _Complex dot = A[i + (k+1)*lda_val];
                    for (int j = k + 2; j < n_val; j++)
                        dot += A[i + j*lda_val] * conjf(A[k + j*lda_val]);
                    float _Complex t = taup[k] * dot;
                    A[i + (k+1)*lda_val] -= t;
                    for (int j = k + 2; j < n_val; j++)
                        A[i + j*lda_val] -= t * A[k + j*lda_val];
                }
                A[k + (k+1)*lda_val] = beta;
            }
        } else {
            if (k < n_val) taup[k] = 0.0f;
        }
    }
    (void)work;
}

FBR_EXPORT void cgebd2(int *m, int *n, float _Complex *A, int *lda,
    float *d, float *e, float _Complex *tauq, float _Complex *taup,
    float _Complex *work, int *info) {
    cgebd2_(m, n, A, lda, d, e, tauq, taup, work, info);
}
"""

ZGEBD2 = r"""#include <blas_reference.h>
#include <complex.h>
#include <math.h>

/* ZGEBD2 - Reduce general matrix to bidiagonal form (unblocked, complex double). */
LAPACK_KERNEL FBR_EXPORT void zgebd2_(int *m, int *n, double _Complex *A, int *lda,
    double *d, double *e, double _Complex *tauq, double _Complex *taup,
    double _Complex *work, int *info) {
    if (!m || !n || !lda || !info) return;
    int m_val = *m, n_val = *n, lda_val = *lda;
    *info = 0;
    if (m_val <= 0 || n_val <= 0) return;
    int minmn = (m_val < n_val) ? m_val : n_val;

    for (int k = 0; k < minmn; k++) {
        double norm2 = 0.0;
        for (int i = k + 1; i < m_val; i++) {
            double re = creal(A[i + k*lda_val]);
            double im = cimag(A[i + k*lda_val]);
            norm2 += re*re + im*im;
        }
        double _Complex alpha = A[k + k*lda_val];
        double alpha_abs = cabs(alpha);

        if (norm2 == 0.0 && cimag(alpha) == 0.0 && creal(alpha) >= 0.0) {
            tauq[k] = 0.0;
            d[k] = creal(alpha);
        } else {
            double norm = sqrt(alpha_abs*alpha_abs + norm2);
            double _Complex sign_a = (alpha_abs > 0.0) ? (alpha / alpha_abs) : 1.0;
            double _Complex beta = -sign_a * norm;
            tauq[k] = conj(beta - alpha) / conj(beta);
            double _Complex inv = 1.0 / (alpha - beta);
            for (int i = k + 1; i < m_val; i++) A[i + k*lda_val] *= inv;
            A[k + k*lda_val] = 1.0;
            d[k] = creal(beta);
            for (int j = k + 1; j < n_val; j++) {
                double _Complex dot = A[k + j*lda_val];
                for (int i = k + 1; i < m_val; i++)
                    dot += conj(A[i + k*lda_val]) * A[i + j*lda_val];
                double _Complex t = tauq[k] * dot;
                A[k + j*lda_val] -= t;
                for (int i = k + 1; i < m_val; i++)
                    A[i + j*lda_val] -= A[i + k*lda_val] * t;
            }
            A[k + k*lda_val] = beta;
        }

        if (k < n_val - 1) {
            norm2 = 0.0;
            for (int j = k + 2; j < n_val; j++) {
                double re = creal(A[k + j*lda_val]);
                double im = cimag(A[k + j*lda_val]);
                norm2 += re*re + im*im;
            }
            alpha = A[k + (k+1)*lda_val];
            alpha_abs = cabs(alpha);

            if (norm2 == 0.0 && cimag(alpha) == 0.0 && creal(alpha) >= 0.0) {
                taup[k] = 0.0;
                e[k] = creal(alpha);
            } else {
                double norm = sqrt(alpha_abs*alpha_abs + norm2);
                double _Complex sign_a = (alpha_abs > 0.0) ? (alpha / alpha_abs) : 1.0;
                double _Complex beta = -sign_a * norm;
                taup[k] = conj(beta - alpha) / conj(beta);
                double _Complex inv = 1.0 / (alpha - beta);
                for (int j = k + 2; j < n_val; j++) A[k + j*lda_val] *= inv;
                A[k + (k+1)*lda_val] = 1.0;
                e[k] = creal(beta);
                for (int i = k + 1; i < m_val; i++) {
                    double _Complex dot = A[i + (k+1)*lda_val];
                    for (int j = k + 2; j < n_val; j++)
                        dot += A[i + j*lda_val] * conj(A[k + j*lda_val]);
                    double _Complex t = taup[k] * dot;
                    A[i + (k+1)*lda_val] -= t;
                    for (int j = k + 2; j < n_val; j++)
                        A[i + j*lda_val] -= t * A[k + j*lda_val];
                }
                A[k + (k+1)*lda_val] = beta;
            }
        } else {
            if (k < n_val) taup[k] = 0.0;
        }
    }
    (void)work;
}

FBR_EXPORT void zgebd2(int *m, int *n, double _Complex *A, int *lda,
    double *d, double *e, double _Complex *tauq, double _Complex *taup,
    double _Complex *work, int *info) {
    zgebd2_(m, n, A, lda, d, e, tauq, taup, work, info);
}
"""

# ============================================================
# SGEHD2 / DGEHD2 / CGEHD2 / ZGEHD2 - Hessenberg reduction (unblocked)
# ============================================================
SGEHD2 = r"""#include <blas_reference.h>
#include <math.h>

/* SGEHD2 - Reduce to upper Hessenberg form (unblocked, single precision).
   Uses Householder reflectors applied from left and right. */
LAPACK_KERNEL FBR_EXPORT void sgehd2_(int *n, int *ilo, int *ihi, float *A, int *lda,
    float *tau, float *work, int *info) {
    if (!n || !ilo || !ihi || !lda || !info) return;
    int n_val = *n, ilo_val = *ilo - 1, ihi_val = *ihi - 1;  /* convert to 0-based */
    int lda_val = *lda;
    *info = 0;
    if (n_val <= 0 || ilo_val >= ihi_val) return;

    for (int k = ilo_val; k < ihi_val - 1; k++) {
        /* Compute Householder reflector for column k, rows k+1..ihi */
        float norm2 = 0.0f;
        for (int i = k + 2; i <= ihi_val; i++) norm2 += A[i + k*lda_val]*A[i + k*lda_val];
        float alpha = A[k+1 + k*lda_val];
        if (norm2 == 0.0f && alpha >= 0.0f) {
            tau[k - ilo_val] = 0.0f;
            continue;
        }
        float sigma = (alpha <= 0.0f) ? sqrtf(alpha*alpha + norm2) : -sqrtf(alpha*alpha + norm2);
        tau[k - ilo_val] = (sigma - alpha) / sigma;
        float inv = 1.0f / (alpha - sigma);
        for (int i = k + 2; i <= ihi_val; i++) A[i + k*lda_val] *= inv;
        A[k+1 + k*lda_val] = sigma;

        /* Set v[0]=1 for reflector, apply from left to A[k+1:ihi, k+1:n] */
        float v0 = 1.0f;
        float *v = A + (k+1) + k*lda_val;
        /* Apply H = I - tau * v * v^T from left */
        for (int j = k + 1; j < n_val; j++) {
            float dot = v0 * A[k+1 + j*lda_val];
            for (int i = k + 2; i <= ihi_val; i++) dot += A[i + k*lda_val] * A[i + j*lda_val];
            dot *= tau[k - ilo_val];
            A[k+1 + j*lda_val] -= v0 * dot;
            for (int i = k + 2; i <= ihi_val; i++) A[i + j*lda_val] -= A[i + k*lda_val] * dot;
        }

        /* Apply H from right to A[0:ihi+1, k+1:ihi] */
        for (int i = 0; i <= ihi_val; i++) {
            float dot = v0 * A[i + (k+1)*lda_val];
            for (int j = k + 2; j <= ihi_val; j++) dot += A[k + j*lda_val] * A[i + j*lda_val];
            dot *= tau[k - ilo_val];
            A[i + (k+1)*lda_val] -= v0 * dot;
            for (int j = k + 2; j <= ihi_val; j++) A[i + j*lda_val] -= A[k + j*lda_val] * dot;
        }
    }
    (void)work;
}

FBR_EXPORT void sgehd2(int *n, int *ilo, int *ihi, float *A, int *lda,
    float *tau, float *work, int *info) {
    sgehd2_(n, ilo, ihi, A, lda, tau, work, info);
}
"""

DGEHD2 = r"""#include <blas_reference.h>
#include <math.h>

/* DGEHD2 - Reduce to upper Hessenberg form (unblocked, double precision). */
LAPACK_KERNEL FBR_EXPORT void dgehd2_(int *n, int *ilo, int *ihi, double *A, int *lda,
    double *tau, double *work, int *info) {
    if (!n || !ilo || !ihi || !lda || !info) return;
    int n_val = *n, ilo_val = *ilo - 1, ihi_val = *ihi - 1;
    int lda_val = *lda;
    *info = 0;
    if (n_val <= 0 || ilo_val >= ihi_val) return;

    for (int k = ilo_val; k < ihi_val - 1; k++) {
        double norm2 = 0.0;
        for (int i = k + 2; i <= ihi_val; i++) norm2 += A[i + k*lda_val]*A[i + k*lda_val];
        double alpha = A[k+1 + k*lda_val];
        if (norm2 == 0.0 && alpha >= 0.0) {
            tau[k - ilo_val] = 0.0;
            continue;
        }
        double sigma = (alpha <= 0.0) ? sqrt(alpha*alpha + norm2) : -sqrt(alpha*alpha + norm2);
        tau[k - ilo_val] = (sigma - alpha) / sigma;
        double inv = 1.0 / (alpha - sigma);
        for (int i = k + 2; i <= ihi_val; i++) A[i + k*lda_val] *= inv;
        A[k+1 + k*lda_val] = sigma;

        for (int j = k + 1; j < n_val; j++) {
            double dot = A[k+1 + j*lda_val];
            for (int i = k + 2; i <= ihi_val; i++) dot += A[i + k*lda_val] * A[i + j*lda_val];
            dot *= tau[k - ilo_val];
            A[k+1 + j*lda_val] -= dot;
            for (int i = k + 2; i <= ihi_val; i++) A[i + j*lda_val] -= A[i + k*lda_val] * dot;
        }
        for (int i = 0; i <= ihi_val; i++) {
            double dot = A[i + (k+1)*lda_val];
            for (int j = k + 2; j <= ihi_val; j++) dot += A[k + j*lda_val] * A[i + j*lda_val];
            dot *= tau[k - ilo_val];
            A[i + (k+1)*lda_val] -= dot;
            for (int j = k + 2; j <= ihi_val; j++) A[i + j*lda_val] -= A[k + j*lda_val] * dot;
        }
    }
    (void)work;
}

FBR_EXPORT void dgehd2(int *n, int *ilo, int *ihi, double *A, int *lda,
    double *tau, double *work, int *info) {
    dgehd2_(n, ilo, ihi, A, lda, tau, work, info);
}
"""

CGEHD2 = r"""#include <blas_reference.h>
#include <complex.h>
#include <math.h>

/* CGEHD2 - Reduce to upper Hessenberg form (unblocked, complex single). */
LAPACK_KERNEL FBR_EXPORT void cgehd2_(int *n, int *ilo, int *ihi, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *info) {
    if (!n || !ilo || !ihi || !lda || !info) return;
    int n_val = *n, ilo_val = *ilo - 1, ihi_val = *ihi - 1;
    int lda_val = *lda;
    *info = 0;
    if (n_val <= 0 || ilo_val >= ihi_val) return;

    for (int k = ilo_val; k < ihi_val - 1; k++) {
        float norm2 = 0.0f;
        for (int i = k + 2; i <= ihi_val; i++) {
            norm2 += crealf(A[i + k*lda_val])*crealf(A[i + k*lda_val])
                   + cimagf(A[i + k*lda_val])*cimagf(A[i + k*lda_val]);
        }
        float _Complex alpha = A[k+1 + k*lda_val];
        float alpha_abs = cabsf(alpha);

        if (norm2 == 0.0f && cimagf(alpha) == 0.0f && crealf(alpha) >= 0.0f) {
            tau[k - ilo_val] = 0.0f;
            continue;
        }
        float norm = sqrtf(alpha_abs*alpha_abs + norm2);
        float _Complex sign_a = (alpha_abs > 0.0f) ? (alpha / alpha_abs) : 1.0f;
        float _Complex beta = -sign_a * norm;
        tau[k - ilo_val] = conjf(beta - alpha) / conjf(beta);
        float _Complex inv = 1.0f / (alpha - beta);
        for (int i = k + 2; i <= ihi_val; i++) A[i + k*lda_val] *= inv;
        A[k+1 + k*lda_val] = beta;

        /* Apply from left to A[k+1:ihi, k+1:n] */
        for (int j = k + 1; j < n_val; j++) {
            float _Complex dot = A[k+1 + j*lda_val];
            for (int i = k + 2; i <= ihi_val; i++)
                dot += conjf(A[i + k*lda_val]) * A[i + j*lda_val];
            float _Complex t = tau[k - ilo_val] * dot;
            A[k+1 + j*lda_val] -= t;
            for (int i = k + 2; i <= ihi_val; i++)
                A[i + j*lda_val] -= A[i + k*lda_val] * t;
        }
        /* Apply from right to A[0:ihi+1, k+1:ihi] */
        for (int i = 0; i <= ihi_val; i++) {
            float _Complex dot = A[i + (k+1)*lda_val];
            for (int j = k + 2; j <= ihi_val; j++)
                dot += A[i + j*lda_val] * conjf(A[k + j*lda_val]);
            /* Note: right application uses conj(tau) for Hermitian reflector */
            /* Actually for Hessenberg, right application: H = I - tau*v*v^H, apply H to cols */
            /* For left apply: A' = (I - tau v v^H) A, dot = v^H * A_col */
            /* For right apply to rows: A' = A (I - tau v v^H) = A - (A v) * (tau v^H) */
            /* dot = A_row * v = sum_j A[i,j] * v[j-k-1] */
            float _Complex t = conjf(tau[k - ilo_val]) * dot;
            A[i + (k+1)*lda_val] -= t;
            for (int j = k + 2; j <= ihi_val; j++)
                A[i + j*lda_val] -= t * conjf(A[k + j*lda_val]);
        }
    }
    (void)work;
}

FBR_EXPORT void cgehd2(int *n, int *ilo, int *ihi, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *info) {
    cgehd2_(n, ilo, ihi, A, lda, tau, work, info);
}
"""

ZGEHD2 = r"""#include <blas_reference.h>
#include <complex.h>
#include <math.h>

/* ZGEHD2 - Reduce to upper Hessenberg form (unblocked, complex double). */
LAPACK_KERNEL FBR_EXPORT void zgehd2_(int *n, int *ilo, int *ihi, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *info) {
    if (!n || !ilo || !ihi || !lda || !info) return;
    int n_val = *n, ilo_val = *ilo - 1, ihi_val = *ihi - 1;
    int lda_val = *lda;
    *info = 0;
    if (n_val <= 0 || ilo_val >= ihi_val) return;

    for (int k = ilo_val; k < ihi_val - 1; k++) {
        double norm2 = 0.0;
        for (int i = k + 2; i <= ihi_val; i++) {
            norm2 += creal(A[i + k*lda_val])*creal(A[i + k*lda_val])
                   + cimag(A[i + k*lda_val])*cimag(A[i + k*lda_val]);
        }
        double _Complex alpha = A[k+1 + k*lda_val];
        double alpha_abs = cabs(alpha);

        if (norm2 == 0.0 && cimag(alpha) == 0.0 && creal(alpha) >= 0.0) {
            tau[k - ilo_val] = 0.0;
            continue;
        }
        double norm = sqrt(alpha_abs*alpha_abs + norm2);
        double _Complex sign_a = (alpha_abs > 0.0) ? (alpha / alpha_abs) : 1.0;
        double _Complex beta = -sign_a * norm;
        tau[k - ilo_val] = conj(beta - alpha) / conj(beta);
        double _Complex inv = 1.0 / (alpha - beta);
        for (int i = k + 2; i <= ihi_val; i++) A[i + k*lda_val] *= inv;
        A[k+1 + k*lda_val] = beta;

        for (int j = k + 1; j < n_val; j++) {
            double _Complex dot = A[k+1 + j*lda_val];
            for (int i = k + 2; i <= ihi_val; i++)
                dot += conj(A[i + k*lda_val]) * A[i + j*lda_val];
            double _Complex t = tau[k - ilo_val] * dot;
            A[k+1 + j*lda_val] -= t;
            for (int i = k + 2; i <= ihi_val; i++)
                A[i + j*lda_val] -= A[i + k*lda_val] * t;
        }
        for (int i = 0; i <= ihi_val; i++) {
            double _Complex dot = A[i + (k+1)*lda_val];
            for (int j = k + 2; j <= ihi_val; j++)
                dot += A[i + j*lda_val] * conj(A[k + j*lda_val]);
            double _Complex t = conj(tau[k - ilo_val]) * dot;
            A[i + (k+1)*lda_val] -= t;
            for (int j = k + 2; j <= ihi_val; j++)
                A[i + j*lda_val] -= t * conj(A[k + j*lda_val]);
        }
    }
    (void)work;
}

FBR_EXPORT void zgehd2(int *n, int *ilo, int *ihi, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *info) {
    zgehd2_(n, ilo, ihi, A, lda, tau, work, info);
}
"""

# ============================================================
# CGEHRD / ZGEHRD - Blocked Hessenberg reduction
# ============================================================
CGEHRD = r"""#include <blas_reference.h>
#include <complex.h>

extern void cgehd2_(int *n, int *ilo, int *ihi, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *info);

/* CGEHRD - Reduce to upper Hessenberg form (blocked, complex single).
   Reference implementation uses unblocked algorithm. */
LAPACK_KERNEL FBR_EXPORT void cgehrd_(int *n, int *ilo, int *ihi, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    if (!n || !ilo || !ihi || !lda || !info) return;
    *info = 0;
    if (*n <= 0) return;
    cgehd2_(n, ilo, ihi, A, lda, tau, work, info);
    (void)lwork;
}

FBR_EXPORT void cgehrd(int *n, int *ilo, int *ihi, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    cgehrd_(n, ilo, ihi, A, lda, tau, work, lwork, info);
}
"""

ZGEHRD = r"""#include <blas_reference.h>
#include <complex.h>

extern void zgehd2_(int *n, int *ilo, int *ihi, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *info);

/* ZGEHRD - Reduce to upper Hessenberg form (blocked, complex double).
   Reference implementation uses unblocked algorithm. */
LAPACK_KERNEL FBR_EXPORT void zgehrd_(int *n, int *ilo, int *ihi, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    if (!n || !ilo || !ihi || !lda || !info) return;
    *info = 0;
    if (*n <= 0) return;
    zgehd2_(n, ilo, ihi, A, lda, tau, work, info);
    (void)lwork;
}

FBR_EXPORT void zgehrd(int *n, int *ilo, int *ihi, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    zgehrd_(n, ilo, ihi, A, lda, tau, work, lwork, info);
}
"""

# ============================================================
# CTZRZF / DTZRZF / STZRZF / ZTZRZF - Trapezoidal to triangular reduction
# ============================================================
STZRZF = r"""#include <blas_reference.h>
#include <math.h>

/* STZRZF - Reduces upper trapezoidal matrix A to upper triangular form.
   A has m rows and n columns (n >= m). Applies Householder from right to zero
   out columns m..n-1 of A. */
LAPACK_KERNEL FBR_EXPORT void stzrzf_(int *m, int *n, float *A, int *lda,
    float *tau, float *work, int *lwork, int *info) {
    if (!m || !n || !lda || !info) return;
    int m_val = *m, n_val = *n, lda_val = *lda;
    *info = 0;
    if (m_val <= 0 || n_val <= 0 || m_val > n_val) return;

    for (int k = m_val - 1; k >= 0; k--) {
        /* Householder reflector for row k: zero out A[k, m:n-1] keeping A[k, n-1] */
        /* Actually: reduce columns k..n-1 of row k */
        int nz = n_val - m_val;  /* number of trailing zeros to create */
        if (nz <= 0) break;
        float alpha = A[k + (n_val - nz - 1 + k)*lda_val];  /* diagonal */
        /* Simpler: apply to last column block */
        float norm2 = 0.0f;
        int col_start = m_val;  /* zero out columns m..n-1 in row k */
        for (int j = col_start; j < n_val; j++)
            norm2 += A[k + j*lda_val] * A[k + j*lda_val];
        alpha = A[k + k*lda_val];

        if (norm2 == 0.0f) { tau[k] = 0.0f; continue; }
        float sigma = (alpha <= 0.0f) ? sqrtf(alpha*alpha + norm2) : -sqrtf(alpha*alpha + norm2);
        tau[k] = (sigma - alpha) / sigma;
        float inv = 1.0f / (alpha - sigma);
        for (int j = col_start; j < n_val; j++) A[k + j*lda_val] *= inv;
        A[k + k*lda_val] = sigma;

        /* Apply from right to rows 0..k-1 */
        for (int i = 0; i < k; i++) {
            float dot = A[i + k*lda_val];
            for (int j = col_start; j < n_val; j++) dot += A[i + j*lda_val] * A[k + j*lda_val];
            dot *= tau[k];
            A[i + k*lda_val] -= dot;
            for (int j = col_start; j < n_val; j++) A[i + j*lda_val] -= dot * A[k + j*lda_val];
        }
    }
    (void)work; (void)lwork;
}

FBR_EXPORT void stzrzf(int *m, int *n, float *A, int *lda,
    float *tau, float *work, int *lwork, int *info) {
    stzrzf_(m, n, A, lda, tau, work, lwork, info);
}
"""

DTZRZF = r"""#include <blas_reference.h>
#include <math.h>

/* DTZRZF - Reduces upper trapezoidal matrix to upper triangular (double). */
LAPACK_KERNEL FBR_EXPORT void dtzrzf_(int *m, int *n, double *A, int *lda,
    double *tau, double *work, int *lwork, int *info) {
    if (!m || !n || !lda || !info) return;
    int m_val = *m, n_val = *n, lda_val = *lda;
    *info = 0;
    if (m_val <= 0 || n_val <= 0 || m_val > n_val) return;

    for (int k = m_val - 1; k >= 0; k--) {
        int col_start = m_val;
        double norm2 = 0.0;
        for (int j = col_start; j < n_val; j++)
            norm2 += A[k + j*lda_val] * A[k + j*lda_val];
        double alpha = A[k + k*lda_val];

        if (norm2 == 0.0) { tau[k] = 0.0; continue; }
        double sigma = (alpha <= 0.0) ? sqrt(alpha*alpha + norm2) : -sqrt(alpha*alpha + norm2);
        tau[k] = (sigma - alpha) / sigma;
        double inv = 1.0 / (alpha - sigma);
        for (int j = col_start; j < n_val; j++) A[k + j*lda_val] *= inv;
        A[k + k*lda_val] = sigma;

        for (int i = 0; i < k; i++) {
            double dot = A[i + k*lda_val];
            for (int j = col_start; j < n_val; j++) dot += A[i + j*lda_val] * A[k + j*lda_val];
            dot *= tau[k];
            A[i + k*lda_val] -= dot;
            for (int j = col_start; j < n_val; j++) A[i + j*lda_val] -= dot * A[k + j*lda_val];
        }
    }
    (void)work; (void)lwork;
}

FBR_EXPORT void dtzrzf(int *m, int *n, double *A, int *lda,
    double *tau, double *work, int *lwork, int *info) {
    dtzrzf_(m, n, A, lda, tau, work, lwork, info);
}
"""

CTZRZF = r"""#include <blas_reference.h>
#include <complex.h>
#include <math.h>

/* CTZRZF - Reduces upper trapezoidal matrix to upper triangular (complex single). */
LAPACK_KERNEL FBR_EXPORT void ctzrzf_(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    if (!m || !n || !lda || !info) return;
    int m_val = *m, n_val = *n, lda_val = *lda;
    *info = 0;
    if (m_val <= 0 || n_val <= 0 || m_val > n_val) return;

    for (int k = m_val - 1; k >= 0; k--) {
        int col_start = m_val;
        float norm2 = 0.0f;
        for (int j = col_start; j < n_val; j++) {
            norm2 += crealf(A[k + j*lda_val])*crealf(A[k + j*lda_val])
                   + cimagf(A[k + j*lda_val])*cimagf(A[k + j*lda_val]);
        }
        float _Complex alpha = A[k + k*lda_val];
        float alpha_abs = cabsf(alpha);

        if (norm2 == 0.0f) { tau[k] = 0.0f; continue; }
        float norm = sqrtf(alpha_abs*alpha_abs + norm2);
        float _Complex sign_a = (alpha_abs > 0.0f) ? (alpha / alpha_abs) : 1.0f;
        float _Complex beta = -sign_a * norm;
        tau[k] = conjf(beta - alpha) / conjf(beta);
        float _Complex inv = 1.0f / (alpha - beta);
        for (int j = col_start; j < n_val; j++) A[k + j*lda_val] *= inv;
        A[k + k*lda_val] = beta;

        for (int i = 0; i < k; i++) {
            float _Complex dot = A[i + k*lda_val];
            for (int j = col_start; j < n_val; j++)
                dot += A[i + j*lda_val] * conjf(A[k + j*lda_val]);
            float _Complex t = tau[k] * dot;
            A[i + k*lda_val] -= t;
            for (int j = col_start; j < n_val; j++)
                A[i + j*lda_val] -= t * A[k + j*lda_val];
        }
    }
    (void)work; (void)lwork;
}

FBR_EXPORT void ctzrzf(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    ctzrzf_(m, n, A, lda, tau, work, lwork, info);
}
"""

ZTZRZF = r"""#include <blas_reference.h>
#include <complex.h>
#include <math.h>

/* ZTZRZF - Reduces upper trapezoidal matrix to upper triangular (complex double). */
LAPACK_KERNEL FBR_EXPORT void ztzrzf_(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    if (!m || !n || !lda || !info) return;
    int m_val = *m, n_val = *n, lda_val = *lda;
    *info = 0;
    if (m_val <= 0 || n_val <= 0 || m_val > n_val) return;

    for (int k = m_val - 1; k >= 0; k--) {
        int col_start = m_val;
        double norm2 = 0.0;
        for (int j = col_start; j < n_val; j++) {
            norm2 += creal(A[k + j*lda_val])*creal(A[k + j*lda_val])
                   + cimag(A[k + j*lda_val])*cimag(A[k + j*lda_val]);
        }
        double _Complex alpha = A[k + k*lda_val];
        double alpha_abs = cabs(alpha);

        if (norm2 == 0.0) { tau[k] = 0.0; continue; }
        double norm = sqrt(alpha_abs*alpha_abs + norm2);
        double _Complex sign_a = (alpha_abs > 0.0) ? (alpha / alpha_abs) : 1.0;
        double _Complex beta = -sign_a * norm;
        tau[k] = conj(beta - alpha) / conj(beta);
        double _Complex inv = 1.0 / (alpha - beta);
        for (int j = col_start; j < n_val; j++) A[k + j*lda_val] *= inv;
        A[k + k*lda_val] = beta;

        for (int i = 0; i < k; i++) {
            double _Complex dot = A[i + k*lda_val];
            for (int j = col_start; j < n_val; j++)
                dot += A[i + j*lda_val] * conj(A[k + j*lda_val]);
            double _Complex t = tau[k] * dot;
            A[i + k*lda_val] -= t;
            for (int j = col_start; j < n_val; j++)
                A[i + j*lda_val] -= t * A[k + j*lda_val];
        }
    }
    (void)work; (void)lwork;
}

FBR_EXPORT void ztzrzf(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    ztzrzf_(m, n, A, lda, tau, work, lwork, info);
}
"""

# ============================================================
# Write all files
# ============================================================
files = {
    'cgelq2.c': CGELQ2,
    'zgelq2.c': ZGELQ2,
    'cgelqf.c': CGELQF,
    'zgelqf.c': ZGELQF,
    'cgeql2.c': CGEQL2,
    'zgeql2.c': ZGEQL2,
    'cgeqlf.c': CGEQLF,
    'zgeqlf.c': ZGEQLF,
    'cgerq2.c': CGERQ2,
    'zgerq2.c': ZGERQ2,
    'cgerqf.c': CGERQF,
    'zgerqf.c': ZGERQF,
    'cgeqp3.c': CGEQP3,
    'zgeqp3.c': ZGEQP3,
    'cgeqpf.c': CGEQPF,
    'zgeqpf.c': ZGEQPF,
    'sgebd2.c': SGEBD2,
    'dgebd2.c': DGEBD2,
    'cgebd2.c': CGEBD2,
    'zgebd2.c': ZGEBD2,
    'sgehd2.c': SGEHD2,
    'dgehd2.c': DGEHD2,
    'cgehd2.c': CGEHD2,
    'zgehd2.c': ZGEHD2,
    'cgehrd.c': CGEHRD,
    'zgehrd.c': ZGEHRD,
    'stzrzf.c': STZRZF,
    'dtzrzf.c': DTZRZF,
    'ctzrzf.c': CTZRZF,
    'ztzrzf.c': ZTZRZF,
}

written = 0
for fname, content in files.items():
    fpath = os.path.join(BASE, fname)
    with open(fpath, 'w') as f:
        f.write(content)
    print(f"Written: {fname}")
    written += 1

print(f"\nTotal files written: {written}")
