"""Write Batch 2: cgetrf, cgetrs, cgetri, zgetrf, zgetrs, zgetri, cpotrf, cpotrs, zpotrf, zpotrs"""
import os

BASE = r"c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference"
COMP = os.path.join(BASE, "src", "lapack", "computational")

files = {}

# ============================================================
# cgetrf_ - complex single LU with partial pivoting
# ============================================================
files['cgetrf.c'] = r"""#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* CGETRF - LU factorization of complex single-precision matrix with partial pivoting */
LAPACK_KERNEL FBR_EXPORT void cgetrf_(int *m, int *n, float _Complex *a, int *lda,
    int *ipiv, int *info) {
    int m_val = *m, n_val = *n, lda_val = *lda;
    int minmn = (m_val < n_val) ? m_val : n_val;
    *info = 0;
    if (m_val < 0) { *info = -1; return; }
    if (n_val < 0) { *info = -2; return; }
    if (m_val == 0 || n_val == 0) return;

    for (int k = 0; k < minmn; k++) {
        /* Find pivot: max abs value in column k at or below row k */
        int ipiv_k = k;
        float pr = __real__(a[k + k*lda_val]), pi = __imag__(a[k + k*lda_val]);
        float pivot_sq = pr*pr + pi*pi;
        for (int i = k+1; i < m_val; i++) {
            float ar = __real__(a[i + k*lda_val]), ai = __imag__(a[i + k*lda_val]);
            float sq = ar*ar + ai*ai;
            if (sq > pivot_sq) { ipiv_k = i; pivot_sq = sq; }
        }
        ipiv[k] = ipiv_k + 1; /* 1-based */
        if (pivot_sq == 0.0f) {
            if (*info == 0) *info = k + 1;
            continue;
        }

        /* Swap rows k and ipiv_k */
        if (ipiv_k != k) {
            for (int j = 0; j < n_val; j++) {
                float _Complex tmp = a[k + j*lda_val];
                a[k + j*lda_val] = a[ipiv_k + j*lda_val];
                a[ipiv_k + j*lda_val] = tmp;
            }
        }

        /* Compute multipliers: col[k+1:m] /= a[k,k] */
        float dr = __real__(a[k + k*lda_val]), di = __imag__(a[k + k*lda_val]);
        float denom = dr*dr + di*di;
        float inv_r = dr/denom, inv_i = -di/denom;
        for (int i = k+1; i < m_val; i++) {
            float xr = __real__(a[i + k*lda_val]), xi = __imag__(a[i + k*lda_val]);
            __real__(a[i + k*lda_val]) = xr*inv_r - xi*inv_i;
            __imag__(a[i + k*lda_val]) = xr*inv_i + xi*inv_r;
        }

        /* Update trailing submatrix A[k+1:m, k+1:n] -= A[k+1:m,k] * A[k,k+1:n] */
        for (int j = k+1; j < n_val; j++) {
            float akjr = __real__(a[k + j*lda_val]), akji = __imag__(a[k + j*lda_val]);
            for (int i = k+1; i < m_val; i++) {
                float lr = __real__(a[i + k*lda_val]), li = __imag__(a[i + k*lda_val]);
                __real__(a[i + j*lda_val]) -= lr*akjr - li*akji;
                __imag__(a[i + j*lda_val]) -= lr*akji + li*akjr;
            }
        }
    }
}

FBR_EXPORT void cgetrf(int *m, int *n, float _Complex *a, int *lda,
    int *ipiv, int *info) {
    cgetrf_(m, n, a, lda, ipiv, info);
}
"""

# ============================================================
# cgetrs_ - complex single LU solve
# ============================================================
files['cgetrs.c'] = r"""#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* CGETRS - Solve AX=B, A^T*X=B, or A^H*X=B using CGETRF factorization */
LAPACK_KERNEL FBR_EXPORT void cgetrs_(const char *trans, int *n, int *nrhs,
    const float _Complex *a, int *lda, const int *ipiv,
    float _Complex *b, int *ldb, int *info) {
    int n_val = *n, nrhs_val = *nrhs, lda_val = *lda, ldb_val = *ldb;
    *info = 0;
    if (n_val < 0) { *info = -2; return; }
    if (nrhs_val < 0) { *info = -3; return; }
    if (n_val == 0 || nrhs_val == 0) return;

    int notrans = (trans[0] == 'N' || trans[0] == 'n');
    int conjugate = (trans[0] == 'C' || trans[0] == 'c');

    if (notrans) {
        /* Apply row permutations P*B */
        for (int i = 0; i < n_val; i++) {
            int ip = ipiv[i] - 1;
            if (ip != i) {
                for (int j = 0; j < nrhs_val; j++) {
                    float _Complex tmp = b[i + j*ldb_val];
                    b[i + j*ldb_val] = b[ip + j*ldb_val];
                    b[ip + j*ldb_val] = tmp;
                }
            }
        }
        /* Solve L*Y = P*B (forward substitution, unit lower triangular) */
        for (int j = 0; j < nrhs_val; j++) {
            float _Complex *bj = &b[j*ldb_val];
            for (int i = 1; i < n_val; i++) {
                float _Complex sum_r = 0.0f, sum_i_val = 0.0f;
                for (int k = 0; k < i; k++) {
                    float lr = __real__(a[i + k*lda_val]), li = __imag__(a[i + k*lda_val]);
                    float xr = __real__(bj[k]), xi = __imag__(bj[k]);
                    __real__(sum_r) += lr*xr - li*xi;
                    __imag__(sum_r) += lr*xi + li*xr;
                }
                __real__(bj[i]) -= __real__(sum_r);
                __imag__(bj[i]) -= __imag__(sum_r);
            }
        }
        /* Solve U*X = Y (backward substitution) */
        for (int j = 0; j < nrhs_val; j++) {
            float _Complex *bj = &b[j*ldb_val];
            for (int i = n_val-1; i >= 0; i--) {
                float xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = i+1; k < n_val; k++) {
                    float ur = __real__(a[i + k*lda_val]), ui = __imag__(a[i + k*lda_val]);
                    float br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= ur*br - ui*bi;
                    xi -= ur*bi + ui*br;
                }
                /* Divide by U[i,i] */
                float dr = __real__(a[i + i*lda_val]), di = __imag__(a[i + i*lda_val]);
                float denom = dr*dr + di*di;
                __real__(bj[i]) = (xr*dr + xi*di) / denom;
                __imag__(bj[i]) = (xi*dr - xr*di) / denom;
            }
        }
    } else {
        /* Transpose or conjugate transpose: solve (A^T or A^H)*X = B */
        /* Solve U^T*Y = B (or U^H*Y = B) */
        for (int j = 0; j < nrhs_val; j++) {
            float _Complex *bj = &b[j*ldb_val];
            for (int i = 0; i < n_val; i++) {
                float xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = 0; k < i; k++) {
                    float ur, ui;
                    if (conjugate) {
                        ur =  __real__(a[k + i*lda_val]);
                        ui = -__imag__(a[k + i*lda_val]);
                    } else {
                        ur = __real__(a[k + i*lda_val]);
                        ui = __imag__(a[k + i*lda_val]);
                    }
                    float br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= ur*br - ui*bi;
                    xi -= ur*bi + ui*br;
                }
                float dr = __real__(a[i + i*lda_val]), di = __imag__(a[i + i*lda_val]);
                if (conjugate) di = -di;
                float denom = dr*dr + di*di;
                __real__(bj[i]) = (xr*dr + xi*di) / denom;
                __imag__(bj[i]) = (xi*dr - xr*di) / denom;
            }
        }
        /* Solve L^T*X = Y (or L^H*X = Y) (backward substitution, unit lower triangular) */
        for (int j = 0; j < nrhs_val; j++) {
            float _Complex *bj = &b[j*ldb_val];
            for (int i = n_val-2; i >= 0; i--) {
                float xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = i+1; k < n_val; k++) {
                    float lr, li;
                    if (conjugate) {
                        lr =  __real__(a[k + i*lda_val]);
                        li = -__imag__(a[k + i*lda_val]);
                    } else {
                        lr = __real__(a[k + i*lda_val]);
                        li = __imag__(a[k + i*lda_val]);
                    }
                    float br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= lr*br - li*bi;
                    xi -= lr*bi + li*br;
                }
                __real__(bj[i]) = xr;
                __imag__(bj[i]) = xi;
            }
        }
        /* Apply inverse permutation P^T */
        for (int i = n_val-1; i >= 0; i--) {
            int ip = ipiv[i] - 1;
            if (ip != i) {
                for (int j = 0; j < nrhs_val; j++) {
                    float _Complex tmp = b[i + j*ldb_val];
                    b[i + j*ldb_val] = b[ip + j*ldb_val];
                    b[ip + j*ldb_val] = tmp;
                }
            }
        }
    }
}

FBR_EXPORT void cgetrs(const char *trans, int *n, int *nrhs,
    const float _Complex *a, int *lda, const int *ipiv,
    float _Complex *b, int *ldb, int *info) {
    cgetrs_(trans, n, nrhs, a, lda, ipiv, b, ldb, info);
}
"""

# ============================================================
# cgetri_ - complex single LU inversion
# ============================================================
files['cgetri.c'] = r"""#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* CGETRI - Invert matrix using CGETRF factorization */
LAPACK_KERNEL FBR_EXPORT void cgetri_(int *n, float _Complex *a, int *lda,
    const int *ipiv, float _Complex *work, int *lwork, int *info) {
    (void)work; (void)lwork;
    int nn = *n, lda_val = *lda;
    *info = 0;
    if (nn < 0) { *info = -1; return; }
    if (nn == 0) return;

    /* Invert upper triangular U in-place */
    for (int j = nn-1; j >= 0; j--) {
        float dr = __real__(a[j + j*lda_val]), di = __imag__(a[j + j*lda_val]);
        float denom = dr*dr + di*di;
        if (denom == 0.0f) { *info = j+1; return; }
        __real__(a[j + j*lda_val]) =  dr/denom;
        __imag__(a[j + j*lda_val]) = -di/denom;
        float inv_ujjr = __real__(a[j + j*lda_val]);
        float inv_ujji = __imag__(a[j + j*lda_val]);

        for (int i = j-1; i >= 0; i--) {
            float sr = 0.0f, si = 0.0f;
            for (int k = i+1; k <= j; k++) {
                float ukjr = __real__(a[k + j*lda_val]), ukji = __imag__(a[k + j*lda_val]);
                float uikr = __real__(a[i + k*lda_val]), uiki = __imag__(a[i + k*lda_val]);
                sr -= uikr*ukjr - uiki*ukji;
                si -= uikr*ukji + uiki*ukjr;
            }
            __real__(a[i + j*lda_val]) = sr*inv_ujjr - si*inv_ujji;
            __imag__(a[i + j*lda_val]) = sr*inv_ujji + si*inv_ujjr;
        }
    }

    /* Multiply U^{-1} * L^{-1}: compute inv(A) = inv(U) * inv(L) */
    for (int k = nn-2; k >= 0; k--) {
        for (int i = k+1; i < nn; i++) {
            float lr = __real__(a[i + k*lda_val]), li = __imag__(a[i + k*lda_val]);
            for (int j = 0; j < nn; j++) {
                float xr = __real__(a[k + j*lda_val]), xi = __imag__(a[k + j*lda_val]);
                __real__(a[i + j*lda_val]) -= lr*xr - li*xi;
                __imag__(a[i + j*lda_val]) -= lr*xi + li*xr;
            }
        }
    }

    /* Apply column permutations */
    for (int i = nn-1; i >= 0; i--) {
        int ip = ipiv[i] - 1;
        if (ip != i) {
            for (int j = 0; j < nn; j++) {
                float _Complex tmp = a[i + j*lda_val];
                a[i + j*lda_val] = a[ip + j*lda_val];
                a[ip + j*lda_val] = tmp;
            }
        }
    }
}

FBR_EXPORT void cgetri(int *n, float _Complex *a, int *lda,
    const int *ipiv, float _Complex *work, int *lwork, int *info) {
    cgetri_(n, a, lda, ipiv, work, lwork, info);
}
"""

# ============================================================
# zgetrf_ - complex double LU with partial pivoting
# ============================================================
files['zgetrf.c'] = r"""#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* ZGETRF - LU factorization of complex double-precision matrix with partial pivoting */
LAPACK_KERNEL FBR_EXPORT void zgetrf_(int *m, int *n, double _Complex *a, int *lda,
    int *ipiv, int *info) {
    int m_val = *m, n_val = *n, lda_val = *lda;
    int minmn = (m_val < n_val) ? m_val : n_val;
    *info = 0;
    if (m_val < 0) { *info = -1; return; }
    if (n_val < 0) { *info = -2; return; }
    if (m_val == 0 || n_val == 0) return;

    for (int k = 0; k < minmn; k++) {
        int ipiv_k = k;
        double pr = __real__(a[k + k*lda_val]), pi = __imag__(a[k + k*lda_val]);
        double pivot_sq = pr*pr + pi*pi;
        for (int i = k+1; i < m_val; i++) {
            double ar = __real__(a[i + k*lda_val]), ai = __imag__(a[i + k*lda_val]);
            double sq = ar*ar + ai*ai;
            if (sq > pivot_sq) { ipiv_k = i; pivot_sq = sq; }
        }
        ipiv[k] = ipiv_k + 1;
        if (pivot_sq == 0.0) {
            if (*info == 0) *info = k + 1;
            continue;
        }
        if (ipiv_k != k) {
            for (int j = 0; j < n_val; j++) {
                double _Complex tmp = a[k + j*lda_val];
                a[k + j*lda_val] = a[ipiv_k + j*lda_val];
                a[ipiv_k + j*lda_val] = tmp;
            }
        }
        double dr = __real__(a[k + k*lda_val]), di = __imag__(a[k + k*lda_val]);
        double denom = dr*dr + di*di;
        double inv_r = dr/denom, inv_i = -di/denom;
        for (int i = k+1; i < m_val; i++) {
            double xr = __real__(a[i + k*lda_val]), xi = __imag__(a[i + k*lda_val]);
            __real__(a[i + k*lda_val]) = xr*inv_r - xi*inv_i;
            __imag__(a[i + k*lda_val]) = xr*inv_i + xi*inv_r;
        }
        for (int j = k+1; j < n_val; j++) {
            double akjr = __real__(a[k + j*lda_val]), akji = __imag__(a[k + j*lda_val]);
            for (int i = k+1; i < m_val; i++) {
                double lr = __real__(a[i + k*lda_val]), li = __imag__(a[i + k*lda_val]);
                __real__(a[i + j*lda_val]) -= lr*akjr - li*akji;
                __imag__(a[i + j*lda_val]) -= lr*akji + li*akjr;
            }
        }
    }
}

FBR_EXPORT void zgetrf(int *m, int *n, double _Complex *a, int *lda,
    int *ipiv, int *info) {
    zgetrf_(m, n, a, lda, ipiv, info);
}
"""

# ============================================================
# zgetrs_ - complex double LU solve
# ============================================================
files['zgetrs.c'] = r"""#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* ZGETRS - Solve AX=B, A^T*X=B, or A^H*X=B using ZGETRF factorization */
LAPACK_KERNEL FBR_EXPORT void zgetrs_(const char *trans, int *n, int *nrhs,
    const double _Complex *a, int *lda, const int *ipiv,
    double _Complex *b, int *ldb, int *info) {
    int n_val = *n, nrhs_val = *nrhs, lda_val = *lda, ldb_val = *ldb;
    *info = 0;
    if (n_val < 0) { *info = -2; return; }
    if (nrhs_val < 0) { *info = -3; return; }
    if (n_val == 0 || nrhs_val == 0) return;

    int notrans  = (trans[0] == 'N' || trans[0] == 'n');
    int conjugate = (trans[0] == 'C' || trans[0] == 'c');

    if (notrans) {
        for (int i = 0; i < n_val; i++) {
            int ip = ipiv[i] - 1;
            if (ip != i) {
                for (int j = 0; j < nrhs_val; j++) {
                    double _Complex tmp = b[i + j*ldb_val];
                    b[i + j*ldb_val] = b[ip + j*ldb_val];
                    b[ip + j*ldb_val] = tmp;
                }
            }
        }
        for (int j = 0; j < nrhs_val; j++) {
            double _Complex *bj = &b[j*ldb_val];
            for (int i = 1; i < n_val; i++) {
                double sr = 0.0, si = 0.0;
                for (int k = 0; k < i; k++) {
                    double lr = __real__(a[i + k*lda_val]), li = __imag__(a[i + k*lda_val]);
                    double xr = __real__(bj[k]), xi = __imag__(bj[k]);
                    sr += lr*xr - li*xi;
                    si += lr*xi + li*xr;
                }
                __real__(bj[i]) -= sr;
                __imag__(bj[i]) -= si;
            }
        }
        for (int j = 0; j < nrhs_val; j++) {
            double _Complex *bj = &b[j*ldb_val];
            for (int i = n_val-1; i >= 0; i--) {
                double xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = i+1; k < n_val; k++) {
                    double ur = __real__(a[i + k*lda_val]), ui = __imag__(a[i + k*lda_val]);
                    double br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= ur*br - ui*bi;
                    xi -= ur*bi + ui*br;
                }
                double dr = __real__(a[i + i*lda_val]), di = __imag__(a[i + i*lda_val]);
                double denom = dr*dr + di*di;
                __real__(bj[i]) = (xr*dr + xi*di) / denom;
                __imag__(bj[i]) = (xi*dr - xr*di) / denom;
            }
        }
    } else {
        for (int j = 0; j < nrhs_val; j++) {
            double _Complex *bj = &b[j*ldb_val];
            for (int i = 0; i < n_val; i++) {
                double xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = 0; k < i; k++) {
                    double ur, ui;
                    if (conjugate) { ur = __real__(a[k + i*lda_val]); ui = -__imag__(a[k + i*lda_val]); }
                    else           { ur = __real__(a[k + i*lda_val]); ui =  __imag__(a[k + i*lda_val]); }
                    double br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= ur*br - ui*bi;
                    xi -= ur*bi + ui*br;
                }
                double dr = __real__(a[i + i*lda_val]), di = __imag__(a[i + i*lda_val]);
                if (conjugate) di = -di;
                double denom = dr*dr + di*di;
                __real__(bj[i]) = (xr*dr + xi*di) / denom;
                __imag__(bj[i]) = (xi*dr - xr*di) / denom;
            }
        }
        for (int j = 0; j < nrhs_val; j++) {
            double _Complex *bj = &b[j*ldb_val];
            for (int i = n_val-2; i >= 0; i--) {
                double xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = i+1; k < n_val; k++) {
                    double lr, li;
                    if (conjugate) { lr = __real__(a[k + i*lda_val]); li = -__imag__(a[k + i*lda_val]); }
                    else           { lr = __real__(a[k + i*lda_val]); li =  __imag__(a[k + i*lda_val]); }
                    double br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= lr*br - li*bi;
                    xi -= lr*bi + li*br;
                }
                __real__(bj[i]) = xr;
                __imag__(bj[i]) = xi;
            }
        }
        for (int i = n_val-1; i >= 0; i--) {
            int ip = ipiv[i] - 1;
            if (ip != i) {
                for (int j = 0; j < nrhs_val; j++) {
                    double _Complex tmp = b[i + j*ldb_val];
                    b[i + j*ldb_val] = b[ip + j*ldb_val];
                    b[ip + j*ldb_val] = tmp;
                }
            }
        }
    }
}

FBR_EXPORT void zgetrs(const char *trans, int *n, int *nrhs,
    const double _Complex *a, int *lda, const int *ipiv,
    double _Complex *b, int *ldb, int *info) {
    zgetrs_(trans, n, nrhs, a, lda, ipiv, b, ldb, info);
}
"""

# ============================================================
# zgetri_ - complex double LU inversion
# ============================================================
files['zgetri.c'] = r"""#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* ZGETRI - Invert matrix using ZGETRF factorization */
LAPACK_KERNEL FBR_EXPORT void zgetri_(int *n, double _Complex *a, int *lda,
    const int *ipiv, double _Complex *work, int *lwork, int *info) {
    (void)work; (void)lwork;
    int nn = *n, lda_val = *lda;
    *info = 0;
    if (nn < 0) { *info = -1; return; }
    if (nn == 0) return;

    for (int j = nn-1; j >= 0; j--) {
        double dr = __real__(a[j + j*lda_val]), di = __imag__(a[j + j*lda_val]);
        double denom = dr*dr + di*di;
        if (denom == 0.0) { *info = j+1; return; }
        __real__(a[j + j*lda_val]) =  dr/denom;
        __imag__(a[j + j*lda_val]) = -di/denom;
        double inv_ujjr = __real__(a[j + j*lda_val]);
        double inv_ujji = __imag__(a[j + j*lda_val]);

        for (int i = j-1; i >= 0; i--) {
            double sr = 0.0, si = 0.0;
            for (int k = i+1; k <= j; k++) {
                double ukjr = __real__(a[k + j*lda_val]), ukji = __imag__(a[k + j*lda_val]);
                double uikr = __real__(a[i + k*lda_val]), uiki = __imag__(a[i + k*lda_val]);
                sr -= uikr*ukjr - uiki*ukji;
                si -= uikr*ukji + uiki*ukjr;
            }
            __real__(a[i + j*lda_val]) = sr*inv_ujjr - si*inv_ujji;
            __imag__(a[i + j*lda_val]) = sr*inv_ujji + si*inv_ujjr;
        }
    }

    for (int k = nn-2; k >= 0; k--) {
        for (int i = k+1; i < nn; i++) {
            double lr = __real__(a[i + k*lda_val]), li = __imag__(a[i + k*lda_val]);
            for (int j = 0; j < nn; j++) {
                double xr = __real__(a[k + j*lda_val]), xi = __imag__(a[k + j*lda_val]);
                __real__(a[i + j*lda_val]) -= lr*xr - li*xi;
                __imag__(a[i + j*lda_val]) -= lr*xi + li*xr;
            }
        }
    }

    for (int i = nn-1; i >= 0; i--) {
        int ip = ipiv[i] - 1;
        if (ip != i) {
            for (int j = 0; j < nn; j++) {
                double _Complex tmp = a[i + j*lda_val];
                a[i + j*lda_val] = a[ip + j*lda_val];
                a[ip + j*lda_val] = tmp;
            }
        }
    }
}

FBR_EXPORT void zgetri(int *n, double _Complex *a, int *lda,
    const int *ipiv, double _Complex *work, int *lwork, int *info) {
    zgetri_(n, a, lda, ipiv, work, lwork, info);
}
"""

# ============================================================
# cpotrf_ - complex single Hermitian Cholesky factorization
# ============================================================
files['cpotrf.c'] = r"""#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* CPOTRF - Cholesky factorization of complex Hermitian positive-definite matrix */
LAPACK_KERNEL FBR_EXPORT void cpotrf_(const char *uplo, const int *n, float _Complex *A,
    const int *lda, int *info) {
    int n_val = *n, lda_val = *lda;
    int is_lower = (uplo[0] == 'L' || uplo[0] == 'l');
    *info = 0;
    if (n_val < 0) { *info = -2; return; }
    if (n_val == 0) return;

    if (is_lower) {
        /* A = L * L^H  (lower triangular) */
        for (int j = 0; j < n_val; j++) {
            /* ajj = real part of A[j,j] - sum_{k<j} |L[j,k]|^2 */
            float ajj = __real__(A[j + j*lda_val]);
            for (int k = 0; k < j; k++) {
                float lr = __real__(A[j + k*lda_val]), li = __imag__(A[j + k*lda_val]);
                ajj -= lr*lr + li*li;
            }
            if (ajj <= 0.0f) { *info = j+1; return; }
            ajj = sqrtf(ajj);
            __real__(A[j + j*lda_val]) = ajj;
            __imag__(A[j + j*lda_val]) = 0.0f;

            float inv_ajj = 1.0f / ajj;
            for (int i = j+1; i < n_val; i++) {
                /* A[i,j] -= sum_{k<j} L[i,k] * conj(L[j,k]) */
                float ar = __real__(A[i + j*lda_val]), ai = __imag__(A[i + j*lda_val]);
                for (int k = 0; k < j; k++) {
                    /* L[i,k] * conj(L[j,k]) */
                    float ikr = __real__(A[i + k*lda_val]), iki = __imag__(A[i + k*lda_val]);
                    float jkr = __real__(A[j + k*lda_val]), jki = __imag__(A[j + k*lda_val]);
                    ar -= ikr*jkr + iki*jki; /* real part of ik*conj(jk) */
                    ai -= iki*jkr - ikr*jki; /* imag part of ik*conj(jk) */
                }
                __real__(A[i + j*lda_val]) = ar * inv_ajj;
                __imag__(A[i + j*lda_val]) = ai * inv_ajj;
            }
        }
    } else {
        /* A = U^H * U  (upper triangular) */
        for (int j = 0; j < n_val; j++) {
            float ajj = __real__(A[j + j*lda_val]);
            for (int k = 0; k < j; k++) {
                float ur = __real__(A[k + j*lda_val]), ui = __imag__(A[k + j*lda_val]);
                ajj -= ur*ur + ui*ui;
            }
            if (ajj <= 0.0f) { *info = j+1; return; }
            ajj = sqrtf(ajj);
            __real__(A[j + j*lda_val]) = ajj;
            __imag__(A[j + j*lda_val]) = 0.0f;

            float inv_ajj = 1.0f / ajj;
            for (int i = j+1; i < n_val; i++) {
                float ar = __real__(A[j + i*lda_val]), ai = __imag__(A[j + i*lda_val]);
                for (int k = 0; k < j; k++) {
                    float kjr = __real__(A[k + j*lda_val]), kji = __imag__(A[k + j*lda_val]);
                    float kir = __real__(A[k + i*lda_val]), kii = __imag__(A[k + i*lda_val]);
                    /* conj(U[k,j]) * U[k,i] */
                    ar -= kjr*kir + kji*kii;
                    ai -= kjr*kii - kji*kir;
                }
                __real__(A[j + i*lda_val]) = ar * inv_ajj;
                __imag__(A[j + i*lda_val]) = ai * inv_ajj;
            }
        }
    }
}

FBR_EXPORT void cpotrf(const char *uplo, const int *n, float _Complex *A,
    const int *lda, int *info) {
    cpotrf_(uplo, n, A, lda, info);
}
"""

# ============================================================
# cpotrs_ - complex single Hermitian Cholesky solve
# ============================================================
files['cpotrs.c'] = r"""#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* CPOTRS - Solve Hermitian positive-definite system using CPOTRF factorization */
LAPACK_KERNEL FBR_EXPORT void cpotrs_(const char *uplo, const int *n, const int *nrhs,
    const float _Complex *A, const int *lda, float _Complex *B, const int *ldb, int *info) {
    int n_val = *n, nrhs_val = *nrhs, lda_val = *lda, ldb_val = *ldb;
    int is_lower = (uplo[0] == 'L' || uplo[0] == 'l');
    *info = 0;
    if (n_val < 0) { *info = -2; return; }
    if (nrhs_val < 0) { *info = -3; return; }
    if (n_val == 0 || nrhs_val == 0) return;

    if (is_lower) {
        /* Solve L*Y = B */
        for (int j = 0; j < nrhs_val; j++) {
            float _Complex *bj = &B[j*ldb_val];
            for (int i = 0; i < n_val; i++) {
                float xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = 0; k < i; k++) {
                    float lr = __real__(A[i + k*lda_val]), li = __imag__(A[i + k*lda_val]);
                    float br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= lr*br - li*bi;
                    xi -= lr*bi + li*br;
                }
                /* Divide by real diagonal L[i,i] */
                float lii = __real__(A[i + i*lda_val]);
                __real__(bj[i]) = xr / lii;
                __imag__(bj[i]) = xi / lii;
            }
        }
        /* Solve L^H*X = Y */
        for (int j = 0; j < nrhs_val; j++) {
            float _Complex *bj = &B[j*ldb_val];
            for (int i = n_val-1; i >= 0; i--) {
                float xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = i+1; k < n_val; k++) {
                    /* conj(L[k,i]) = (L[k,i].re, -L[k,i].im) */
                    float lr =  __real__(A[k + i*lda_val]);
                    float li = -__imag__(A[k + i*lda_val]);
                    float br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= lr*br - li*bi;
                    xi -= lr*bi + li*br;
                }
                float lii = __real__(A[i + i*lda_val]);
                __real__(bj[i]) = xr / lii;
                __imag__(bj[i]) = xi / lii;
            }
        }
    } else {
        /* Solve U^H*Y = B */
        for (int j = 0; j < nrhs_val; j++) {
            float _Complex *bj = &B[j*ldb_val];
            for (int i = 0; i < n_val; i++) {
                float xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = 0; k < i; k++) {
                    /* conj(U[k,i]) */
                    float ur =  __real__(A[k + i*lda_val]);
                    float ui = -__imag__(A[k + i*lda_val]);
                    float br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= ur*br - ui*bi;
                    xi -= ur*bi + ui*br;
                }
                float uii = __real__(A[i + i*lda_val]);
                __real__(bj[i]) = xr / uii;
                __imag__(bj[i]) = xi / uii;
            }
        }
        /* Solve U*X = Y */
        for (int j = 0; j < nrhs_val; j++) {
            float _Complex *bj = &B[j*ldb_val];
            for (int i = n_val-1; i >= 0; i--) {
                float xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = i+1; k < n_val; k++) {
                    float ur = __real__(A[i + k*lda_val]), ui = __imag__(A[i + k*lda_val]);
                    float br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= ur*br - ui*bi;
                    xi -= ur*bi + ui*br;
                }
                float uii = __real__(A[i + i*lda_val]);
                __real__(bj[i]) = xr / uii;
                __imag__(bj[i]) = xi / uii;
            }
        }
    }
}

FBR_EXPORT void cpotrs(const char *uplo, const int *n, const int *nrhs,
    const float _Complex *A, const int *lda, float _Complex *B, const int *ldb, int *info) {
    cpotrs_(uplo, n, nrhs, A, lda, B, ldb, info);
}
"""

# ============================================================
# zpotrf_ - complex double Hermitian Cholesky factorization
# ============================================================
files['zpotrf.c'] = r"""#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* ZPOTRF - Cholesky factorization of complex double-precision Hermitian positive-definite matrix */
LAPACK_KERNEL FBR_EXPORT void zpotrf_(const char *uplo, const int *n, double _Complex *A,
    const int *lda, int *info) {
    int n_val = *n, lda_val = *lda;
    int is_lower = (uplo[0] == 'L' || uplo[0] == 'l');
    *info = 0;
    if (n_val < 0) { *info = -2; return; }
    if (n_val == 0) return;

    if (is_lower) {
        for (int j = 0; j < n_val; j++) {
            double ajj = __real__(A[j + j*lda_val]);
            for (int k = 0; k < j; k++) {
                double lr = __real__(A[j + k*lda_val]), li = __imag__(A[j + k*lda_val]);
                ajj -= lr*lr + li*li;
            }
            if (ajj <= 0.0) { *info = j+1; return; }
            ajj = sqrt(ajj);
            __real__(A[j + j*lda_val]) = ajj;
            __imag__(A[j + j*lda_val]) = 0.0;

            double inv_ajj = 1.0 / ajj;
            for (int i = j+1; i < n_val; i++) {
                double ar = __real__(A[i + j*lda_val]), ai = __imag__(A[i + j*lda_val]);
                for (int k = 0; k < j; k++) {
                    double ikr = __real__(A[i + k*lda_val]), iki = __imag__(A[i + k*lda_val]);
                    double jkr = __real__(A[j + k*lda_val]), jki = __imag__(A[j + k*lda_val]);
                    ar -= ikr*jkr + iki*jki;
                    ai -= iki*jkr - ikr*jki;
                }
                __real__(A[i + j*lda_val]) = ar * inv_ajj;
                __imag__(A[i + j*lda_val]) = ai * inv_ajj;
            }
        }
    } else {
        for (int j = 0; j < n_val; j++) {
            double ajj = __real__(A[j + j*lda_val]);
            for (int k = 0; k < j; k++) {
                double ur = __real__(A[k + j*lda_val]), ui = __imag__(A[k + j*lda_val]);
                ajj -= ur*ur + ui*ui;
            }
            if (ajj <= 0.0) { *info = j+1; return; }
            ajj = sqrt(ajj);
            __real__(A[j + j*lda_val]) = ajj;
            __imag__(A[j + j*lda_val]) = 0.0;

            double inv_ajj = 1.0 / ajj;
            for (int i = j+1; i < n_val; i++) {
                double ar = __real__(A[j + i*lda_val]), ai = __imag__(A[j + i*lda_val]);
                for (int k = 0; k < j; k++) {
                    double kjr = __real__(A[k + j*lda_val]), kji = __imag__(A[k + j*lda_val]);
                    double kir = __real__(A[k + i*lda_val]), kii = __imag__(A[k + i*lda_val]);
                    ar -= kjr*kir + kji*kii;
                    ai -= kjr*kii - kji*kir;
                }
                __real__(A[j + i*lda_val]) = ar * inv_ajj;
                __imag__(A[j + i*lda_val]) = ai * inv_ajj;
            }
        }
    }
}

FBR_EXPORT void zpotrf(const char *uplo, const int *n, double _Complex *A,
    const int *lda, int *info) {
    zpotrf_(uplo, n, A, lda, info);
}
"""

# ============================================================
# zpotrs_ - complex double Hermitian Cholesky solve
# ============================================================
files['zpotrs.c'] = r"""#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* ZPOTRS - Solve complex double Hermitian positive-definite system using ZPOTRF factorization */
LAPACK_KERNEL FBR_EXPORT void zpotrs_(const char *uplo, const int *n, const int *nrhs,
    const double _Complex *A, const int *lda, double _Complex *B, const int *ldb, int *info) {
    int n_val = *n, nrhs_val = *nrhs, lda_val = *lda, ldb_val = *ldb;
    int is_lower = (uplo[0] == 'L' || uplo[0] == 'l');
    *info = 0;
    if (n_val < 0) { *info = -2; return; }
    if (nrhs_val < 0) { *info = -3; return; }
    if (n_val == 0 || nrhs_val == 0) return;

    if (is_lower) {
        /* Solve L*Y = B */
        for (int j = 0; j < nrhs_val; j++) {
            double _Complex *bj = &B[j*ldb_val];
            for (int i = 0; i < n_val; i++) {
                double xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = 0; k < i; k++) {
                    double lr = __real__(A[i + k*lda_val]), li = __imag__(A[i + k*lda_val]);
                    double br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= lr*br - li*bi;
                    xi -= lr*bi + li*br;
                }
                double lii = __real__(A[i + i*lda_val]);
                __real__(bj[i]) = xr / lii;
                __imag__(bj[i]) = xi / lii;
            }
        }
        /* Solve L^H*X = Y */
        for (int j = 0; j < nrhs_val; j++) {
            double _Complex *bj = &B[j*ldb_val];
            for (int i = n_val-1; i >= 0; i--) {
                double xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = i+1; k < n_val; k++) {
                    double lr =  __real__(A[k + i*lda_val]);
                    double li = -__imag__(A[k + i*lda_val]);
                    double br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= lr*br - li*bi;
                    xi -= lr*bi + li*br;
                }
                double lii = __real__(A[i + i*lda_val]);
                __real__(bj[i]) = xr / lii;
                __imag__(bj[i]) = xi / lii;
            }
        }
    } else {
        /* Solve U^H*Y = B */
        for (int j = 0; j < nrhs_val; j++) {
            double _Complex *bj = &B[j*ldb_val];
            for (int i = 0; i < n_val; i++) {
                double xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = 0; k < i; k++) {
                    double ur =  __real__(A[k + i*lda_val]);
                    double ui = -__imag__(A[k + i*lda_val]);
                    double br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= ur*br - ui*bi;
                    xi -= ur*bi + ui*br;
                }
                double uii = __real__(A[i + i*lda_val]);
                __real__(bj[i]) = xr / uii;
                __imag__(bj[i]) = xi / uii;
            }
        }
        /* Solve U*X = Y */
        for (int j = 0; j < nrhs_val; j++) {
            double _Complex *bj = &B[j*ldb_val];
            for (int i = n_val-1; i >= 0; i--) {
                double xr = __real__(bj[i]), xi = __imag__(bj[i]);
                for (int k = i+1; k < n_val; k++) {
                    double ur = __real__(A[i + k*lda_val]), ui = __imag__(A[i + k*lda_val]);
                    double br = __real__(bj[k]), bi = __imag__(bj[k]);
                    xr -= ur*br - ui*bi;
                    xi -= ur*bi + ui*br;
                }
                double uii = __real__(A[i + i*lda_val]);
                __real__(bj[i]) = xr / uii;
                __imag__(bj[i]) = xi / uii;
            }
        }
    }
}

FBR_EXPORT void zpotrs(const char *uplo, const int *n, const int *nrhs,
    const double _Complex *A, const int *lda, double _Complex *B, const int *ldb, int *info) {
    zpotrs_(uplo, n, nrhs, A, lda, B, ldb, info);
}
"""

# Write all files
written = []
for fname, content in files.items():
    fpath = os.path.join(COMP, fname)
    with open(fpath, 'w', newline='\n') as f:
        f.write(content)
    written.append(fname)
    print(f"Written: {fname}")

print(f"\nAll {len(written)} files written successfully")
