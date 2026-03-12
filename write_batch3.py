"""
Batch 3: dpbtrf, dpbtrs, spbtrf, spbtrs,
         cpbtrf, cpbtrs, zpbtrf, zpbtrs,
         dpptrf, dpptrs, spptrf, spptrs,
         cpptrf, cpptrs, zpptrf, zpptrs
"""
import os

BASE = r"c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference"
COMP = os.path.join(BASE, "src", "lapack", "computational")

# ================================================================
# Helper: generate banded Cholesky (dpbtrf-like) for given precision
# fp: float type ('double' or 'float')
# cx: '' for real, '_Complex' for complex
# sqrt_fn: 'sqrt' or 'sqrtf'
# abs_sq: inline code for |z|^2 (e.g. for real: 'v*v', complex: '__real__(v)*__real__(v)+...')
# ================================================================

def pbchol_lower_real(fp, sqrt_fn, sp, nm):
    # sp = single/double suffix for function names
    # nm = function name prefix like 'dpbtrf' or 'spbtrf'
    return f"""#include <blas_reference.h>

/* {nm.upper()}_ - Cholesky factorization of {fp}-precision symmetric positive-definite banded matrix */
/* Band storage: AB[k + j*ldab] = A[j+k, j] for k=0,...,kd (lower triangular form) */
LAPACK_KERNEL FBR_EXPORT void {nm}_(const char *uplo, const int *n, const int *kd,
    {fp} *ab, const int *ldab, int *info) {{
    int n_val = *n, kd_val = *kd, ldab_val = *ldab;
    int is_lower = (uplo[0] == 'L' || uplo[0] == 'l');
    *info = 0;
    if (n_val < 0) {{ *info = -2; return; }}
    if (kd_val < 0) {{ *info = -3; return; }}
    if (n_val == 0) return;

    if (is_lower) {{
        /* Lower triangular: AB[k + j*ldab] = A[j+k, j] for k=0,...,kd */
        for (int j = 0; j < n_val; j++) {{
            int km = (kd_val < n_val-1-j) ? kd_val : n_val-1-j;
            /* Diagonal update: ajj -= sum_{{k<j, j-k<=kd}} L[j,k]^2 */
            {fp} ajj = ab[0 + j*ldab_val];
            for (int kk = (j-kd_val > 0) ? j-kd_val : 0; kk < j; kk++) {{
                {fp} ljk = ab[(j-kk) + kk*ldab_val];
                ajj -= ljk * ljk;
            }}
            if (ajj <= ({fp})0) {{ *info = j+1; return; }}
            ab[0 + j*ldab_val] = ({fp}){sqrt_fn}(ajj);
            /* Scale subcolumn */
            {fp} inv = ({fp})1 / ab[0 + j*ldab_val];
            for (int k = 1; k <= km; k++) ab[k + j*ldab_val] *= inv;
            /* Update trailing entries */
            for (int i2 = 1; i2 <= km; i2++) {{
                {fp} lji2 = ab[i2 + j*ldab_val];
                for (int i1 = i2; i1 <= km; i1++) {{
                    ab[(i1-i2) + (j+i2)*ldab_val] -= ab[i1 + j*ldab_val] * lji2;
                }}
            }}
        }}
    }} else {{
        /* Upper triangular: AB[kd-k + j*ldab] = A[j-k, j] for k=0,...,kd */
        for (int j = 0; j < n_val; j++) {{
            int km = (kd_val < j) ? kd_val : j;
            /* Diagonal update: ajj -= sum_{{k>0, k<=kd}} U[j-k,j]^2 */
            {fp} ajj = ab[kd_val + j*ldab_val];
            for (int k = 1; k <= km; k++) {{
                {fp} ukj = ab[(kd_val-k) + j*ldab_val];
                ajj -= ukj * ukj;
            }}
            if (ajj <= ({fp})0) {{ *info = j+1; return; }}
            ab[kd_val + j*ldab_val] = ({fp}){sqrt_fn}(ajj);
            /* Scale superrow */
            {fp} inv = ({fp})1 / ab[kd_val + j*ldab_val];
            /* Update columns j+1..j+km using U[j,j+k] / ujj = ab[kd-k + (j+k)*ldab] */
            for (int k = 1; k <= (kd_val < n_val-1-j ? kd_val : n_val-1-j); k++) {{
                ab[(kd_val-k) + (j+k)*ldab_val] *= inv;
            }}
            /* Update trailing submatrix */
            int km2 = (kd_val < n_val-1-j) ? kd_val : n_val-1-j;
            for (int k1 = 1; k1 <= km2; k1++) {{
                {fp} uj_k1 = ab[(kd_val-k1) + (j+k1)*ldab_val]; /* U[j,j+k1] */
                for (int k2 = k1; k2 <= km2; k2++) {{
                    ab[(kd_val-(k2-k1)) + (j+k1)*ldab_val] -= ab[(kd_val-k2) + (j+k2)*ldab_val] * uj_k1;
                }}
            }}
        }}
    }}
}}

FBR_EXPORT void {nm}(const char *uplo, const int *n, const int *kd,
    {fp} *ab, const int *ldab, int *info) {{
    {nm}_(uplo, n, kd, ab, ldab, info);
}}
"""

def pbsolve_lower_real(fp, nm):
    return f"""#include <blas_reference.h>

/* {nm.upper()}_ - Solve using {nm[:-1]}f_ factorization (symmetric positive-definite banded) */
LAPACK_KERNEL FBR_EXPORT void {nm}_(const char *uplo, const int *n, const int *kd, const int *nrhs,
    const {fp} *ab, const int *ldab, {fp} *b, const int *ldb, int *info) {{
    int n_val = *n, kd_val = *kd, nrhs_val = *nrhs, ldab_val = *ldab, ldb_val = *ldb;
    int is_lower = (uplo[0] == 'L' || uplo[0] == 'l');
    *info = 0;
    if (n_val < 0) {{ *info = -2; return; }}
    if (kd_val < 0) {{ *info = -3; return; }}
    if (nrhs_val < 0) {{ *info = -4; return; }}
    if (n_val == 0 || nrhs_val == 0) return;

    if (is_lower) {{
        /* Solve L*Y = B */
        for (int j = 0; j < nrhs_val; j++) {{
            {fp} *bj = &b[j*ldb_val];
            for (int k = 0; k < n_val; k++) {{
                bj[k] /= ab[0 + k*ldab_val];  /* diagonal */
                int km = (kd_val < n_val-1-k) ? kd_val : n_val-1-k;
                for (int i = 1; i <= km; i++) {{
                    bj[k+i] -= ab[i + k*ldab_val] * bj[k];
                }}
            }}
        }}
        /* Solve L^T*X = Y */
        for (int j = 0; j < nrhs_val; j++) {{
            {fp} *bj = &b[j*ldb_val];
            for (int k = n_val-1; k >= 0; k--) {{
                int km = (kd_val < n_val-1-k) ? kd_val : n_val-1-k;
                for (int i = 1; i <= km; i++) {{
                    bj[k] -= ab[i + k*ldab_val] * bj[k+i];
                }}
                bj[k] /= ab[0 + k*ldab_val];
            }}
        }}
    }} else {{
        /* Solve U^T*Y = B */
        for (int j = 0; j < nrhs_val; j++) {{
            {fp} *bj = &b[j*ldb_val];
            for (int k = 0; k < n_val; k++) {{
                int km = (kd_val < k) ? kd_val : k;
                for (int i = 1; i <= km; i++) {{
                    bj[k] -= ab[(kd_val-i) + k*ldab_val] * bj[k-i];
                }}
                bj[k] /= ab[kd_val + k*ldab_val];
            }}
        }}
        /* Solve U*X = Y */
        for (int j = 0; j < nrhs_val; j++) {{
            {fp} *bj = &b[j*ldb_val];
            for (int k = n_val-1; k >= 0; k--) {{
                bj[k] /= ab[kd_val + k*ldab_val];
                int km = (kd_val < k) ? kd_val : k;
                for (int i = 1; i <= km; i++) {{
                    bj[k-i] -= ab[(kd_val-i) + k*ldab_val] * bj[k];
                }}
            }}
        }}
    }}
}}

FBR_EXPORT void {nm}(const char *uplo, const int *n, const int *kd, const int *nrhs,
    const {fp} *ab, const int *ldab, {fp} *b, const int *ldb, int *info) {{
    {nm}_(uplo, n, kd, nrhs, ab, ldab, b, ldb, info);
}}
"""

def pbchol_lower_complex(fp, cx, sqrt_fn, nm):
    # fp: 'float' or 'double', cx: 'float _Complex' or 'double _Complex'
    return f"""#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* {nm.upper()}_ - Cholesky factorization of {fp} complex Hermitian positive-definite banded matrix */
/* Band storage: AB[k + j*ldab] = A[j+k, j] for k=0,...,kd (lower triangular form) */
LAPACK_KERNEL FBR_EXPORT void {nm}_(const char *uplo, const int *n, const int *kd,
    {cx} *ab, const int *ldab, int *info) {{
    int n_val = *n, kd_val = *kd, ldab_val = *ldab;
    int is_lower = (uplo[0] == 'L' || uplo[0] == 'l');
    *info = 0;
    if (n_val < 0) {{ *info = -2; return; }}
    if (kd_val < 0) {{ *info = -3; return; }}
    if (n_val == 0) return;

    if (is_lower) {{
        for (int j = 0; j < n_val; j++) {{
            int km = (kd_val < n_val-1-j) ? kd_val : n_val-1-j;
            /* Diagonal is real: ajj -= sum |L[j,k]|^2 */
            {fp} ajj = __real__(ab[0 + j*ldab_val]);
            for (int kk = (j-kd_val > 0) ? j-kd_val : 0; kk < j; kk++) {{
                {fp} lr = __real__(ab[(j-kk) + kk*ldab_val]);
                {fp} li = __imag__(ab[(j-kk) + kk*ldab_val]);
                ajj -= lr*lr + li*li;
            }}
            if (ajj <= ({fp})0) {{ *info = j+1; return; }}
            __real__(ab[0 + j*ldab_val]) = ({fp}){sqrt_fn}(ajj);
            __imag__(ab[0 + j*ldab_val]) = ({fp})0;
            /* Scale subcolumn: L[j+k,j] /= real(L[j,j]) */
            {fp} inv = ({fp})1 / __real__(ab[0 + j*ldab_val]);
            for (int k = 1; k <= km; k++) {{
                __real__(ab[k + j*ldab_val]) *= inv;
                __imag__(ab[k + j*ldab_val]) *= inv;
            }}
            /* Update trailing: A[j+i1,j+i2] -= L[j+i1,j] * conj(L[j+i2,j]) */
            for (int i2 = 1; i2 <= km; i2++) {{
                {fp} lji2r =  __real__(ab[i2 + j*ldab_val]);
                {fp} lji2i = -__imag__(ab[i2 + j*ldab_val]); /* conj */
                for (int i1 = i2; i1 <= km; i1++) {{
                    {fp} lji1r = __real__(ab[i1 + j*ldab_val]);
                    {fp} lji1i = __imag__(ab[i1 + j*ldab_val]);
                    __real__(ab[(i1-i2) + (j+i2)*ldab_val]) -= lji1r*lji2r - lji1i*lji2i;
                    __imag__(ab[(i1-i2) + (j+i2)*ldab_val]) -= lji1r*lji2i + lji1i*lji2r;
                }}
            }}
        }}
    }} else {{
        /* Upper form: A = U^H * U */
        for (int j = 0; j < n_val; j++) {{
            int km = (kd_val < j) ? kd_val : j;
            {fp} ajj = __real__(ab[kd_val + j*ldab_val]);
            for (int k = 1; k <= km; k++) {{
                {fp} ur = __real__(ab[(kd_val-k) + j*ldab_val]);
                {fp} ui = __imag__(ab[(kd_val-k) + j*ldab_val]);
                ajj -= ur*ur + ui*ui;
            }}
            if (ajj <= ({fp})0) {{ *info = j+1; return; }}
            __real__(ab[kd_val + j*ldab_val]) = ({fp}){sqrt_fn}(ajj);
            __imag__(ab[kd_val + j*ldab_val]) = ({fp})0;
            {fp} inv = ({fp})1 / __real__(ab[kd_val + j*ldab_val]);
            int km2 = (kd_val < n_val-1-j) ? kd_val : n_val-1-j;
            for (int k = 1; k <= km2; k++) {{
                __real__(ab[(kd_val-k) + (j+k)*ldab_val]) *= inv;
                __imag__(ab[(kd_val-k) + (j+k)*ldab_val]) *= inv;
            }}
            for (int k1 = 1; k1 <= km2; k1++) {{
                {fp} uk1r =  __real__(ab[(kd_val-k1) + (j+k1)*ldab_val]);
                {fp} uk1i = -__imag__(ab[(kd_val-k1) + (j+k1)*ldab_val]); /* conj */
                for (int k2 = k1; k2 <= km2; k2++) {{
                    {fp} uk2r = __real__(ab[(kd_val-k2) + (j+k2)*ldab_val]);
                    {fp} uk2i = __imag__(ab[(kd_val-k2) + (j+k2)*ldab_val]);
                    __real__(ab[(kd_val-(k2-k1)) + (j+k1)*ldab_val]) -= uk2r*uk1r - uk2i*uk1i;
                    __imag__(ab[(kd_val-(k2-k1)) + (j+k1)*ldab_val]) -= uk2r*uk1i + uk2i*uk1r;
                }}
            }}
        }}
    }}
}}

FBR_EXPORT void {nm}(const char *uplo, const int *n, const int *kd,
    {cx} *ab, const int *ldab, int *info) {{
    {nm}_(uplo, n, kd, ab, ldab, info);
}}
"""

def pbsolve_lower_complex(fp, cx, nm):
    return f"""#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* {nm.upper()}_ - Solve using {nm[:-1]}f_ factorization (complex Hermitian positive-definite banded) */
LAPACK_KERNEL FBR_EXPORT void {nm}_(const char *uplo, const int *n, const int *kd, const int *nrhs,
    const {cx} *ab, const int *ldab, {cx} *b, const int *ldb, int *info) {{
    int n_val = *n, kd_val = *kd, nrhs_val = *nrhs, ldab_val = *ldab, ldb_val = *ldb;
    int is_lower = (uplo[0] == 'L' || uplo[0] == 'l');
    *info = 0;
    if (n_val < 0) {{ *info = -2; return; }}
    if (kd_val < 0) {{ *info = -3; return; }}
    if (nrhs_val < 0) {{ *info = -4; return; }}
    if (n_val == 0 || nrhs_val == 0) return;

    if (is_lower) {{
        /* Solve L*Y = B (diagonal is real) */
        for (int j = 0; j < nrhs_val; j++) {{
            {cx} *bj = &b[j*ldb_val];
            for (int k = 0; k < n_val; k++) {{
                {fp} diag = __real__(ab[0 + k*ldab_val]);
                __real__(bj[k]) /= diag;
                __imag__(bj[k]) /= diag;
                int km = (kd_val < n_val-1-k) ? kd_val : n_val-1-k;
                for (int i = 1; i <= km; i++) {{
                    {fp} lr = __real__(ab[i + k*ldab_val]), li = __imag__(ab[i + k*ldab_val]);
                    {fp} xr = __real__(bj[k]), xi = __imag__(bj[k]);
                    __real__(bj[k+i]) -= lr*xr - li*xi;
                    __imag__(bj[k+i]) -= lr*xi + li*xr;
                }}
            }}
        }}
        /* Solve L^H*X = Y */
        for (int j = 0; j < nrhs_val; j++) {{
            {cx} *bj = &b[j*ldb_val];
            for (int k = n_val-1; k >= 0; k--) {{
                int km = (kd_val < n_val-1-k) ? kd_val : n_val-1-k;
                for (int i = 1; i <= km; i++) {{
                    /* conj(L[k+i,k]) */
                    {fp} lr =  __real__(ab[i + k*ldab_val]);
                    {fp} li = -__imag__(ab[i + k*ldab_val]);
                    {fp} xr = __real__(bj[k+i]), xi = __imag__(bj[k+i]);
                    __real__(bj[k]) -= lr*xr - li*xi;
                    __imag__(bj[k]) -= lr*xi + li*xr;
                }}
                {fp} diag = __real__(ab[0 + k*ldab_val]);
                __real__(bj[k]) /= diag;
                __imag__(bj[k]) /= diag;
            }}
        }}
    }} else {{
        /* Solve U^H*Y = B */
        for (int j = 0; j < nrhs_val; j++) {{
            {cx} *bj = &b[j*ldb_val];
            for (int k = 0; k < n_val; k++) {{
                int km = (kd_val < k) ? kd_val : k;
                for (int i = 1; i <= km; i++) {{
                    /* conj(U[k-i,k]) */
                    {fp} ur =  __real__(ab[(kd_val-i) + k*ldab_val]);
                    {fp} ui = -__imag__(ab[(kd_val-i) + k*ldab_val]);
                    {fp} xr = __real__(bj[k-i]), xi = __imag__(bj[k-i]);
                    __real__(bj[k]) -= ur*xr - ui*xi;
                    __imag__(bj[k]) -= ur*xi + ui*xr;
                }}
                {fp} diag = __real__(ab[kd_val + k*ldab_val]);
                __real__(bj[k]) /= diag;
                __imag__(bj[k]) /= diag;
            }}
        }}
        /* Solve U*X = Y */
        for (int j = 0; j < nrhs_val; j++) {{
            {cx} *bj = &b[j*ldb_val];
            for (int k = n_val-1; k >= 0; k--) {{
                {fp} diag = __real__(ab[kd_val + k*ldab_val]);
                __real__(bj[k]) /= diag;
                __imag__(bj[k]) /= diag;
                int km = (kd_val < k) ? kd_val : k;
                for (int i = 1; i <= km; i++) {{
                    {fp} ur = __real__(ab[(kd_val-i) + k*ldab_val]);
                    {fp} ui = __imag__(ab[(kd_val-i) + k*ldab_val]);
                    {fp} xr = __real__(bj[k]), xi = __imag__(bj[k]);
                    __real__(bj[k-i]) -= ur*xr - ui*xi;
                    __imag__(bj[k-i]) -= ur*xi + ui*xr;
                }}
            }}
        }}
    }}
}}

FBR_EXPORT void {nm}(const char *uplo, const int *n, const int *kd, const int *nrhs,
    const {cx} *ab, const int *ldab, {cx} *b, const int *ldb, int *info) {{
    {nm}_(uplo, n, kd, nrhs, ab, ldab, b, ldb, info);
}}
"""

# Packed Cholesky (upper triangular storage, column-major):
# AP[j*(j+1)/2 + i] = A[i,j] for i <= j (upper triangular)
# AP[j*(2*n-j-1)/2 + (i-j)] = A[i,j] for i >= j (lower triangular)

def pptrf_real(fp, sqrt_fn, nm):
    return f"""#include <blas_reference.h>

/* {nm.upper()}_ - Cholesky factorization of {fp}-precision symmetric positive-definite packed matrix */
/* Upper packed: AP[j*(j+1)/2 + i] = A[i,j] for i<=j */
/* Lower packed: AP[j*(2n-j-1)/2 + (i-j)] = A[i,j] for i>=j */
LAPACK_KERNEL FBR_EXPORT void {nm}_(const char *uplo, const int *n, {fp} *ap, int *info) {{
    int n_val = *n;
    int is_lower = (uplo[0] == 'L' || uplo[0] == 'l');
    *info = 0;
    if (n_val < 0) {{ *info = -2; return; }}
    if (n_val == 0) return;

    if (!is_lower) {{
        /* Upper: A = U^T * U, AP[j*(j+1)/2 + i] = U[i,j] for i<=j */
        for (int j = 0; j < n_val; j++) {{
            int jj = j*(j+1)/2 + j;  /* diagonal index */
            {fp} ajj = ap[jj];
            for (int k = 0; k < j; k++) {{
                {fp} ukj = ap[j*(j+1)/2 + k];
                ajj -= ukj * ukj;
            }}
            if (ajj <= ({fp})0) {{ *info = j+1; return; }}
            ap[jj] = ({fp}){sqrt_fn}(ajj);
            {fp} inv = ({fp})1 / ap[jj];
            for (int i = j+1; i < n_val; i++) {{
                {fp} xji = ap[i*(i+1)/2 + j];
                for (int k = 0; k < j; k++) {{
                    xji -= ap[j*(j+1)/2 + k] * ap[i*(i+1)/2 + k];
                }}
                ap[i*(i+1)/2 + j] = xji * inv;
            }}
        }}
    }} else {{
        /* Lower: A = L * L^T, AP[j*(2n-j-1)/2 + (i-j)] = L[i,j] for i>=j */
        for (int j = 0; j < n_val; j++) {{
            int jj = j*(2*n_val-j-1)/2;  /* start of column j in lower packed */
            {fp} ajj = ap[jj];
            for (int k = 0; k < j; k++) {{
                /* L[j,k] = AP[k*(2n-k-1)/2 + (j-k)] */
                {fp} ljk = ap[k*(2*n_val-k-1)/2 + (j-k)];
                ajj -= ljk * ljk;
            }}
            if (ajj <= ({fp})0) {{ *info = j+1; return; }}
            ap[jj] = ({fp}){sqrt_fn}(ajj);
            {fp} inv = ({fp})1 / ap[jj];
            for (int i = j+1; i < n_val; i++) {{
                {fp} xij = ap[jj + (i-j)];
                for (int k = 0; k < j; k++) {{
                    {fp} lik = ap[k*(2*n_val-k-1)/2 + (i-k)];
                    {fp} ljk = ap[k*(2*n_val-k-1)/2 + (j-k)];
                    xij -= lik * ljk;
                }}
                ap[jj + (i-j)] = xij * inv;
            }}
        }}
    }}
}}

FBR_EXPORT void {nm}(const char *uplo, const int *n, {fp} *ap, int *info) {{
    {nm}_(uplo, n, ap, info);
}}
"""

def pptrs_real(fp, nm):
    return f"""#include <blas_reference.h>

/* {nm.upper()}_ - Solve using {nm[:-1]}f_ factorization (symmetric positive-definite packed) */
LAPACK_KERNEL FBR_EXPORT void {nm}_(const char *uplo, const int *n, const int *nrhs,
    const {fp} *ap, {fp} *b, const int *ldb, int *info) {{
    int n_val = *n, nrhs_val = *nrhs, ldb_val = *ldb;
    int is_lower = (uplo[0] == 'L' || uplo[0] == 'l');
    *info = 0;
    if (n_val < 0) {{ *info = -2; return; }}
    if (nrhs_val < 0) {{ *info = -3; return; }}
    if (n_val == 0 || nrhs_val == 0) return;

    if (!is_lower) {{
        /* AP[j*(j+1)/2 + i] = U[i,j] for i<=j */
        /* Solve U^T * Y = B */
        for (int j = 0; j < nrhs_val; j++) {{
            {fp} *bj = &b[j*ldb_val];
            for (int k = 0; k < n_val; k++) {{
                bj[k] /= ap[k*(k+1)/2 + k];
                for (int i = k+1; i < n_val; i++) {{
                    bj[i] -= ap[i*(i+1)/2 + k] * bj[k];
                }}
            }}
        }}
        /* Solve U * X = Y */
        for (int j = 0; j < nrhs_val; j++) {{
            {fp} *bj = &b[j*ldb_val];
            for (int k = n_val-1; k >= 0; k--) {{
                for (int i = k+1; i < n_val; i++) {{
                    bj[k] -= ap[i*(i+1)/2 + k] * bj[i];
                }}
                bj[k] /= ap[k*(k+1)/2 + k];
            }}
        }}
    }} else {{
        /* AP[j*(2n-j-1)/2 + (i-j)] = L[i,j] for i>=j */
        /* Solve L * Y = B */
        for (int j = 0; j < nrhs_val; j++) {{
            {fp} *bj = &b[j*ldb_val];
            for (int k = 0; k < n_val; k++) {{
                int kstart = k*(2*n_val-k-1)/2;
                bj[k] /= ap[kstart];
                for (int i = k+1; i < n_val; i++) {{
                    bj[i] -= ap[kstart + (i-k)] * bj[k];
                }}
            }}
        }}
        /* Solve L^T * X = Y */
        for (int j = 0; j < nrhs_val; j++) {{
            {fp} *bj = &b[j*ldb_val];
            for (int k = n_val-1; k >= 0; k--) {{
                int kstart = k*(2*n_val-k-1)/2;
                for (int i = k+1; i < n_val; i++) {{
                    bj[k] -= ap[kstart + (i-k)] * bj[i];
                }}
                bj[k] /= ap[kstart];
            }}
        }}
    }}
}}

FBR_EXPORT void {nm}(const char *uplo, const int *n, const int *nrhs,
    const {fp} *ap, {fp} *b, const int *ldb, int *info) {{
    {nm}_(uplo, n, nrhs, ap, b, ldb, info);
}}
"""

def pptrf_complex(fp, cx, sqrt_fn, nm):
    return f"""#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* {nm.upper()}_ - Cholesky factorization of {fp} complex Hermitian positive-definite packed matrix */
LAPACK_KERNEL FBR_EXPORT void {nm}_(const char *uplo, const int *n, {cx} *ap, int *info) {{
    int n_val = *n;
    int is_lower = (uplo[0] == 'L' || uplo[0] == 'l');
    *info = 0;
    if (n_val < 0) {{ *info = -2; return; }}
    if (n_val == 0) return;

    if (!is_lower) {{
        /* Upper: A = U^H * U, AP[j*(j+1)/2 + i] stores U[i,j] for i<=j */
        for (int j = 0; j < n_val; j++) {{
            int jj = j*(j+1)/2 + j;
            {fp} ajj = __real__(ap[jj]); /* diagonal is real */
            for (int k = 0; k < j; k++) {{
                {fp} ur = __real__(ap[j*(j+1)/2 + k]), ui = __imag__(ap[j*(j+1)/2 + k]);
                ajj -= ur*ur + ui*ui;
            }}
            if (ajj <= ({fp})0) {{ *info = j+1; return; }}
            __real__(ap[jj]) = ({fp}){sqrt_fn}(ajj);
            __imag__(ap[jj]) = ({fp})0;
            {fp} inv = ({fp})1 / __real__(ap[jj]);
            for (int i = j+1; i < n_val; i++) {{
                {fp} xjir = __real__(ap[i*(i+1)/2 + j]);
                {fp} xjii = __imag__(ap[i*(i+1)/2 + j]);
                for (int k = 0; k < j; k++) {{
                    {fp} ukjr = __real__(ap[j*(j+1)/2 + k]), ukji = __imag__(ap[j*(j+1)/2 + k]);
                    {fp} ukir = __real__(ap[i*(i+1)/2 + k]), ukii = __imag__(ap[i*(i+1)/2 + k]);
                    /* AP[i,j] -= conj(U[k,j]) * U[k,i] */
                    xjir -= ukjr*ukir + ukji*ukii;
                    xjii -= ukjr*ukii - ukji*ukir;
                }}
                __real__(ap[i*(i+1)/2 + j]) = xjir * inv;
                __imag__(ap[i*(i+1)/2 + j]) = xjii * inv;
            }}
        }}
    }} else {{
        /* Lower: A = L * L^H, AP[j*(2n-j-1)/2 + (i-j)] = L[i,j] for i>=j */
        for (int j = 0; j < n_val; j++) {{
            int jj = j*(2*n_val-j-1)/2;
            {fp} ajj = __real__(ap[jj]);
            for (int k = 0; k < j; k++) {{
                {fp} lr = __real__(ap[k*(2*n_val-k-1)/2 + (j-k)]);
                {fp} li = __imag__(ap[k*(2*n_val-k-1)/2 + (j-k)]);
                ajj -= lr*lr + li*li;
            }}
            if (ajj <= ({fp})0) {{ *info = j+1; return; }}
            __real__(ap[jj]) = ({fp}){sqrt_fn}(ajj);
            __imag__(ap[jj]) = ({fp})0;
            {fp} inv = ({fp})1 / __real__(ap[jj]);
            for (int i = j+1; i < n_val; i++) {{
                {fp} xijr = __real__(ap[jj + (i-j)]);
                {fp} xiji = __imag__(ap[jj + (i-j)]);
                for (int k = 0; k < j; k++) {{
                    {fp} likr = __real__(ap[k*(2*n_val-k-1)/2 + (i-k)]);
                    {fp} liki = __imag__(ap[k*(2*n_val-k-1)/2 + (i-k)]);
                    {fp} ljkr = __real__(ap[k*(2*n_val-k-1)/2 + (j-k)]);
                    {fp} ljki = __imag__(ap[k*(2*n_val-k-1)/2 + (j-k)]);
                    /* L[i,j] -= L[i,k] * conj(L[j,k]) */
                    xijr -= likr*ljkr + liki*ljki;
                    xiji -= liki*ljkr - likr*ljki;
                }}
                __real__(ap[jj + (i-j)]) = xijr * inv;
                __imag__(ap[jj + (i-j)]) = xiji * inv;
            }}
        }}
    }}
}}

FBR_EXPORT void {nm}(const char *uplo, const int *n, {cx} *ap, int *info) {{
    {nm}_(uplo, n, ap, info);
}}
"""

def pptrs_complex(fp, cx, nm):
    return f"""#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* {nm.upper()}_ - Solve using {nm[:-1]}f_ factorization (complex Hermitian positive-definite packed) */
LAPACK_KERNEL FBR_EXPORT void {nm}_(const char *uplo, const int *n, const int *nrhs,
    const {cx} *ap, {cx} *b, const int *ldb, int *info) {{
    int n_val = *n, nrhs_val = *nrhs, ldb_val = *ldb;
    int is_lower = (uplo[0] == 'L' || uplo[0] == 'l');
    *info = 0;
    if (n_val < 0) {{ *info = -2; return; }}
    if (nrhs_val < 0) {{ *info = -3; return; }}
    if (n_val == 0 || nrhs_val == 0) return;

    if (!is_lower) {{
        /* U^H * Y = B (diagonal is real) */
        for (int j = 0; j < nrhs_val; j++) {{
            {cx} *bj = &b[j*ldb_val];
            for (int k = 0; k < n_val; k++) {{
                {fp} diag = __real__(ap[k*(k+1)/2 + k]);
                __real__(bj[k]) /= diag;
                __imag__(bj[k]) /= diag;
                for (int i = k+1; i < n_val; i++) {{
                    /* conj(U[k,i]) * bj[k] */
                    {fp} ur =  __real__(ap[i*(i+1)/2 + k]);
                    {fp} ui = -__imag__(ap[i*(i+1)/2 + k]);
                    {fp} xr = __real__(bj[k]), xi = __imag__(bj[k]);
                    __real__(bj[i]) -= ur*xr - ui*xi;
                    __imag__(bj[i]) -= ur*xi + ui*xr;
                }}
            }}
        }}
        /* U * X = Y */
        for (int j = 0; j < nrhs_val; j++) {{
            {cx} *bj = &b[j*ldb_val];
            for (int k = n_val-1; k >= 0; k--) {{
                for (int i = k+1; i < n_val; i++) {{
                    {fp} ur = __real__(ap[i*(i+1)/2 + k]);
                    {fp} ui = __imag__(ap[i*(i+1)/2 + k]);
                    {fp} xr = __real__(bj[i]), xi = __imag__(bj[i]);
                    __real__(bj[k]) -= ur*xr - ui*xi;
                    __imag__(bj[k]) -= ur*xi + ui*xr;
                }}
                {fp} diag = __real__(ap[k*(k+1)/2 + k]);
                __real__(bj[k]) /= diag;
                __imag__(bj[k]) /= diag;
            }}
        }}
    }} else {{
        /* Lower packed: L * Y = B */
        for (int j = 0; j < nrhs_val; j++) {{
            {cx} *bj = &b[j*ldb_val];
            for (int k = 0; k < n_val; k++) {{
                int kstart = k*(2*n_val-k-1)/2;
                {fp} diag = __real__(ap[kstart]);
                __real__(bj[k]) /= diag;
                __imag__(bj[k]) /= diag;
                for (int i = k+1; i < n_val; i++) {{
                    {fp} lr = __real__(ap[kstart + (i-k)]);
                    {fp} li = __imag__(ap[kstart + (i-k)]);
                    {fp} xr = __real__(bj[k]), xi = __imag__(bj[k]);
                    __real__(bj[i]) -= lr*xr - li*xi;
                    __imag__(bj[i]) -= lr*xi + li*xr;
                }}
            }}
        }}
        /* L^H * X = Y */
        for (int j = 0; j < nrhs_val; j++) {{
            {cx} *bj = &b[j*ldb_val];
            for (int k = n_val-1; k >= 0; k--) {{
                int kstart = k*(2*n_val-k-1)/2;
                for (int i = k+1; i < n_val; i++) {{
                    /* conj(L[i,k]) */
                    {fp} lr =  __real__(ap[kstart + (i-k)]);
                    {fp} li = -__imag__(ap[kstart + (i-k)]);
                    {fp} xr = __real__(bj[i]), xi = __imag__(bj[i]);
                    __real__(bj[k]) -= lr*xr - li*xi;
                    __imag__(bj[k]) -= lr*xi + li*xr;
                }}
                {fp} diag = __real__(ap[kstart]);
                __real__(bj[k]) /= diag;
                __imag__(bj[k]) /= diag;
            }}
        }}
    }}
}}

FBR_EXPORT void {nm}(const char *uplo, const int *n, const int *nrhs,
    const {cx} *ap, {cx} *b, const int *ldb, int *info) {{
    {nm}_(uplo, n, nrhs, ap, b, ldb, info);
}}
"""

# ================================================================
# Generate all files
# ================================================================
files = {
    'dpbtrf.c': pbchol_lower_real('double', 'sqrt', 'd', 'dpbtrf'),
    'dpbtrs.c': pbsolve_lower_real('double', 'dpbtrs'),
    'spbtrf.c': pbchol_lower_real('float', 'sqrtf', 's', 'spbtrf'),
    'spbtrs.c': pbsolve_lower_real('float', 'spbtrs'),
    'cpbtrf.c': pbchol_lower_complex('float', 'float _Complex', 'sqrtf', 'cpbtrf'),
    'cpbtrs.c': pbsolve_lower_complex('float', 'float _Complex', 'cpbtrs'),
    'zpbtrf.c': pbchol_lower_complex('double', 'double _Complex', 'sqrt', 'zpbtrf'),
    'zpbtrs.c': pbsolve_lower_complex('double', 'double _Complex', 'zpbtrs'),
    'dpptrf.c': pptrf_real('double', 'sqrt', 'dpptrf'),
    'dpptrs.c': pptrs_real('double', 'dpptrs'),
    'spptrf.c': pptrf_real('float', 'sqrtf', 'spptrf'),
    'spptrs.c': pptrs_real('float', 'spptrs'),
    'cpptrf.c': pptrf_complex('float', 'float _Complex', 'sqrtf', 'cpptrf'),
    'cpptrs.c': pptrs_complex('float', 'float _Complex', 'cpptrs'),
    'zpptrf.c': pptrf_complex('double', 'double _Complex', 'sqrt', 'zpptrf'),
    'zpptrs.c': pptrs_complex('double', 'double _Complex', 'zpptrs'),
}

written = 0
for fname, content in files.items():
    fpath = os.path.join(COMP, fname)
    with open(fpath, 'w', newline='\n') as f:
        f.write(content)
    written += 1
    print(f"Written: {fname}")

print(f"\nAll {written} files written successfully")
