"""
Batch 4: dpptri, spptri, cpptri, zpptri
  Invert symmetric/Hermitian positive-definite matrix given its Cholesky factor
  in packed storage. Uses pptrf output.
"""
import os

BASE = r"c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference"
COMP = os.path.join(BASE, "src", "lapack", "computational")

def pptri_real(fp, sqrt_fn, nm):
    return f"""#include <blas_reference.h>

/* {nm.upper()}_ - Compute inverse of symmetric positive-definite packed matrix using pptrf factor */
/* Upper packed: AP[j*(j+1)/2 + i] = U[i,j] for i<=j */
/* Lower packed: AP[j*(2n-j-1)/2 + (i-j)] = L[i,j] for i>=j */
LAPACK_KERNEL FBR_EXPORT void {nm}_(const char *uplo, const int *n, {fp} *ap, int *info) {{
    int n_val = *n;
    int is_lower = (uplo[0] == 'L' || uplo[0] == 'l');
    *info = 0;
    if (n_val < 0) {{ *info = -2; return; }}
    if (n_val == 0) return;

    if (!is_lower) {{
        /* ---- Upper form: A = U^T * U ---- */

        /* Step 1: Invert U in-place (right-to-left columns, top-down rows) */
        for (int j = n_val-1; j >= 0; j--) {{
            int jj = j*(j+1)/2 + j;
            {fp} ujj = ap[jj];
            if (ujj == ({fp})0) {{ *info = j+1; return; }}
            ap[jj] = ({fp})1 / ujj;
            for (int i = j-1; i >= 0; i--) {{
                int ii = i*(i+1)/2 + i;
                /* U^-1[i,j] = -(1/U[i,i]) * (U[i,j]*U^-1[j,j] + sum_{{k=i+1}}^{{j-1}} U[i,k]*U^-1[k,j]) */
                {fp} s = ap[j*(j+1)/2 + i] * ap[jj];  /* k=j term */
                for (int k = i+1; k < j; k++) {{
                    /* U[i,k] = AP[k*(k+1)/2+i] (original, col k < j not yet inverted) */
                    /* U^-1[k,j] = AP[j*(j+1)/2+k] (already computed, row k > i, bottom-up) */
                    s += ap[k*(k+1)/2 + i] * ap[j*(j+1)/2 + k];
                }}
                ap[j*(j+1)/2 + i] = -s / ap[ii];  /* ap[ii]=original U[i,i], col i<j not inverted */
            }}
        }}

        /* Step 2: Form A^-1 = U^-1 * U^-T (left-to-right columns, top-down rows) */
        for (int j = 0; j < n_val; j++) {{
            int jj = j*(j+1)/2 + j;
            for (int i = 0; i <= j; i++) {{
                /* A^-1[i,j] = sum_{{k=j}}^{{n-1}} U^-1[i,k] * U^-1[j,k] */
                {fp} s = 0;
                for (int k = j; k < n_val; k++) {{
                    /* U^-1[i,k] = AP[k*(k+1)/2+i] (col k>=j: not yet overwritten for k>j; k=j uses ap[j*(j+1)/2+i]) */
                    /* U^-1[j,k] = AP[k*(k+1)/2+j] */
                    s += ap[k*(k+1)/2 + i] * ap[k*(k+1)/2 + j];
                }}
                ap[j*(j+1)/2 + i] = s;
            }}
        }}
    }} else {{
        /* ---- Lower form: A = L * L^T ---- */

        /* Step 1: Invert L in-place (left-to-right columns, bottom-up rows) */
        for (int j = 0; j < n_val; j++) {{
            int jstart = j*(2*n_val-j-1)/2;
            {fp} ljj = ap[jstart];
            if (ljj == ({fp})0) {{ *info = j+1; return; }}
            ap[jstart] = ({fp})1 / ljj;
            for (int i = n_val-1; i > j; i--) {{
                /* L^-1[i,j] = -(1/L[i,i]) * (L[i,j]*L^-1[j,j] + sum_{{k=j+1}}^{{i-1}} L[i,k]*L^-1[k,j]) */
                {fp} s = ap[jstart] * ap[jstart + (i-j)];  /* k=j term: L^-1[j,j]*L[i,j] */
                for (int k = j+1; k < i; k++) {{
                    int kstart = k*(2*n_val-k-1)/2;
                    /* L[i,k] = AP[kstart+(i-k)] (original, col k>j not yet inverted) */
                    /* L^-1[k,j] = AP[jstart+(k-j)] (computed, row k<i, bottom-up) */
                    s += ap[kstart + (i-k)] * ap[jstart + (k-j)];
                }}
                int istart = i*(2*n_val-i-1)/2;
                ap[jstart + (i-j)] = -s / ap[istart];  /* divide by L[i,i] (original, col i>j) */
            }}
        }}

        /* Step 2: Form A^-1 = L^-T * L^-1 (right-to-left columns, top-down rows) */
        for (int j = n_val-1; j >= 0; j--) {{
            int jstart = j*(2*n_val-j-1)/2;
            for (int i = j; i < n_val; i++) {{
                /* A^-1[i,j] = sum_{{k=i}}^{{n-1}} L^-1[k,i] * L^-1[k,j] */
                int istart = i*(2*n_val-i-1)/2;
                {fp} s = 0;
                for (int k = i; k < n_val; k++) {{
                    /* L^-1[k,i] = AP[istart+(k-i)] (col i>j: not yet overwritten) */
                    /* L^-1[k,j] = AP[jstart+(k-j)] (col j, rows k>=i not yet overwritten, top-down) */
                    s += ap[istart + (k-i)] * ap[jstart + (k-j)];
                }}
                ap[jstart + (i-j)] = s;
            }}
        }}
    }}
}}

FBR_EXPORT void {nm}(const char *uplo, const int *n, {fp} *ap, int *info) {{
    {nm}_(uplo, n, ap, info);
}}
"""

def pptri_complex(fp, cx, nm):
    return f"""#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* {nm.upper()}_ - Compute inverse of Hermitian positive-definite packed matrix using pptrf factor */
LAPACK_KERNEL FBR_EXPORT void {nm}_(const char *uplo, const int *n, {cx} *ap, int *info) {{
    int n_val = *n;
    int is_lower = (uplo[0] == 'L' || uplo[0] == 'l');
    *info = 0;
    if (n_val < 0) {{ *info = -2; return; }}
    if (n_val == 0) return;

    if (!is_lower) {{
        /* ---- Upper form: A = U^H * U, diagonal of U is real ---- */

        /* Step 1: Invert U in-place (right-to-left, top-down within each column) */
        for (int j = n_val-1; j >= 0; j--) {{
            int jj = j*(j+1)/2 + j;
            {fp} ujj = __real__(ap[jj]);  /* strictly real */
            if (ujj == ({fp})0) {{ *info = j+1; return; }}
            __real__(ap[jj]) = ({fp})1 / ujj;
            __imag__(ap[jj]) = ({fp})0;
            for (int i = j-1; i >= 0; i--) {{
                int ii = i*(i+1)/2 + i;
                /* U^-1[i,j] = -(1/U[i,i]) * (U[i,j]*U^-1[j,j] + sum_{{k=i+1}}^{{j-1}} U[i,k]*U^-1[k,j]) */
                {fp} sr = __real__(ap[j*(j+1)/2+i]) * __real__(ap[jj]);   /* k=j */
                {fp} si = __imag__(ap[j*(j+1)/2+i]) * __real__(ap[jj]);
                for (int k = i+1; k < j; k++) {{
                    {fp} ukir = __real__(ap[k*(k+1)/2+i]), ukii = __imag__(ap[k*(k+1)/2+i]);
                    {fp} invkjr = __real__(ap[j*(j+1)/2+k]), invkji = __imag__(ap[j*(j+1)/2+k]);
                    sr += ukir*invkjr - ukii*invkji;
                    si += ukir*invkji + ukii*invkjr;
                }}
                {fp} inv_uii = ({fp})1 / __real__(ap[ii]);
                __real__(ap[j*(j+1)/2+i]) = -sr * inv_uii;
                __imag__(ap[j*(j+1)/2+i]) = -si * inv_uii;
            }}
        }}

        /* Step 2: Form A^-1 = U^-1 * U^-H (left-to-right, top-down) */
        for (int j = 0; j < n_val; j++) {{
            for (int i = 0; i <= j; i++) {{
                /* A^-1[i,j] = sum_{{k=j}}^{{n-1}} U^-1[i,k] * conj(U^-1[j,k]) */
                {fp} sr = 0, si = 0;
                for (int k = j; k < n_val; k++) {{
                    {fp} uikr = __real__(ap[k*(k+1)/2+i]), uiki = __imag__(ap[k*(k+1)/2+i]);
                    {fp} ujkr = __real__(ap[k*(k+1)/2+j]), ujki = __imag__(ap[k*(k+1)/2+j]);
                    /* U^-1[i,k] * conj(U^-1[j,k]) */
                    sr += uikr*ujkr + uiki*ujki;
                    si += uiki*ujkr - uikr*ujki;
                }}
                __real__(ap[j*(j+1)/2+i]) = sr;
                __imag__(ap[j*(j+1)/2+i]) = si;
            }}
            /* Diagonal must be real */
            __imag__(ap[j*(j+1)/2+j]) = ({fp})0;
        }}
    }} else {{
        /* ---- Lower form: A = L * L^H, diagonal of L is real ---- */

        /* Step 1: Invert L in-place (left-to-right, bottom-up within each column) */
        for (int j = 0; j < n_val; j++) {{
            int jstart = j*(2*n_val-j-1)/2;
            {fp} ljj = __real__(ap[jstart]);
            if (ljj == ({fp})0) {{ *info = j+1; return; }}
            __real__(ap[jstart]) = ({fp})1 / ljj;
            __imag__(ap[jstart]) = ({fp})0;
            for (int i = n_val-1; i > j; i--) {{
                /* L^-1[i,j] = -(1/L[i,i]) * (L^-1[j,j]*L[i,j] + sum_{{k=j+1}}^{{i-1}} L[i,k]*L^-1[k,j]) */
                {fp} sr = __real__(ap[jstart]) * __real__(ap[jstart+(i-j)]);
                {fp} si = __real__(ap[jstart]) * __imag__(ap[jstart+(i-j)]);
                for (int k = j+1; k < i; k++) {{
                    int kstart = k*(2*n_val-k-1)/2;
                    {fp} likr = __real__(ap[kstart+(i-k)]), liki = __imag__(ap[kstart+(i-k)]);
                    {fp} invkjr = __real__(ap[jstart+(k-j)]), invkji = __imag__(ap[jstart+(k-j)]);
                    sr += likr*invkjr - liki*invkji;
                    si += likr*invkji + liki*invkjr;
                }}
                int istart = i*(2*n_val-i-1)/2;
                {fp} inv_lii = ({fp})1 / __real__(ap[istart]);
                __real__(ap[jstart+(i-j)]) = -sr * inv_lii;
                __imag__(ap[jstart+(i-j)]) = -si * inv_lii;
            }}
        }}

        /* Step 2: Form A^-1 = L^-H * L^-1 (right-to-left, top-down) */
        for (int j = n_val-1; j >= 0; j--) {{
            int jstart = j*(2*n_val-j-1)/2;
            for (int i = j; i < n_val; i++) {{
                /* A^-1[i,j] = sum_{{k=i}}^{{n-1}} conj(L^-1[k,i]) * L^-1[k,j] */
                int istart = i*(2*n_val-i-1)/2;
                {fp} sr = 0, si = 0;
                for (int k = i; k < n_val; k++) {{
                    {fp} litkr =  __real__(ap[istart+(k-i)]);
                    {fp} litki = -__imag__(ap[istart+(k-i)]);   /* conj */
                    {fp} lkjr  =  __real__(ap[jstart+(k-j)]);
                    {fp} lkji  =  __imag__(ap[jstart+(k-j)]);
                    sr += litkr*lkjr - litki*lkji;
                    si += litkr*lkji + litki*lkjr;
                }}
                __real__(ap[jstart+(i-j)]) = sr;
                __imag__(ap[jstart+(i-j)]) = si;
            }}
            /* Diagonal must be real */
            __imag__(ap[jstart]) = ({fp})0;
        }}
    }}
}}

FBR_EXPORT void {nm}(const char *uplo, const int *n, {cx} *ap, int *info) {{
    {nm}_(uplo, n, ap, info);
}}
"""

files = {
    'dpptri.c': pptri_real('double', 'sqrt', 'dpptri'),
    'spptri.c': pptri_real('float', 'sqrtf', 'spptri'),
    'cpptri.c': pptri_complex('float', 'float _Complex', 'cpptri'),
    'zpptri.c': pptri_complex('double', 'double _Complex', 'zpptri'),
}

written = 0
for fname, content in files.items():
    fpath = os.path.join(COMP, fname)
    with open(fpath, 'w', newline='\n') as f:
        f.write(content)
    written += 1
    print(f"Written: {fname}")

print(f"\nAll {written} files written successfully")
