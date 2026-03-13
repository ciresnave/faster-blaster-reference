"""
Batch 5: dtptri, stptri, ctptri, ztptri
  In-place inversion of triangular packed matrix (unit or non-unit diagonal).
  Upper packed: AP[j*(j+1)/2+i] = T[i,j] for i<=j
  Lower packed: AP[j*(2n-j-1)/2+(i-j)] = T[i,j] for i>=j
"""
import os

BASE = r"c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference"
COMP = os.path.join(BASE, "src", "lapack", "computational")
TESTS = os.path.join(BASE, "tests", "lapack_computational")

def tptri_real(fp, nm):
    return f"""#include <blas_reference.h>

/* {nm.upper()}_ - In-place inversion of {fp}-precision triangular packed matrix */
/* Upper packed: AP[j*(j+1)/2+i] = T[i,j] for i<=j */
/* Lower packed: AP[j*(2n-j-1)/2+(i-j)] = T[i,j] for i>=j */
LAPACK_KERNEL FBR_EXPORT void {nm}_(const char *uplo, const char *diag,
    const int *n, {fp} *ap, int *info) {{
    int n_val = *n;
    int is_lower = (uplo[0] == 'L' || uplo[0] == 'l');
    int is_unit  = (diag[0] == 'U' || diag[0] == 'u');
    *info = 0;
    if (n_val < 0) {{ *info = -3; return; }}
    if (n_val == 0) return;

    if (!is_lower) {{
        /* Upper: process columns right to left, rows top-down within each column */
        for (int j = n_val-1; j >= 0; j--) {{
            int jj = j*(j+1)/2 + j;  /* diagonal index */
            {fp} ajj_inv;
            if (!is_unit) {{
                if (ap[jj] == ({fp})0) {{ *info = j+1; return; }}
                ap[jj] = ({fp})1 / ap[jj];
                ajj_inv = ap[jj];
            }} else {{
                ajj_inv = ({fp})1;
            }}
            for (int i = j-1; i >= 0; i--) {{
                int ii = i*(i+1)/2 + i;
                /* T^-1[i,j] = -(1/T[i,i]) * (T[i,j]*T^-1[j,j] + sum_k T[i,k]*T^-1[k,j]) */
                {fp} s = ap[j*(j+1)/2+i] * ajj_inv;  /* k=j term */
                for (int k = i+1; k < j; k++) {{
                    /* AP[k*(k+1)/2+i] = T[i,k] (col k<j, not yet inverted) */
                    /* AP[j*(j+1)/2+k] = T^-1[k,j] (computed, row k>i, bottom-up in col j) */
                    s += ap[k*(k+1)/2+i] * ap[j*(j+1)/2+k];
                }}
                if (!is_unit) {{
                    /* ap[ii] = T^-1[i,i] (col i < j already processed) */
                    ap[j*(j+1)/2+i] = -s * ap[ii];
                }} else {{
                    ap[j*(j+1)/2+i] = -s;
                }}
            }}
        }}
    }} else {{
        /* Lower: process columns left to right, rows bottom-up within each column */
        for (int j = 0; j < n_val; j++) {{
            int jstart = j*(2*n_val-j-1)/2;  /* start of column j */
            {fp} ljj_inv;
            if (!is_unit) {{
                if (ap[jstart] == ({fp})0) {{ *info = j+1; return; }}
                ap[jstart] = ({fp})1 / ap[jstart];
                ljj_inv = ap[jstart];
            }} else {{
                ljj_inv = ({fp})1;
            }}
            for (int i = n_val-1; i > j; i--) {{
                int istart = i*(2*n_val-i-1)/2;
                /* T^-1[i,j] = -(1/T[i,i]) * (T[i,j]*T^-1[j,j] + sum_k T[i,k]*T^-1[k,j]) */
                {fp} s = ap[jstart+(i-j)] * ljj_inv;  /* k=j term */
                for (int k = j+1; k < i; k++) {{
                    int kstart = k*(2*n_val-k-1)/2;
                    /* AP[kstart+(i-k)] = T[i,k] (col k>j, not yet processed) */
                    /* AP[jstart+(k-j)] = T^-1[k,j] (computed, row k<i, bottom-up in col j) */
                    s += ap[kstart+(i-k)] * ap[jstart+(k-j)];
                }}
                if (!is_unit) {{
                    /* AP[istart] = T[i,i] (col i>j, not yet processed -> original) */
                    ap[jstart+(i-j)] = -s / ap[istart];
                }} else {{
                    ap[jstart+(i-j)] = -s;
                }}
            }}
        }}
    }}
}}

FBR_EXPORT void {nm}(const char *uplo, const char *diag, const int *n, {fp} *ap, int *info) {{
    {nm}_(uplo, diag, n, ap, info);
}}
"""

def tptri_complex(fp, cx, nm):
    return f"""#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

/* {nm.upper()}_ - In-place inversion of {fp} complex triangular packed matrix */
LAPACK_KERNEL FBR_EXPORT void {nm}_(const char *uplo, const char *diag,
    const int *n, {cx} *ap, int *info) {{
    int n_val = *n;
    int is_lower = (uplo[0] == 'L' || uplo[0] == 'l');
    int is_unit  = (diag[0] == 'U' || diag[0] == 'u');
    *info = 0;
    if (n_val < 0) {{ *info = -3; return; }}
    if (n_val == 0) return;

    if (!is_lower) {{
        /* Upper: right to left, top-down */
        for (int j = n_val-1; j >= 0; j--) {{
            int jj = j*(j+1)/2 + j;
            {fp} ajj_inv_r, ajj_inv_i;
            if (!is_unit) {{
                {fp} re = __real__(ap[jj]), im = __imag__(ap[jj]);
                {fp} d = re*re + im*im;
                if (d == ({fp})0) {{ *info = j+1; return; }}
                __real__(ap[jj]) =  re / d;
                __imag__(ap[jj]) = -im / d;
                ajj_inv_r = __real__(ap[jj]);
                ajj_inv_i = __imag__(ap[jj]);
            }} else {{
                ajj_inv_r = ({fp})1;  ajj_inv_i = ({fp})0;
            }}
            for (int i = j-1; i >= 0; i--) {{
                int ii = i*(i+1)/2 + i;
                /* T^-1[i,j] using T[i,j]*T^-1[j,j] + sum T[i,k]*T^-1[k,j] */
                {fp} tij_r = __real__(ap[j*(j+1)/2+i]);
                {fp} tij_i = __imag__(ap[j*(j+1)/2+i]);
                {fp} sr = tij_r*ajj_inv_r - tij_i*ajj_inv_i;  /* k=j term */
                {fp} si = tij_r*ajj_inv_i + tij_i*ajj_inv_r;
                for (int k = i+1; k < j; k++) {{
                    {fp} tikr = __real__(ap[k*(k+1)/2+i]), tiki = __imag__(ap[k*(k+1)/2+i]);
                    {fp} invkjr = __real__(ap[j*(j+1)/2+k]), invkji = __imag__(ap[j*(j+1)/2+k]);
                    sr += tikr*invkjr - tiki*invkji;
                    si += tikr*invkji + tiki*invkjr;
                }}
                if (!is_unit) {{
                    {fp} aiir = __real__(ap[ii]), aiii = __imag__(ap[ii]);
                    /* Multiply by T^-1[i,i] */
                    {fp} nr = sr*aiir - si*aiii;
                    {fp} ni = sr*aiii + si*aiir;
                    __real__(ap[j*(j+1)/2+i]) = -nr;
                    __imag__(ap[j*(j+1)/2+i]) = -ni;
                }} else {{
                    __real__(ap[j*(j+1)/2+i]) = -sr;
                    __imag__(ap[j*(j+1)/2+i]) = -si;
                }}
            }}
        }}
    }} else {{
        /* Lower: left to right, bottom-up */
        for (int j = 0; j < n_val; j++) {{
            int jstart = j*(2*n_val-j-1)/2;
            {fp} ljj_inv_r, ljj_inv_i;
            if (!is_unit) {{
                {fp} re = __real__(ap[jstart]), im = __imag__(ap[jstart]);
                {fp} d = re*re + im*im;
                if (d == ({fp})0) {{ *info = j+1; return; }}
                __real__(ap[jstart]) =  re / d;
                __imag__(ap[jstart]) = -im / d;
                ljj_inv_r = __real__(ap[jstart]);
                ljj_inv_i = __imag__(ap[jstart]);
            }} else {{
                ljj_inv_r = ({fp})1;  ljj_inv_i = ({fp})0;
            }}
            for (int i = n_val-1; i > j; i--) {{
                int istart = i*(2*n_val-i-1)/2;
                {fp} tijr = __real__(ap[jstart+(i-j)]);
                {fp} tiji = __imag__(ap[jstart+(i-j)]);
                {fp} sr = tijr*ljj_inv_r - tiji*ljj_inv_i;  /* k=j term */
                {fp} si = tijr*ljj_inv_i + tiji*ljj_inv_r;
                for (int k = j+1; k < i; k++) {{
                    int kstart = k*(2*n_val-k-1)/2;
                    {fp} tikr = __real__(ap[kstart+(i-k)]), tiki = __imag__(ap[kstart+(i-k)]);
                    {fp} invkjr = __real__(ap[jstart+(k-j)]), invkji = __imag__(ap[jstart+(k-j)]);
                    sr += tikr*invkjr - tiki*invkji;
                    si += tikr*invkji + tiki*invkjr;
                }}
                if (!is_unit) {{
                    /* T[i,i] = original diagonal (not yet inverted) */
                    {fp} re = __real__(ap[istart]), im = __imag__(ap[istart]);
                    {fp} d = re*re + im*im;
                    __real__(ap[jstart+(i-j)]) = -(sr*re + si*im) / d;
                    __imag__(ap[jstart+(i-j)]) = -(si*re - sr*im) / d;
                }} else {{
                    __real__(ap[jstart+(i-j)]) = -sr;
                    __imag__(ap[jstart+(i-j)]) = -si;
                }}
            }}
        }}
    }}
}}

FBR_EXPORT void {nm}(const char *uplo, const char *diag, const int *n, {cx} *ap, int *info) {{
    {nm}_(uplo, diag, n, ap, info);
}}
"""

# ================================================================
# Test file fix (for ctptri/ztptri with wrong extern declarations)
# ================================================================
def make_tptri_test(funcname, fp, cx_type):
    if cx_type:
        ap_type = cx_type
        ap_literal = "NULL"  # n=0, no AP needed
    else:
        ap_type = fp
        ap_literal = "NULL"
    
    return f"""/* Test for {funcname}_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void {funcname}_(const char *uplo, const char *diag, const int *n, {ap_type} *ap, int *info);

static void test_{funcname}_basic(void) {{
    TEST_SUITE("{funcname}_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {{
    char uplo = 'U';
    char diag = 'N';
    int n = 0;
    int info = 0;
        {funcname}_(&uplo, &diag, &n, {ap_literal}, &info);
    ASSERT_EQ_INT(info, 0, "{funcname}_ n=0 info");
    }}
}}

int main(void) {{
    srand(42);
    test_{funcname}_basic();
    print_test_summary("{funcname}_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}}
"""

files = {
    'dtptri.c': tptri_real('double', 'dtptri'),
    'stptri.c': tptri_real('float', 'stptri'),
    'ctptri.c': tptri_complex('float', 'float _Complex', 'ctptri'),
    'ztptri.c': tptri_complex('double', 'double _Complex', 'ztptri'),
}

written = 0
for fname, content in files.items():
    fpath = os.path.join(COMP, fname)
    with open(fpath, 'w', newline='\n') as f:
        f.write(content)
    written += 1
    print(f"Written: src/{fname}")

# Fix test files for ctptri and ztptri (have wrong extern declarations)
tests_to_fix = {
    'test_ctptri_basic.c': make_tptri_test('ctptri', 'float', 'float _Complex'),
    'test_ztptri_basic.c': make_tptri_test('ztptri', 'double', 'double _Complex'),
}
for fname, content in tests_to_fix.items():
    fpath = os.path.join(TESTS, fname)
    with open(fpath, 'w', newline='\n') as f:
        f.write(content)
    written += 1
    print(f"Written: tests/{fname}")

print(f"\nAll {written} files written successfully")
