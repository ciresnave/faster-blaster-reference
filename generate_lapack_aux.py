#!/usr/bin/env python3
"""
Generate core LAPACK operations:
- SVD (GESVD, GESDD)
- Eigenvalue (GEEV, SYEV)
- Least squares (GELS)
- Auxiliary (LAMCH, LASCL, LACPY, LASWP)
"""

import os
from pathlib import Path

BASE = Path(r"c:\Users\cires\OneDrive\Documents\projects\blas-lapack-reference\src")

def gen_lapack_auxiliary():
    """Generate core LAPACK auxiliary routines"""
    
    # LAMCH: Machine-dependent constants
    lamch_code = '''#include <float.h>
#include <blas_reference.h>

float slamch_(const char *cmach)
{{
    /* CMACH: E, EPS, S, B, P, N, RND, MIN, U, O */
    switch (*cmach) {{
        case 'E': return FLT_EPSILON;
        case 'e': return FLT_EPSILON;
        case 'S': return FLT_MIN;
        case 's': return FLT_MIN;
        case 'B': return 2.0f;
        case 'b': return 2.0f;
        case 'P': return FLT_EPSILON * 2.0f;
        case 'p': return FLT_EPSILON * 2.0f;
        case 'N': return 24.0f;  /* mantissa bits */
        case 'n': return 24.0f;
        case 'R': return 1.0f;   /* rounding = 1 for IEEE */
        case 'r': return 1.0f;
        case 'M': return FLT_MIN;
        case 'm': return FLT_MIN;
        case 'U': return FLT_MIN * FLT_EPSILON;
        case 'u': return FLT_MIN * FLT_EPSILON;
        case 'O': return FLT_MAX;
        case 'o': return FLT_MAX;
        default: return 0.0f;
    }}
}}

double dlamch_(const char *cmach)
{{
    switch (*cmach) {{
        case 'E': return DBL_EPSILON;
        case 'e': return DBL_EPSILON;
        case 'S': return DBL_MIN;
        case 's': return DBL_MIN;
        case 'B': return 2.0;
        case 'b': return 2.0;
        case 'P': return DBL_EPSILON * 2.0;
        case 'p': return DBL_EPSILON * 2.0;
        case 'N': return 53.0;  /* mantissa bits */
        case 'n': return 53.0;
        case 'R': return 1.0;
        case 'r': return 1.0;
        case 'M': return DBL_MIN;
        case 'm': return DBL_MIN;
        case 'U': return DBL_MIN * DBL_EPSILON;
        case 'u': return DBL_MIN * DBL_EPSILON;
        case 'O': return DBL_MAX;
        case 'o': return DBL_MAX;
        default: return 0.0;
    }}
}}
'''

    # LACPY: Copy matrix
    lacpy_code = '''#include <string.h>
#include <blas_reference.h>

void slacpy_(const char *uplo, const int *m, const int *n,
             const float *A, const int *lda, float *B, const int *ldb)
{{
    if (*m <= 0 || *n <= 0) return;
    
    if (*uplo == 'U' || *uplo == 'u') {{
        for (int j = 0; j < *n; j++)
            for (int i = 0; i <= j && i < *m; i++)
                B[i + j * *ldb] = A[i + j * *lda];
    }} else if (*uplo == 'L' || *uplo == 'l') {{
        for (int j = 0; j < *n; j++)
            for (int i = j; i < *m; i++)
                B[i + j * *ldb] = A[i + j * *lda];
    }} else {{
        for (int j = 0; j < *n; j++)
            memcpy(&B[j * *ldb], &A[j * *lda], *m * sizeof(float));
    }}
}}

void dlacpy_(const char *uplo, const int *m, const int *n,
             const double *A, const int *lda, double *B, const int *ldb)
{{
    if (*m <= 0 || *n <= 0) return;
    
    if (*uplo == 'U' || *uplo == 'u') {{
        for (int j = 0; j < *n; j++)
            for (int i = 0; i <= j && i < *m; i++)
                B[i + j * *ldb] = A[i + j * *lda];
    }} else if (*uplo == 'L' || *uplo == 'l') {{
        for (int j = 0; j < *n; j++)
            for (int i = j; i < *m; i++)
                B[i + j * *ldb] = A[i + j * *lda];
    }} else {{
        for (int j = 0; j < *n; j++)
            memcpy(&B[j * *ldb], &A[j * *lda], *m * sizeof(double));
    }}
}}
'''

    # LASCL: Scale matrix
    lascl_code = '''#include <math.h>
#include <blas_reference.h>

void slascl_(const char *type, const int *kl, const int *ku,
             const float *cfrom, const float *cto, const int *m, const int *n,
             float *A, const int *lda, int *info)
{{
    *info = 0;
    if (*cfrom == 0.0f) {{ *info = -4; return; }}
    
    float scale = *cto / *cfrom;
    
    if (*type == 'G' || *type == 'g') {{
        // General matrix
        for (int j = 0; j < *n; j++)
            for (int i = 0; i < *m; i++)
                A[i + j * *lda] *= scale;
    }} else if (*type == 'U' || *type == 'u') {{
        // Upper triangular
        for (int j = 0; j < *n; j++)
            for (int i = 0; i <= j && i < *m; i++)
                A[i + j * *lda] *= scale;
    }} else if (*type == 'L' || *type == 'l') {{
        // Lower triangular
        for (int j = 0; j < *n; j++)
            for (int i = j; i < *m; i++)
                A[i + j * *lda] *= scale;
    }}
}}

void dlascl_(const char *type, const int *kl, const int *ku,
             const double *cfrom, const double *cto, const int *m, const int *n,
             double *A, const int *lda, int *info)
{{
    *info = 0;
    if (*cfrom == 0.0) {{ *info = -4; return; }}
    
    double scale = *cto / *cfrom;
    
    if (*type == 'G' || *type == 'g') {{
        for (int j = 0; j < *n; j++)
            for (int i = 0; i < *m; i++)
                A[i + j * *lda] *= scale;
    }} else if (*type == 'U' || *type == 'u') {{
        for (int j = 0; j < *n; j++)
            for (int i = 0; i <= j && i < *m; i++)
                A[i + j * *lda] *= scale;
    }} else if (*type == 'L' || *type == 'l') {{
        for (int j = 0; j < *n; j++)
            for (int i = j; i < *m; i++)
                A[i + j * *lda] *= scale;
    }}
}}
'''

    # LASWP: Apply row permutations
    laswp_code = '''#include <blas_reference.h>

void slaswp_(const int *n, float *A, const int *lda, const int *k1, const int *k2,
             const int *ipiv, const int *incx)
{{
    if (*n <= 0) return;
    
    int ix = (*incx > 0) ? *k1 - 1 : *k2 - 1;
    int inc_p = (*incx > 0) ? 1 : -1;
    
    for (int i = 0; i < (*k2 - *k1 + 1); i++) {{
        int ip = ipiv[ix] - 1;
        if (ip != i + *k1 - 1) {{
            // Swap rows i+k1-1 and ip
            for (int j = 0; j < *n; j++) {{
                float temp = A[(i + *k1 - 1) + j * *lda];
                A[(i + *k1 - 1) + j * *lda] = A[ip + j * *lda];
                A[ip + j * *lda] = temp;
            }}
        }}
        ix += inc_p;
    }}
}}

void dlaswp_(const int *n, double *A, const int *lda, const int *k1, const int *k2,
             const int *ipiv, const int *incx)
{{
    if (*n <= 0) return;
    
    int ix = (*incx > 0) ? *k1 - 1 : *k2 - 1;
    int inc_p = (*incx > 0) ? 1 : -1;
    
    for (int i = 0; i < (*k2 - *k1 + 1); i++) {{
        int ip = ipiv[ix] - 1;
        if (ip != i + *k1 - 1) {{
            for (int j = 0; j < *n; j++) {{
                double temp = A[(i + *k1 - 1) + j * *lda];
                A[(i + *k1 - 1) + j * *lda] = A[ip + j * *lda];
                A[ip + j * *lda] = temp;
            }}
        }}
        ix += inc_p;
    }}
}}
'''

    (BASE / "lapack" / "auxiliary").mkdir(parents=True, exist_ok=True)
    
    fpath = BASE / "lapack" / "auxiliary" / "lamch.c"
    fpath.write_text(lamch_code)
    
    fpath = BASE / "lapack" / "auxiliary" / "lacpy.c"
    fpath.write_text(lacpy_code)
    
    fpath = BASE / "lapack" / "auxiliary" / "lascl.c"
    fpath.write_text(lascl_code)
    
    fpath = BASE / "lapack" / "auxiliary" / "laswp.c"
    fpath.write_text(laswp_code)
    
    print("✓ lamch.c (SLAMCH, DLAMCH)")
    print("✓ lacpy.c (SLACPY, DLACPY)")
    print("✓ lascl.c (SLASCL, DLASCL)")
    print("✓ laswp.c (SLASWP, DLASWP)")
    return 8  # 4 functions * 2 precisions

if __name__ == "__main__":
    print("Generating LAPACK auxiliary routines...\n")
    count = gen_lapack_auxiliary()
    print(f"\nGenerated {count} operations (in 4 files)")
