#!/usr/bin/env python3
"""Generate Level 3 Hermitian BLAS operations"""

import os
from pathlib import Path

BASE = Path(r"c:\Users\cires\OneDrive\Documents\projects\blas-lapack-reference\src")

def gen_level3_hermitian():
    """Generate HEMM, HERK, HER2K"""
    
    # HEMM: Hermitian matrix-matrix multiply
    hemm_code = '''#include <blas_reference.h>

void {name}_(const char *side, const char *uplo, const int *m, const int *n,
             const {ctype} *alpha, const {ctype} *A, const int *lda,
             const {ctype} *B, const int *ldb,
             const {ctype} *beta, {ctype} *C, const int *ldc)
{{
    if (*m <= 0 || *n <= 0) return;
    
    // C = beta * C
    if (*beta == 0.0) {{
        for (int j = 0; j < *n; j++)
            for (int i = 0; i < *m; i++)
                C[i + j * *ldc] = 0.0 + 0.0 * I;
    }} else if (*beta != 1.0) {{
        for (int j = 0; j < *n; j++)
            for (int i = 0; i < *m; i++)
                C[i + j * *ldc] *= *beta;
    }}
    
    // C += alpha * A * B (side=L) or C += alpha * B * A (side=R)
    if (*side == 'L' || *side == 'l') {{
        // A is m×m Hermitian, B and C are m×n
        for (int j = 0; j < *n; j++) {{
            for (int i = 0; i < *m; i++) {{
                {ctype} sum = 0.0 + 0.0 * I;
                
                // Lower triangle + diagonal
                for (int k = i; k < *m; k++)
                    sum += A[k + i * *lda] * B[k + j * *ldb];
                // Upper triangle (conjugate)
                for (int k = 0; k < i; k++)
                    sum += {conj}(A[i + k * *lda]) * B[k + j * *ldb];
                
                C[i + j * *ldc] += *alpha * sum;
            }}
        }}
    }} else {{
        // A is n×n Hermitian, B and C are m×n
        for (int j = 0; j < *n; j++) {{
            for (int i = 0; i < *m; i++) {{
                {ctype} sum = 0.0 + 0.0 * I;
                for (int k = 0; k < *n; k++) {{
                    sum += B[i + k * *ldb] * A[k + j * *lda];
                }}
                C[i + j * *ldc] += *alpha * sum;
            }}
        }}
    }}
}}
'''
    
    # HERK: Hermitian rank-k update
    herk_code = '''#include <math.h>
#include <blas_reference.h>

void {name}_(const char *uplo, const char *trans, const int *n, const int *k,
             const {rtype} *alpha, const {ctype} *A, const int *lda,
             const {rtype} *beta, {ctype} *C, const int *ldc)
{{
    if (*n <= 0) return;
    
    // C = beta * C
    if (*beta == 0.0) {{
        for (int j = 0; j < *n; j++)
            for (int i = 0; i < *n; i++)
                if ((*uplo == 'U' && i <= j) || (*uplo == 'L' && i >= j))
                    C[i + j * *ldc] = 0.0 + 0.0 * I;
    }} else if (*beta != 1.0) {{
        for (int j = 0; j < *n; j++)
            for (int i = 0; i < *n; i++)
                if ((*uplo == 'U' && i <= j) || (*uplo == 'L' && i >= j))
                    C[i + j * *ldc] *= *beta;
    }}
    
    // C += alpha * A * conj(A)^T or alpha * conj(A)^T * A
    if (*trans == 'N' || *trans == 'n') {{
        // C = alpha * A * conj(A)^T + C (n×k times k×n)
        for (int j = 0; j < *n; j++) {{
            for (int i = 0; i < *n; i++) {{
                if ((*uplo == 'U' && i > j) || (*uplo == 'L' && i < j)) continue;
                
                {ctype} sum = 0.0 + 0.0 * I;
                for (int kk = 0; kk < *k; kk++)
                    sum += A[i + kk * *lda] * {conj}(A[j + kk * *lda]);
                
                if (i == j)
                    C[i + j * *ldc] += *alpha * sum;  // Real part only
                else
                    C[i + j * *ldc] += *alpha * sum;
            }}
        }}
    }} else {{
        // C = alpha * conj(A)^T * A + C (k×n times n×k)
        for (int j = 0; j < *n; j++) {{
            for (int i = 0; i < *n; i++) {{
                if ((*uplo == 'U' && i > j) || (*uplo == 'L' && i < j)) continue;
                
                {ctype} sum = 0.0 + 0.0 * I;
                for (int kk = 0; kk < *k; kk++)
                    sum += {conj}(A[kk + i * *lda]) * A[kk + j * *lda];
                
                if (i == j)
                    C[i + j * *ldc] += *alpha * sum;
                else
                    C[i + j * *ldc] += *alpha * sum;
            }}
        }}
    }}
}}
'''

    # HER2K: Hermitian rank-2k update
    her2k_code = '''#include <math.h>
#include <blas_reference.h>

void {name}_(const char *uplo, const char *trans, const int *n, const int *k,
             const {ctype} *alpha, const {ctype} *A, const int *lda,
             const {ctype} *B, const int *ldb,
             const {rtype} *beta, {ctype} *C, const int *ldc)
{{
    if (*n <= 0) return;
    
    // C = beta * C
    if (*beta == 0.0) {{
        for (int j = 0; j < *n; j++)
            for (int i = 0; i < *n; i++)
                if ((*uplo == 'U' && i <= j) || (*uplo == 'L' && i >= j))
                    C[i + j * *ldc] = 0.0 + 0.0 * I;
    }} else if (*beta != 1.0) {{
        for (int j = 0; j < *n; j++)
            for (int i = 0; i < *n; i++)
                if ((*uplo == 'U' && i <= j) || (*uplo == 'L' && i >= j))
                    C[i + j * *ldc] *= *beta;
    }}
    
    // C = alpha * A * conj(B)^T + conj(alpha) * B * conj(A)^T + C
    if (*trans == 'N' || *trans == 'n') {{
        for (int j = 0; j < *n; j++) {{
            for (int i = 0; i < *n; i++) {{
                if ((*uplo == 'U' && i > j) || (*uplo == 'L' && i < j)) continue;
                
                {ctype} sum = 0.0 + 0.0 * I;
                for (int kk = 0; kk < *k; kk++) {{
                    sum += A[i + kk * *lda] * {conj}(B[j + kk * *ldb]) +
                           B[i + kk * *ldb] * {conj}(A[j + kk * *lda]);
                }}
                
                C[i + j * *ldc] += *alpha * sum;
            }}
        }}
    }} else {{
        for (int j = 0; j < *n; j++) {{
            for (int i = 0; i < *n; i++) {{
                if ((*uplo == 'U' && i > j) || (*uplo == 'L' && i < j)) continue;
                
                {ctype} sum = 0.0 + 0.0 * I;
                for (int kk = 0; kk < *k; kk++) {{
                    sum += {conj}(A[kk + i * *lda]) * B[kk + j * *ldb] +
                           {conj}(B[kk + i * *ldb]) * A[kk + j * *lda];
                }}
                
                C[i + j * *ldc] += *alpha * sum;
            }}
        }}
    }}
}}
'''
    
    ops = [
        ("chemm", "float _Complex", "float", "conjf"),
        ("zhemm", "double _Complex", "double", "conj"),
        ("cherk", "float _Complex", "float", "conjf"),
        ("zherk", "double _Complex", "double", "conj"),
        ("cher2k", "float _Complex", "float", "conjf"),
        ("zher2k", "double _Complex", "double", "conj"),
    ]
    
    (BASE / "blas" / "level3").mkdir(parents=True, exist_ok=True)
    
    count = 0
    for name, ctype, rtype, conj in ops:
        if "2k" in name:
            code = her2k_code
        elif "k" in name:
            code = herk_code
        else:
            code = hemm_code
        
        code = code.format(name=name, ctype=ctype, rtype=rtype, conj=conj)
        fpath = BASE / "blas" / "level3" / f"{name}.c"
        fpath.write_text(code)
        print(f"✓ {name}.c")
        count += 1
    
    return count

if __name__ == "__main__":
    print("Generating missing BLAS Level 3 operations...\n")
    count = gen_level3_hermitian()
    print(f"\nGenerated {count} Level 3 operations")
