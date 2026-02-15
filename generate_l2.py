#!/usr/bin/env python3
"""
Rapid BLAS/LAPACK reference implementation generator.
Generates all remaining operations from templates.
"""

import os
from pathlib import Path

# Base path for project
BASE = Path(r"c:\Users\cires\OneDrive\Documents\projects\blas-lapack-reference\src")

def gen_level2_her2():
    """Generate HER2 (Hermitian rank-2 update) variants"""
    templates = [
        ("cher2", "float _Complex", "float", "conjf", "crealf", "creal", "conj"),
        ("zher2", "double _Complex", "double", "conj", "creal", "creal", "conj"),
    ]
    
    code_template = '''#include <math.h>
#include <blas_reference.h>

void {name}_(const char *uplo, const int *n, const {complex_type} *alpha,
             const {complex_type} *x, const int *incx,
             const {complex_type} *y, const int *incy,
             {complex_type} *A, const int *lda)
{{
    if (*n <= 0 || *alpha == 0.0) return;
    
    int ix = (*incx > 0) ? 0 : (*n - 1) * (-*incx);
    int iy = (*incy > 0) ? 0 : (*n - 1) * (-*incy);
    
    if (*uplo == 'U' || *uplo == 'u') {{
        // Upper: A = alpha*x*conj(y)^T + conj(alpha)*y*conj(x)^T + A
        for (int j = 0; j < *n; j++) {{
            {complex_type} yj_conj = {conj_func}(y[iy]);
            {complex_type} alpha_conj_yj = {conj_func}(*alpha) * y[iy];
            {complex_type} alpha_xj = *alpha * x[ix];
            
            for (int i = 0; i <= j; i++) {{
                int xi = (*incx > 0) ? i * *incx : i * (-*incx);
                if (i == j) {{
                    // Diagonal: real only
                    A[i + j * *lda] = {real_func}(A[i + j * *lda]) + 
                                     {real_func}(*alpha * x[xi] * yj_conj + 
                                              {conj_func}(*alpha) * y[xi] * {conj_func}(x[ix])) + 0.0 * I;
                }} else {{
                    A[i + j * *lda] += *alpha * x[xi] * yj_conj + 
                                      {conj_func}(*alpha) * y[xi] * {conj_func}(x[ix]);
                }}
            }}
            ix += *incx;
            iy += *incy;
        }}
    }} else {{
        // Lower: same formula
        for (int j = 0; j < *n; j++) {{
            {complex_type} yj_conj = {conj_func}(y[iy]);
            
            for (int i = j; i < *n; i++) {{
                int xi = (*incx > 0) ? i * *incx : i * (-*incx);
                if (i == j) {{
                    A[i + j * *lda] = {real_func}(A[i + j * *lda]) + 
                                     {real_func}(*alpha * x[xi] * yj_conj + 
                                              {conj_func}(*alpha) * y[xi] * {conj_func}(x[ix])) + 0.0 * I;
                }} else {{
                    A[i + j * *lda] += *alpha * x[xi] * yj_conj + 
                                      {conj_func}(*alpha) * y[xi] * {conj_func}(x[ix]);
                }}
            }}
            ix += *incx;
            iy += *incy;
        }}
    }}
}}
'''
    
    for name, ctype, rtype, conj_f, real_f, _, _ in templates:
        code = code_template.format(
            name=name,
            complex_type=ctype,
            real_type=rtype,
            conj_func=conj_f,
            real_func=real_f
        )
        fpath = BASE / "blas" / "level2" / f"{name}.c"
        fpath.write_text(code)
        print(f"✓ {name}.c")

def gen_level2_geru_gerc():
    """Generate GERU/GERC (general rank-1 update unconjugated/conjugated)"""
    templates = [
        ("cgeru", "float _Complex", "conjf"),
        ("zgeru", "double _Complex", "conj"),
        ("cgerc", "float _Complex", "conjf"),
        ("zgerc", "double _Complex", "conj"),
    ]
    
    code_template = '''#include <math.h>
#include <blas_reference.h>

void {name}_(const int *m, const int *n, const {complex_type} *alpha,
             const {complex_type} *x, const int *incx,
             const {complex_type} *y, const int *incy,
             {complex_type} *A, const int *lda)
{{
    if (*m <= 0 || *n <= 0 || *alpha == 0.0) return;
    
    int ix = (*incx > 0) ? 0 : (*m - 1) * (-*incx);
    int iy = (*incy > 0) ? 0 : (*n - 1) * (-*incy);
    
    for (int j = 0; j < *n; j++) {{
        {complex_type} yj = y[iy];
        if ({conj_type}) yj = {conj_func}(yj);
        
        ix = (*incx > 0) ? 0 : (*m - 1) * (-*incx);
        for (int i = 0; i < *m; i++) {{
            A[i + j * *lda] += *alpha * x[ix] * yj;
            ix += *incx;
        }}
        iy += *incy;
    }}
}}
'''
    
    for name, ctype, conj_f in templates:
        conj_type = "1" if "gerc" in name else "0"  # C=conjugated, U=unconjugated
        code = code_template.format(
            name=name,
            complex_type=ctype,
            conj_func=conj_f,
            conj_type=conj_type
        )
        fpath = BASE / "blas" / "level2" / f"{name}.c"
        fpath.write_text(code)
        print(f"✓ {name}.c")

def gen_level2_hemv():
    """Generate HEMV (Hermitian matrix-vector multiply)"""
    templates = [
        ("chemv", "float _Complex", "conjf", "crealf"),
        ("zhemv", "double _Complex", "conj", "creal"),
    ]
    
    code_template = '''#include <math.h>
#include <blas_reference.h>

void {name}_(const char *uplo, const int *n, const {complex_type} *alpha,
             const {complex_type} *A, const int *lda,
             const {complex_type} *x, const int *incx,
             const {complex_type} *beta, {complex_type} *y, const int *incy)
{{
    if (*n <= 0) return;
    
    // y = beta * y
    if (*beta == 0.0) {{
        int iy = (*incy > 0) ? 0 : (*n - 1) * (-*incy);
        for (int i = 0; i < *n; i++) {{
            y[iy] = 0.0 + 0.0 * I;
            iy += *incy;
        }}
    }} else if (*beta != 1.0) {{
        int iy = (*incy > 0) ? 0 : (*n - 1) * (-*incy);
        for (int i = 0; i < *n; i++) {{
            y[iy] *= *beta;
            iy += *incy;
        }}
    }}
    
    // y += alpha * A * x
    int ix = (*incx > 0) ? 0 : (*n - 1) * (-*incx);
    
    if (*uplo == 'U' || *uplo == 'u') {{
        // Upper: process columns
        for (int j = 0; j < *n; j++) {{
            {complex_type} xj = x[(*incx > 0) ? j * *incx : j * (-*incx)];
            {complex_type} tmp = 0.0 + 0.0 * I;
            
            // Upper triangle
            for (int i = 0; i <= j; i++) {{
                tmp += A[i + j * *lda] * x[(*incx > 0) ? i * *incx : i * (-*incx)];
            }}
            // Diagonal accumulation
            int iy = (*incy > 0) ? 0 : (*n - 1) * (-*incy);
            for (int i = 0; i < j; i++) {{
                y[iy] += *alpha * {conj_func}(A[i + j * *lda]) * xj;
                iy += *incy;
            }}
            iy = (*incy > 0) ? j * *incy : j * (-*incy);
            y[iy] += *alpha * tmp;
        }}
    }} else {{
        // Lower: process columns
        for (int j = 0; j < *n; j++) {{
            {complex_type} xj = x[(*incx > 0) ? j * *incx : j * (-*incx)];
            {complex_type} tmp = 0.0 + 0.0 * I;
            
            // Lower triangle
            for (int i = j; i < *n; i++) {{
                tmp += A[i + j * *lda] * x[(*incx > 0) ? i * *incx : i * (-*incx)];
            }}
            // Diagonal accumulation
            int iy = (*incy > 0) ? j * *incy : j * (-*incy);
            y[iy] += *alpha * tmp;
            iy += *incy;
            for (int i = j + 1; i < *n; i++) {{
                y[iy] += *alpha * {conj_func}(A[i + j * *lda]) * xj;
                iy += *incy;
            }}
        }}
    }}
}}
'''
    
    for name, ctype, conj_f, real_f in templates:
        code = code_template.format(
            name=name,
            complex_type=ctype,
            conj_func=conj_f,
            real_func=real_f
        )
        fpath = BASE / "blas" / "level2" / f"{name}.c"
        fpath.write_text(code)
        print(f"✓ {name}.c")

if __name__ == "__main__":
    print("Generating missing BLAS Level 2 operations...\n")
    
    # Create directories if needed
    (BASE / "blas" / "level2").mkdir(parents=True, exist_ok=True)
    
    gen_level2_her2()
    gen_level2_geru_gerc()
    gen_level2_hemv()
    
    print(f"\nGenerated {10} Level 2 operations")
