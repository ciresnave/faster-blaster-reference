#!/usr/bin/env python3
"""Generate proper C23 BLAS reference implementations"""

import os
import glob

# Read the reference implementations
blas_l1_impls = {
    'caxpy': '''void caxpy_ref(int n, float_complex alpha, const float_complex *x, int incx,
                  float_complex *y, int incy) {
    if (n <= 0 || alpha == (float _Complex){0.0f, 0.0f}) return;
    for (int i = 0; i < n; i++)
        y[i * incy] += alpha * x[i * incx];
}''',
    'ccopy': '''void ccopy_ref(int n, const float_complex *x, int incx, float_complex *y, int incy) {
    if (n <= 0) return;
    for (int i = 0; i < n; i++)
        y[i * incy] = x[i * incx];
}''',
    'cnrm2': '''float cnrm2_ref(int n, const float_complex *x, int incx) {
    if (n <= 0) return 0.0f;
    float norm_sq = 0.0f;
    for (int i = 0; i < n; i++) {
        float_complex val = x[i * incx];
        float r = __real__(val);
        float im = __imag__(val);
        norm_sq += r*r + im*im;
    }
    return sqrtf(norm_sq);
}''',
    'crotg': '''void crotg_ref(float_complex *a, float_complex b, float *c, float_complex *s) {
    float rho = sqrtf(__real__(*a)*__real__(*a) + __imag__(*a)*__imag__(*a));
    if (rho == 0.0f) {
        *c = 0.0f;
        *s = (float _Complex){1.0f, 0.0f};
        *a = b;
    } else {
        float_complex a_scaled = (*a) / rho;
        *c = rho;
        float sigma = rho + sqrtf(__real__(b)*__real__(b) + __imag__(b)*__imag__(b));
        *s = b / sigma;
        *a = (float _Complex){sigma, 0.0f};
    }
}''',
    'cscal': '''void cscal_ref(int n, float_complex alpha, float_complex *x, int incx) {
    if (n <= 0) return;
    for (int i = 0; i < n; i++)
        x[i * incx] *= alpha;
}''',
    'csscal': '''void csscal_ref(int n, float alpha, float_complex *x, int incx) {
    if (n <= 0) return;
    for (int i = 0; i < n; i++)
        x[i * incx] *= alpha;
}''',
    'cswap': '''void cswap_ref(int n, float_complex *x, int incx, float_complex *y, int incy) {
    if (n <= 0) return;
    for (int i = 0; i < n; i++) {
        float_complex temp = x[i * incx];
        x[i * incx] = y[i * incy];
        y[i * incy] = temp;
    }
}''',
}

blas_z_impls = {k.replace('c', 'z'): v.replace('float_complex', 'double_complex')
                .replace('float ', 'double ')
                .replace('sqrtf', 'sqrt')
                for k, v in blas_l1_impls.items()}

all_impls = {**blas_l1_impls, **blas_z_impls}

# Scan existing files and regenerate corrupted ones
for pattern in ['src/blas/**/*.c', 'src/lapack/**/*.c']:
    for fname in glob.glob(pattern, recursive=True):
        base = os.path.basename(fname).replace('.c', '')
        if base in all_impls:
            with open(fname, 'r') as f:
                content = f.read()
            
            # Check if file is corrupted (all on one line, duplicate includes, etc.)
            if '\n' not in content or content.count('#include') > 2:
                print(f'Regenerating corrupted file: {fname}')
                
                # Determine the type
                is_double = 'z' in base or base[0] == 'd'
                is_complex = 'c' in base or 'z' in base
                
                impl = all_impls.get(base, '')
                
                new_content = f'''#include <blas_reference.h>
#include <math.h>

{impl}
'''
                
                with open(fname, 'w') as f:
                    f.write(new_content)
                print(f'  Regenerated {base}')

print('Done!')
