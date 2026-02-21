#!/usr/bin/env python3
"""Fix remaining C23 complex compatibility issues"""

import os
import glob
import re

def fix_conj_conflict():
    """Rename 'conj' function to avoid standard library conflict"""
    files = [
        'src/blas/level3/cgemm.c',
        'src/blas/level3/zgemm.c'
    ]
    
    for fname in files:
        if not os.path.exists(fname):
            continue
        
        with open(fname, 'r') as f:
            content = f.read()
        
        # Rename static inline conj to fc_conjf (float) or dc_conj (double)
        if 'float_complex' in content:
            # For float complex
            content = re.sub(r'static inline float_complex conj\(', 
                            'static inline float_complex fc_conjf(', content)
            # Replace calls to conj with fc_conjf
            content = re.sub(r'\bconj\(', 'fc_conjf(', content)
        else:
            # For double complex  
            content = re.sub(r'static inline double_complex conj\(',
                            'static inline double_complex dc_conj(', content)
            content = re.sub(r'\bconj\(', 'dc_conj(', content)
        
        with open(fname, 'w') as f:
            f.write(content)
        
        print(f'Fixed conj conflict in {fname}')

def fix_complex_init():
    """Fix compound literal initialization to use proper syntax for _Complex"""
    files = glob.glob('src/**/*.c', recursive=True)
    
    for fname in files:
        with open(fname, 'r') as f:
            content = f.read()
        
        original = content
        
        # Fix compound literals: {real, imag} -> proper syntax
        # For float_complex: {1.0f, 0.0f} is extension syntax
        # Better to use direct assignment or initialization
        
        # Replace {real, imag} with proper construction
        # Since this is an extension, we should avoid it
        # Instead, use assignment at declaration time
        
        content = re.sub(
            r'float_complex\s+(\w+)\s*=\s*\{\s*([^,]+)\s*,\s*([^}]+)\s*\}',
            r'float _Complex \1; __real__(\1) = \2; __imag__(\1) = \3',
            content
        )
        
        content = re.sub(
            r'double_complex\s+(\w+)\s*=\s*\{\s*([^,]+)\s*,\s*([^}]+)\s*\}',
            r'double _Complex \1; __real__(\1) = \2; __imag__(\1) = \3',
            content
        )
        
        if content != original:
            print(f'Fixed complex initialization in {fname}')
            with open(fname, 'w') as f:
                f.write(content)

if __name__ == '__main__':
    print('Fixing remaining C23 complex compatibility issues...')
    fix_conj_conflict()
    fix_complex_init()
    print('Done!')

