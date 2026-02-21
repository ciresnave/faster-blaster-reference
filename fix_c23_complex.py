#!/usr/bin/env python3
"""Fix C23 complex number issues with UCRT and Clang on Windows"""

import os
import re
import glob

def fix_complex_creation():
    """Fix complex number creation patterns"""
    files = glob.glob('src/**/*.c', recursive=True)
    
    for fname in files:
        with open(fname, 'r') as f:
            content = f.read()
        
        original = content
        
        # Fix: 1.0f + 0.0f*I -> (float _Complex){1.0f, 0.0f}
        # This handles the imaginary unit issue
        content = re.sub(r'(\d+\.?\d*f?)\s*\+\s*(\d+\.?\d*f?)\s*\*\s*I\b', r'(\1 + I*\2)', content)
        
        # Actually, just use the compound literal syntax which is more portable
        # For double: 1.0 + 0.0*I -> (double _Complex){1.0, 0.0}
        content = re.sub(r'(\d+\.?\d*)\s*\+\s*(\d+\.?\d*)\s*\*\s*I\b', 
                        lambda m: f'((double _Complex){{{m.group(1)}, {m.group(2)}}})', content)
        # For float: 1.0f + 0.0f*I -> (float _Complex){1.0f, 0.0f}
        content = re.sub(r'(\d+\.?\d*f)\s*\+\s*(\d+\.?\d*f)\s*\*\s*I\b', 
                        lambda m: f'((float _Complex){{{m.group(1)}, {m.group(2)}}})', content)
        
        if content != original:
            print(f'Fixed complex creation in {fname}')
            with open(fname, 'w') as f:
                f.write(content)

def fix_creal_cimag():
    """Replace creal/cimag calls with __real__/__imag__ operators"""
    files = glob.glob('src/**/*.c', recursive=True)
    
    for fname in files:
        with open(fname, 'r') as f:
            content = f.read()
        
        original = content
        
        # Don't include complex.h to avoid UCRT type mismatch
        # Instead, use __real__ and __imag__ operators which are built-in
        
        # creal(x) -> __real__(x)
        content = re.sub(r'\bcreal\s*\(\s*', '__real__(', content)
        # cimagf(x) -> __imag__(x)
        content = re.sub(r'\bcimagf\s*\(\s*', '__imag__(', content)
        # cimag(x) -> __imag__(x)
        content = re.sub(r'\bcimag\s*\(\s*', '__imag__(', content)
        # crealf(x) -> __real__(x)
        content = re.sub(r'\bcrealf\s*\(\s*', '__real__(', content)
        
        if content != original:
            print(f'Fixed creal/cimag in {fname}')
            with open(fname, 'w') as f:
                f.write(content)

def remove_complex_h_include():
    """Remove #include <complex.h> to avoid UCRT type conflicts"""
    files = glob.glob('src/**/*.c', recursive=True)
    
    for fname in files:
        with open(fname, 'r') as f:
            content = f.read()
        
        original = content
        
        # Remove: #include <complex.h>
        content = re.sub(r'#include\s*<complex\.h>\s*\n', '', content)
        
        if content != original:
            print(f'Removed complex.h from {fname}')
            with open(fname, 'w') as f:
                f.write(content)

if __name__ == '__main__':
    print('Fixing C23 complex number compatibility issues...')
    remove_complex_h_include()
    fix_creal_cimag()
    fix_complex_creation()
    print('Done!')

