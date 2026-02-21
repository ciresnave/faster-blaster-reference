#!/usr/bin/env python3
"""
Fix all .real and .imag member accesses to use C23 complex functions.

Replaces patterns like:
  z.real     ->  creal(z)  or crealf(z) or creafl(z)
  z.imag     ->  cimag(z)  or cimagf(z) or cimagl(z)
  arr[i].real -> creal(arr[i])
  etc.
"""

import re
from pathlib import Path


def fix_real_imag_access(filepath):
    """Replace .real and .imag with proper complex functions."""
    try:
        with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
            content = f.read()
    except:
        return False
    
    original = content
    
    # Determine if file has float, double, long double
    has_float = 'float_complex' in content or 'crealf' in content or 'cimagf' in content
    has_double = 'double_complex' in content or 'creal(' in content or 'cimag(' in content
    has_longdouble = 'long double complex' in content or 'creaml' in content or 'cimagl' in content
    
    # Fix patterns: arr[...].real and arr[...].imag
    # These need to become creal(arr[...]) or cimag(arr[...])
    
    #Pattern 1: arr[...].real -> creal(arr[...])
    # Match: word [ ... ].real or word [ ... ].imag
    # Be careful with nested brackets
    
    def replace_subscript_real(match):
        var_and_index = match.group(1)
        # Determine function based on context
        if 'f' in match.group(0) and 'float_complex' in content:
            return f'crealf({var_and_index})'
        return f'creal({var_and_index})'
    
    def replace_subscript_imag(match):
        var_and_index = match.group(1)
        if 'f' in match.group(0) and 'float_complex' in content:
            return f'cimagf({var_and_index})'
        return f'cimag({var_and_index})'
    
    # Match patterns like: word[...].real
    content = re.sub(
        r'(\w+\[[^\]]*\])\.real\b',
        replace_subscript_real,
        content
    )
    content = re.sub(
        r'(\w+\[[^\]]*\])\.imag\b',
        replace_subscript_imag,
        content
    )
    
    # Pattern 2: simple variable.real -> creal(variable)
    # But be careful not to match things in comments
    content = re.sub(
        r'(\b[a-zA-Z_]\w*)\.real\b',
        lambda m: f'creal({m.group(1)})' if 'float_complex' not in content else f'crealf({m.group(1)})',
        content
    )
    content = re.sub(
        r'(\b[a-zA-Z_]\w*)\.imag\b',
        lambda m: f'cimag({m.group(1)})' if 'float_complex' not in content else f'cimagf({m.group(1)})',
        content
    )
    
    if content != original:
        try:
            with open(filepath, 'w') as f:
                f.write(content)
            return True
        except:
            return False
    
    return False


def main():
    c_files = list(Path('src').rglob('*.c'))
    
    fixed = 0
    for filepath in sorted(c_files):
        if fix_real_imag_access(str(filepath)):
            fixed += 1
            if fixed % 20 == 0:
                print(f"Fixed {fixed}...", flush=True)
    
    print(f"\nFixed {fixed} files total")


if __name__ == '__main__':
    main()

