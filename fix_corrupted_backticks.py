#!/usr/bin/env python3
"""Fix corrupted ` + __real__ and ` + __imag__ patterns."""

import re
from pathlib import Path


def fix_corrupted_syntax(filepath):
    """Fix corrupted backtick syntax."""
    try:
        with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
            content = f.read()
    except:
        return False
    
    original = content
    
    # Fix: ` + __real__ -> creal(
    # Fix: ` + __imag__ -> cimag(
    # These came from failed regex replacements
    
    # Pattern: something` + __real__) -> creal(something)
    # But we need to be careful about context
    
    # First pass: replace obvious patterns
    content = re.sub(
        r'\(([^)]*?)\)` \+ __real__(\))',
        r'creal(\1)\2',
        content
    )
    content = re.sub(
        r'\(([^)]*?)\)` \+ __imag__(\))',
        r'cimag(\1)\2',
        content
    )
    
    # Also handle simpler cases without wrapping parens
    content = re.sub(
        r'([a-zA-Z_]\w*(?:\[[^\]]*\])?)` \+ __real__(\D|$)',
        lambda m: f'creal({m.group(1)})' + (m.group(2) if m.group(2) else ''),
        content
    )
    content = re.sub(
        r'([a-zA-Z_]\w*(?:\[[^\]]*\])?)` \+ __imag__(\D|$)',
        lambda m: f'cimag({m.group(1)})' + (m.group(2) if m.group(2) else ''),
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
    fixed = 0
    for filepath in Path('src').rglob('*.c'):
        if fix_corrupted_syntax(str(filepath)):
            fixed += 1
            print(f"Fixed: {filepath.name}")
    
    print(f"\nFixed {fixed} files")


if __name__ == '__main__':
    main()

