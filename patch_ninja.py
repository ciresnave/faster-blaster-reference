#!/usr/bin/env python3
"""
Patch Ninja rule template to remove MSVC DLL flags that vcpkg injects.
These flags cause LNK1181 errors on console .exe targets in MinGW/Clang builds.
"""

import re
import sys
from pathlib import Path

def patch_ninja_rules(rules_file):
    """Remove DLL flag sequences from Ninja C_EXECUTABLE_LINKER rule."""
    if not Path(rules_file).exists():
        print(f"ERROR: {rules_file} not found")
        return False
    
    with open(rules_file, 'r', encoding='utf-8') as f:
        content = f.read()
    
    original = content
    
    # Pattern to find and remove: -Wl,--out-implib,$TARGET_IMPLIB
    content = re.sub(
        r'-Wl,--out-implib,\$TARGET_IMPLIB\s*',
        '',
        content
    )
    
    # Pattern to find and remove: -Wl,--major-image-version,0,--minor-image-version,0
    content = re.sub(
        r'-Wl,--major-image-version,0(?:,--minor-image-version,0)?\s*',
        '',
        content
    )
    
    # Remove any duplicate spaces
    content = re.sub(r'  +', ' ', content)
    
    if content != original:
        with open(rules_file, 'w', encoding='utf-8') as f:
            f.write(content)
        print(f"✓ Patched {rules_file} - DLL flags removed from rule template")
        return True
    else:
        # No changes necessary - treat as success so this patch step is best-effort
        print(f"ℹ️  No changes made to {rules_file} (already patched)")
        return True

if __name__ == '__main__':
    if len(sys.argv) < 2:
        print("Usage: patch_ninja.py <rules_file_path>")
        sys.exit(1)
    
    success = patch_ninja_rules(sys.argv[1])
    # Always exit 0 to make this a safe/best-effort post-generation step
    sys.exit(0)

