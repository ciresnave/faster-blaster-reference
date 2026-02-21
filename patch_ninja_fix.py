#!/usr/bin/env python3
"""
Patch build.ninja to remove Ninja-injected incompatible linker flags.
Handles the --out-implib flag that Windows link.exe rejects.
"""

import sys
import re

build_ninja_path = "build_extended/build.ninja"

try:
    with open(build_ninja_path, 'r', encoding='utf-8') as f:
        content = f.read()
    
    original_content = content
    
    # Remove --out-implib flag and its argument
    content = re.sub(r' -Wl,--out-implib,[^\s]+', '', content)
    
    # Remove --major-image-version and --minor-image-version flags
    content = re.sub(r' -Wl,--major-image-version,\d+', '', content)
    content = re.sub(r' -Wl,--minor-image-version,\d+', '', content)
    
    if content != original_content:
        with open(build_ninja_path, 'w', encoding='utf-8') as f:
            f.write(content)
        print(f"✓ Patched build.ninja successfully")
        print(f"  Removed: --out-implib, --major-image-version, --minor-image-version flags")
    else:
        print("! build.ninja already patched or flags not found")
    
except Exception as e:
    print(f"✗ Error patching build.ninja: {e}")
    sys.exit(1)

