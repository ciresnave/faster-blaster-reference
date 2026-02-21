#!/usr/bin/env python3
import re

# Read build.ninja
with open('build.ninja', 'r') as f:
    content = f.read()

# Remove problematic flags
patches = [
    (r'\s*-Wl,--out-implib,[^\s]+', ''),  # Remove --out-implib
    (r'\s*-Wl,--major-image-version[^\s]*', ''),  # Remove --major-image-version
    (r'\s*-Wl,--minor-image-version[^\s]*', ''),  # Remove --minor-image-version
    (r'\s*LINKER:-fno-ident', ''),  # Remove -fno-ident
]

original = content
for pattern, replacement in patches:
    content = re.sub(pattern, replacement, content)

# Write back if changed
if content != original:
    with open('build.ninja', 'w') as f:
        f.write(content)
    print("✅ Patched build.ninja - removed problematic linker flags")
else:
    print("⚠️ No changes needed - flags not found")

# Show summary
if '--out-implib' not in content:
    print("✅ --out-implib removed")
if '--major-image-version' not in content:
    print("✅ --major-image-version removed")
if '-fno-ident' not in content:
    print("✅ -fno-ident removed")

