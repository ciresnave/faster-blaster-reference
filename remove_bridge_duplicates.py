"""
remove_bridge_duplicates.py
Find all Fortran-convention symbols in blas_fortran_bridge.c and
remove duplicate wrappers appended to individual level1 .c files.
"""
import os
import re

PROJECT = os.path.dirname(__file__)
L1_DIR = os.path.join(PROJECT, "src", "blas", "level1")
BRIDGE = os.path.join(PROJECT, "src", "utils", "blas_fortran_bridge.c")

# Get all Fortran symbols defined in bridge
with open(BRIDGE, encoding='utf-8') as f:
    bridge_content = f.read()

bridge_syms = set(re.findall(r'\b(\w+_)\s*\(', bridge_content))
# Filter to only genuine Fortran convention (names ending in _)
bridge_syms = {s for s in bridge_syms if s.endswith('_') and not s.startswith('cblas_')}
print(f"Bridge defines {len(bridge_syms)} Fortran symbols:")
print(' '.join(sorted(bridge_syms)))

removed = 0
for fname in os.listdir(L1_DIR):
    if not fname.endswith('.c'):
        continue
    path = os.path.join(L1_DIR, fname)
    with open(path, encoding='utf-8') as f:
        content = f.read()
    
    original = content
    # For each bridge symbol, remove it from this file if it appears as a wrapper
    for sym in bridge_syms:
        # Remove appended FBR_EXPORT wrapper blocks
        # Pattern: \nFBR_EXPORT <type> sym(<params>) {\n    ...\n}\n
        pat = re.compile(
            r'\n\nFBR_EXPORT\s+[^\n]+\b' + re.escape(sym) + r'\s*\([^)]*\)\s*\{[^}]*\}\n',
            re.DOTALL
        )
        new_content = pat.sub('', content)
        if new_content != content:
            print(f"  Removed {sym} from {fname}")
            removed += 1
            content = new_content
    
    if content != original:
        with open(path, 'w', encoding='utf-8') as f:
            f.write(content)

print(f"\nTotal removals: {removed}")
