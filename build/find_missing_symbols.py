#!/usr/bin/env python3
"""Find all extern _ references in source files and check if the symbol is defined."""
import re, os
from pathlib import Path

base = Path('C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference')

# Step 1: Collect all extern references
src_files = list((base / 'src').rglob('*.c'))
extern_refs = set()
for f in src_files:
    content = f.read_text(encoding='utf-8', errors='replace')
    for m in re.finditer(r'extern\s+\w+\s+(\w+_)\s*\(', content):
        extern_refs.add(m.group(1))

# Step 2: Collect all defined _ symbols (functions with trailing underscore)
defined_symbols = set()
for f in src_files:
    content = f.read_text(encoding='utf-8', errors='replace')
    for m in re.finditer(r'(?:void|double|float|int)\s+(\w+_)\s*\([^)]*\)\s*\{', content):
        sym = m.group(1)
        if sym.endswith('_') and not sym.endswith('ref_') and not sym.endswith('_ref_'):
            defined_symbols.add(sym)

# Step 3: Find missing ones
missing = sorted(extern_refs - defined_symbols)
print(f"Extern references: {len(extern_refs)}")
print(f"Defined _ symbols: {len(defined_symbols)}")
print(f"\nMissing (externally referenced but not defined): {len(missing)}")
for sym in missing:
    print(f"  {sym}")

# Step 4: Also find source files for the missing ones (for adding wrappers)
print("\n--- Source files containing _ref for missing symbols ---")
for sym in missing:
    base_name = sym.rstrip('_')
    for f in src_files:
        if base_name in f.name:
            content = f.read_text(encoding='utf-8', errors='replace')
            # Look for _ref function
            m = re.search(r'((?:void|double|float|int|float _Complex|double _Complex)\s+' + re.escape(base_name) + r'_ref\s*\([^{]*)\{', content)
            if m:
                sig = re.sub(r'\s+', ' ', m.group(1)).strip()
                print(f"  {sym}: {sig}")
                break
    else:
        print(f"  {sym}: NO _ref FOUND")
