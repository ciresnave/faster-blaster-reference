#!/usr/bin/env python3
"""Find which operations from test_judge_missing.c truly lack implementations"""
import re, os

# Get all ops from test  
with open('tests/test_judge_missing.c', encoding='utf-8') as f:
    test_content = f.read()
ops = set(re.findall(r'TEST_CASE\("([^"]+) \(unimplemented\)"\)', test_content))

# Search ALL source files with a broader regex (handles pointer return types)
src_functions = set()
for root, dirs, files in os.walk('src'):
    for fname in files:
        if fname.endswith('.c') or fname.endswith('.h'):
            path = os.path.join(root, fname)
            with open(path, encoding='utf-8', errors='ignore') as fp:
                content = fp.read()
            # Broader regex to catch pointer return types too
            for m in re.finditer(r'FBR_EXPORT\b[^\n]+?\b((?:fb_|p[a-z])[a-z_0-9]+)\s*\(', content):
                src_functions.add(m.group(1))
            # Also catch LAPACK-style exports (without FBR_EXPORT prefix - p* functions)
            for m in re.finditer(r'\bFBR_EXPORT\b.*?\b(p[sdcz][a-z_0-9]+)\s*\(', content):
                src_functions.add(m.group(1))

missing = sorted([op for op in ops if op not in src_functions])
print(f'Truly missing ({len(missing)}):')
for op in missing:
    print(f'  {op}')

print()
implemented = sorted([op for op in ops if op in src_functions])
print(f'Already implemented ({len(implemented)}) - just need tests:')
for op in implemented:
    print(f'  {op}')
