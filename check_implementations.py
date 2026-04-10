#!/usr/bin/env python3
"""Check which test_judge_missing ops have implementations in src/"""
import re, os

# Get all function names from test_judge_missing.c
with open('tests/test_judge_missing.c', encoding='utf-8') as f:
    test_content = f.read()

# Extract op names from TEST_CASE 
ops = re.findall(r'TEST_CASE\("([^"]+) \(unimplemented\)"\)', test_content)
print(f'Total ops in test: {len(ops)}')

# Search all source files for each function
src_functions = set()
for root, dirs, files in os.walk('src'):
    for fname in files:
        if fname.endswith('.c') or fname.endswith('.h'):
            path = os.path.join(root, fname)
            with open(path, encoding='utf-8', errors='ignore') as fp:
                content = fp.read()
            # Find exported function names
            for m in re.finditer(r'FBR_EXPORT\s+\S+\s+(\w+)\s*\(', content):
                src_functions.add(m.group(1))

print(f'Total exported functions found in src: {len(src_functions)}')

# Categorize
implemented = [op for op in ops if op in src_functions]
missing = [op for op in ops if op not in src_functions]
print(f'Already implemented (just need tests): {len(implemented)}')
print(f'Still need implementation: {len(missing)}')
print()
print('ALREADY IMPLEMENTED (just need tests):')
for op in implemented:
    print(f'  {op}')
print()
print('STILL NEED IMPLEMENTATION:')
for op in missing:
    print(f'  {op}')
