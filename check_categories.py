#!/usr/bin/env python3
"""Categorize missing implementations and tests"""
import re, glob, os, sys

ops = sorted(set(open('check_appendix_coverage.py').read().split('APPENDIX_OPS = """')[1].split('"""')[0].split()))

def collect_text(root):
    parts = []
    for ext in ('*.c', '*.h'):
        for f in glob.glob(os.path.join(root, '**', ext), recursive=True):
            try: parts.append(open(f, encoding='utf-8', errors='ignore').read())
            except: pass
    return '\n'.join(parts)

print("Scanning...", flush=True)
src_tokens  = set(re.findall(r'\b(\w+)\b', collect_text('src')))
test_tokens = set(re.findall(r'\b(\w+)\b', collect_text('tests')))

missing_impl  = [o for o in ops if o not in src_tokens]
missing_tests = [o for o in ops if o not in test_tokens]

def cat(o):
    if o.startswith('fb_'): return 'fb_*'
    if o.startswith('mkl_'): return 'mkl_*'
    if o.startswith('cblas_'): return 'cblas_*'
    if len(o) > 2 and o[0] == 'p' and o[1] in 'sdzc': return 'ScaLAPACK (p*)'
    if o[0] in 'sdzc': return 'BLAS/LAPACK'
    return 'other'

cats_impl = {}
for o in missing_impl:
    cats_impl.setdefault(cat(o), []).append(o)

cats_test = {}
for o in missing_tests:
    cats_test.setdefault(cat(o), []).append(o)

print(f"\nTotal appendix ops     : {len(ops)}")
print(f"Missing implementations: {len(missing_impl)}")
print(f"Missing tests          : {len(missing_tests)}")
print()
print("Missing IMPLEMENTATIONS by category:")
for k, v in sorted(cats_impl.items()):
    print(f"  {k:30s}: {len(v)}")

print()
print("Missing TESTS by category:")
for k, v in sorted(cats_test.items()):
    print(f"  {k:30s}: {len(v)}")

# Save full lists
with open('missing_impl.txt', 'w') as f:
    f.write('\n'.join(missing_impl))
with open('missing_tests.txt', 'w') as f:
    f.write('\n'.join(missing_tests))
print("\nFull lists saved to missing_impl.txt and missing_tests.txt")
