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

def augment_tokens(raw_tokens):
    """Augment token set to handle common naming conventions:
    - 'NAME_' (Fortran convention) covers 'NAME'
    - 'test_NAME_xxx' covers 'NAME' and 'NAME_xxx'
    - 'NAME_ref' covers 'NAME'
    - 'cblas_NAME' / 'NAME_batch' etc. don't cover plain 'NAME' (intentional)
    """
    aug = set(raw_tokens)
    for t in raw_tokens:
        # Fortran trailing underscore: caxpy_ → caxpy
        if t.endswith('_') and len(t) > 1:
            aug.add(t[:-1])
        # test_ prefix: test_caxpy_basic → caxpy, caxpy_basic
        if t.startswith('test_'):
            parts = t.split('_')
            for i in range(1, len(parts)):
                aug.add('_'.join(parts[1:i+1]))
        # _ref suffix: caxpy_ref → caxpy
        if t.endswith('_ref') and len(t) > 4:
            aug.add(t[:-4])
    return aug

print("Scanning...", flush=True)
src_tokens  = augment_tokens(set(re.findall(r'\b(\w+)\b', collect_text('src'))))
test_tokens = augment_tokens(set(re.findall(r'\b(\w+)\b', collect_text('tests'))))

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
