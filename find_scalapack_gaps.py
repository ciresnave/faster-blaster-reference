import re

files = [
    'src/scalapack/scalapack_reference.c',
    'src/scalapack/scalapack_additions.c',
    'src/scalapack/scalapack_additions2.c',
    'src/scalapack/scalapack_additions3.c'
]
text = ''.join(open(f).read() for f in files)

stems = set()
for m in re.finditer(r'FBR_EXPORT[^\n(]*\(?(p[sdcz][a-z0-9]+)', text):
    stems.add(m.group(1).rstrip('_'))

print(f'Unique exported stems: {len(stems)}')

# Spec operations that should exist (based on spec sections)
# PBLAS Level 1: swap, scal, copy, axpy, dot, dotc, dotu, nrm2, asum, amax, rot, rotg, iamax
# Plus sscal for pcscal type
pblas_l1_ops = ['swap','scal','copy','axpy','dot','dotc','dotu','nrm2','asum','rot','rotg']
pblas_l1_real = ['s','d','c','z']
pblas_l1_real_only = ['rotg']  # rotg has only real variants

# Check key operations
spec_families = {
    # Linear system drivers
    'gbtrf': ['s','d','c','z'],
    'gbtrs': ['s','d','c','z'],
    'gbsv': ['s','d','c','z'],
    'gesvd': ['s','d','c','z'],
    'gesdd': ['s','d','c','z'],
    'gelsy': ['s','d','c','z'],
    'gelss': ['s','d','c','z'],
    'heev': ['c','z'],   # Hermitian eigenvalue
    'heevx': ['c','z'],
    'heevd': ['c','z'],
    'hegv': ['c','z'],
    'hesv': ['c','z'],
    'hseqr': ['s','d'],  # Hessenberg eigenvalue
    'geev': ['s','d','c','z'],
    'ggevx': ['s','d','c','z'],
    'ggev': ['s','d','c','z'],
    'dotc': ['c','z'],   # Complex conjugate dot
    'dotu': ['c','z'],   # Complex unconjugated dot
    'gerc': ['c','z'],   # rank-1 update conjugate
    'geru': ['c','z'],   # rank-1 update unconjugated
    'lanhb': ['s','d','c','z'],  # band Hermitian norm
    'lanhe': ['c','z'],  # Hermitian norm
    'lap2d': ['s','d','c','z'],  # local to distributed
    'lap2e': ['s','d','c','z'],
    'syequb': ['s','d','c','z'],
    'heequb': ['c','z'],
    'syev': ['s','d','c','z'],
    'syevd': ['s','d','c','z'],
    'syevx': ['s','d','c','z'],
    'sygvd': ['s','d'],
    'sygvx': ['s','d'],
}

print('\nFamily coverage gaps:')
total_missing = 0
missing_list = []
for fam, precs in sorted(spec_families.items()):
    for p in precs:
        fn = f'p{p}{fam}'
        if fn not in stems:
            print(f'  MISSING: {fn}')
            missing_list.append(fn)
            total_missing += 1
        
print(f'\nTotal identified missing: {total_missing}')
print('\nMissing list for batch implementation:')
print(missing_list)
