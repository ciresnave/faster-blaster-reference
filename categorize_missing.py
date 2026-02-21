#!/usr/bin/env python3
import re
from pathlib import Path

# Operations that need standardization (from audit)
needs_work = ['cbatch', 'cmask', 'cmax', 'cmin', 'cprod', 'crange', 'crot', 'csrot', 'cstride', 'csum', 'cvec_op',
              'dbatch', 'dmask', 'dmax', 'dmin', 'dprod', 'drange', 'dsdot', 'dstride', 'dsum', 'dvec_op', 'dznrm2',
              'sbatch', 'sdsdot', 'smask', 'smax', 'smin', 'sprod', 'sranges', 'sstride', 'ssum', 'svec_op',
              'zbatch', 'zdrot', 'zmask', 'zmax', 'zmin', 'zprod', 'zrange', 'zrot', 'zstride', 'zsum', 'zvec_op']

# Check which have real implementations
real_impl = []
stubs = []

for basename in needs_work:
    filepath = Path("src/blas/level1") / f"{basename}.c"
    if filepath.exists():
        with open(filepath) as f:
            content = f.read()
        lines = len(content.split('\n'))
        has_logic = bool(re.search(r'\b(for|while|if)\s*\(', content))
        
        if has_logic or lines > 10:
            real_impl.append((basename, lines, has_logic))
        else:
            stubs.append((basename, lines, has_logic))

print("REAL IMPLEMENTATIONS (need wrapper refactoring):\n")
for name, lines, _ in sorted(real_impl, key=lambda x: x[1], reverse=True):
    print(f"  {name:<15} {lines:>3} lines")

print(f"\nTotal with real logic: {len(real_impl)}\n")

print("EMPTY/STUB OPERATIONS (2-5 lines):\n")
for name, lines, _ in sorted(stubs, key=lambda x: x[1], reverse=True)[:10]:
    print(f"  {name:<15} {lines:>3} lines")
if len(stubs) > 10:
    print(f"  ... and {len(stubs) - 10} more")

print(f"\nTotal stubs: {len(stubs)}")
print(f"\nAction plan:")
print(f"  1. Standardize {len(real_impl)} operations with real implementations")
print(f"  2. Decide on {len(stubs)} stubs - minimal wrappers or skip for now?")

