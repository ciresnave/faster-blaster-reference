#!/usr/bin/env python3
"""Find and remove test files that duplicate existing test targets.
A duplicate occurs when test_X_basic.c exists in more than one directory.
We keep the older one and remove the newer one (the one we just generated).
"""
import os
import sys
from collections import defaultdict

base = 'C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference'
tests_dir = os.path.join(base, 'tests')

# Collect all test_*_basic.c files grouped by target name
target_to_files = defaultdict(list)
for root, dirs, files in os.walk(tests_dir):
    for fn in files:
        if fn.startswith('test_') and fn.endswith('.c'):
            target = fn[:-2]  # strip .c
            full_path = os.path.join(root, fn)
            mtime = os.path.getmtime(full_path)
            target_to_files[target].append((mtime, full_path))

# Find duplicates
duplicates = {t: sorted(paths) for t, paths in target_to_files.items() if len(paths) > 1}
print(f"Found {len(duplicates)} duplicate target names:")

dry_run = '--apply' not in sys.argv

removed = 0
for target, paths in sorted(duplicates.items()):
    print(f"  {target}:")
    # Keep the oldest one (smallest mtime), delete the newest
    # Sort by mtime ascending (oldest first)
    oldest = paths[0][1]   # keep
    newest = paths[-1][1]  # delete
    print(f"    KEEP:   {oldest.replace(base+'/', '')}")
    print(f"    DELETE: {newest.replace(base+'/', '')}")
    if not dry_run:
        os.remove(newest)
        removed += 1

if dry_run:
    print(f"\nDry run: would remove {len(duplicates)} files. Use --apply to execute.")
else:
    print(f"\nRemoved {removed} duplicate test files.")
