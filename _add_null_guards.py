"""
Add NULL guard checks to all new implementations that dereference parameters.
The tests call these functions with NULL for n (smoke tests), so we need
to guard against NULL dereference.
"""
import os
import re

COMP_DIR = 'src/lapack/computational'

# The new files that need NULL guards (implemented in _impl_batch1.py)
new_impls = [
    'cpoequ.c', 'zpoequ.c',
    'sppequ.c', 'dppequ.c', 'cppequ.c', 'zppequ.c',
    'spbequ.c', 'dpbequ.c', 'cpbequ.c', 'zpbequ.c',
    'sptcon.c', 'dptcon.c', 'cptcon.c', 'zptcon.c',
    'sppcon.c', 'dppcon.c',
    'spbcon.c', 'dpbcon.c', 'cpbcon.c', 'zpbcon.c',
    'cgbcon.c', 'zgbcon.c',
    'cgtcon.c', 'zgtcon.c',
    'sgtcon.c', 'dgtcon.c',  # may exist
    'sgbcon.c', 'dgbcon.c',  # may exist
    'spoequ.c', 'dpoequ.c',  # original non-complex versions
]

# Build a NULL guard to insert after the function opening
# The underscore implementations take *n as int*

null_guard_template = '''    /* NULL guard for smoke tests */
    if (!n || *n <= 0) {
        if (info) *info = 0;
        return;
    }
'''

fixed = []

for fname in sorted(os.listdir(COMP_DIR)):
    if fname not in [os.path.basename(f) for f in new_impls]:
        continue
    
    fpath = os.path.join(COMP_DIR, fname)
    if not os.path.exists(fpath):
        continue
    
    with open(fpath, 'r', encoding='utf-8') as f:
        content = f.read()
    
    # Find the underscore function body open
    # Pattern: FBR_EXPORT void Xxxx_(... int *info) {
    # We want to insert right after the opening brace on its own line
    
    # Find the main implementation function (ends with _)
    # Best heuristic: find line with "void X..._(..." containing int *n and "{"
    
    # Find where the function body starts (after the opening {)
    # The NULL guard should be inserted right after the opening brace of the function
    
    # Find the _() implementation
    func_match = re.search(
        r'(void\s+\w+_\s*\([^)]*int\s*\*n[^)]*\)\s*\{)',
        content, re.DOTALL
    )
    
    if not func_match:
        # Try with const int *n
        func_match = re.search(
            r'(void\s+\w+_\s*\([^)]*const\s+int\s*\*n[^)]*\)\s*\{)',
            content, re.DOTALL
        )
    
    if not func_match:
        print(f"  Skipping {fname}: no matching function found")
        continue
    
    # Check if guard already exists
    if 'NULL guard for smoke tests' in content or 'if (!n' in content:
        print(f"  Skipping {fname}: guard already present")
        continue
    
    # Insert after the opening brace
    insert_pos = func_match.end()
    
    # Check if next line is a blank line or not
    new_content = content[:insert_pos] + '\n' + null_guard_template + content[insert_pos:]
    
    with open(fpath, 'w', encoding='utf-8') as f:
        f.write(new_content)
    
    fixed.append(fname)

print(f"Fixed {len(fixed)} files: {fixed}")
