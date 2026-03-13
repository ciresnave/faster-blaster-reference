"""
Fix all _ref.c files that have wrong forward declarations (type conflicts).

Pattern: A _ref.c file contains multiple FBR_EXPORT declarations for the same
function name but with different signatures. The LAST definition is the real one.
The earlier ones are wrong forward declarations.

Also fixes cases where the function body calls itself recursively with the 
WRONG argument count (calls to a different helper that should use a proper
function name like slarf_ref, dlarf_ref, clarf_ref, zlarf_ref).
"""
import os
import re

COMP_DIR = 'src/lapack/computational'

# Map: prefix -> (real/float helper name for larf application)
larf_helpers = {
    's': 'slarf_ref',
    'd': 'dlarf_ref',
    'c': 'clarf_ref',
    'z': 'zlarf_ref',
}

fixed_files = []
errors = []

for fname in sorted(os.listdir(COMP_DIR)):
    if not fname.endswith('_ref.c'):
        continue
    fpath = os.path.join(COMP_DIR, fname)
    func_stem = fname[:-2]  # e.g. 'sgeqp3_ref'
    prefix = func_stem[0]   # 's', 'd', 'c', 'z'
    
    with open(fpath, 'r', encoding='utf-8', errors='ignore') as f:
        content = f.read()
    
    # Count occurrences of FBR_EXPORT ... func_stem with open paren (definition/decl)
    pattern = r'FBR_EXPORT\s+(?:void|int|float|double)\s+' + re.escape(func_stem) + r'\s*\('
    matches = list(re.finditer(pattern, content))
    
    if len(matches) < 2:
        continue  # No duplicate definitions - skip
    
    # There are multiple definitions - the last one is the real implementation.
    # Remove all definitions BEFORE the last one.
    # We need to find what to remove: it's the declarations (not the full definition).
    # A forward declaration ends with ');' while a definition has '{'.
    
    changed = False
    new_content = content
    
    # Find all forward declarations that conflict (same name, different sig, ending in ';')
    # Strategy: find lines with "FBR_EXPORT ... func_stem(" that end with ';'  
    decl_pattern = r'FBR_EXPORT\s+(?:void|int|float|double)\s+' + re.escape(func_stem) + r'\s*\([^{;]*\)\s*;'
    
    # Count declarations (ends with ';')
    decls = list(re.finditer(decl_pattern, new_content, re.DOTALL))
    
    for decl in decls:
        # Remove this forward declaration and any surrounding blank lines
        decl_text = decl.group(0)
        # Try to remove the whole line(s)
        line_end = new_content.find('\n', decl.end())
        if line_end == -1:
            line_end = len(new_content)
        else:
            line_end += 1
        new_content = new_content[:decl.start()] + new_content[line_end:]
        changed = True
    
    # Now fix recursive calls: if the function body calls func_stem with wrong arg counts
    # The wrong calls are like: func_stem('L', 'N', ...) or func_stem(n, alpha, x, ...)
    # Look for calls that start with a char argument or have wrong arg count
    # The safe fix: replace func_stem('L'... or func_stem('R'... with the larf helper
    larf_helper = larf_helpers.get(prefix, '')
    if larf_helper:
        wrong_larf_pattern = r'\b' + re.escape(func_stem) + r'\s*\(\s*[\'"](?:L|R|l|r)[\'"]\s*,'
        if re.search(wrong_larf_pattern, new_content):
            new_content = re.sub(wrong_larf_pattern, 
                                  larf_helper + r'(', 
                                  new_content)
            changed = True
    
    if changed:
        with open(fpath, 'w', encoding='utf-8') as f:
            f.write(new_content)
        fixed_files.append(fname)

print(f"Fixed {len(fixed_files)} files:")
for f in fixed_files:
    print(f"  {f}")
