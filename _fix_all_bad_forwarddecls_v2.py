"""
Fix _ref.c files that have multiple FBR_EXPORT declarations for the same function.
The LAST definition (with a body) is the correct one; earlier ones are bad forward decls.

Key fix: process each match set in reverse order to avoid position shifts,
or rebuild the file cleanly.
"""
import os
import re

COMP_DIR = 'src/lapack/computational'

# Map prefix -> larf helper for the 'apply reflector' call
larf_helpers = {
    's': 'slarf_ref',
    'd': 'dlarf_ref',
    'c': 'clarf_ref',
    'z': 'zlarf_ref',
}

# Check if larf helper exists for declaration insertion
larf_aux = {
    's': 'src/lapack/auxiliary/slarf.c',
    'd': 'src/lapack/auxiliary/dlarf.c',
    'c': 'src/lapack/auxiliary/clarf.c',
    'z': 'src/lapack/auxiliary/zlarf.c',
}

def get_larf_decl(prefix, content_sample):
    """Extract the larf_ref declaration from auxiliary file."""
    aux_path = larf_aux.get(prefix, '')
    if not os.path.exists(aux_path):
        return None
    with open(aux_path, 'r', encoding='utf-8', errors='ignore') as f:
        aux = f.read()
    # Find: FBR_EXPORT void Xlarf_ref(char side, ...)
    helper = prefix + 'larf_ref'
    m = re.search(r'FBR_EXPORT\s+void\s+' + re.escape(helper) + r'\s*\([^)]+\)', aux)
    if m:
        return f'extern void {m.group(0)[len("FBR_EXPORT "):].strip()};'
    return None


fixed_files = []

for fname in sorted(os.listdir(COMP_DIR)):
    if not fname.endswith('_ref.c'):
        continue
    fpath = os.path.join(COMP_DIR, fname)
    func_stem = fname[:-2]  # e.g. 'sgeqp3_ref'
    prefix = func_stem[0]   # 's', 'd', 'c', 'z'
    
    with open(fpath, 'r', encoding='utf-8', errors='ignore') as f:
        original = f.read()
    
    # Find all FBR_EXPORT declarations for this function (both decls and definitions)
    # A declaration ends with ');' while a definition has '{' before the closing
    # We need to find only the DECLARATIONS (forward decls ending in ;)
    
    # Use line-based approach for safety
    lines = original.split('\n')
    
    # Find line ranges to remove: lines that are pure forward declarations
    # consisting of FBR_EXPORT ... func_stem(...); without a body opening
    
    # State machine approach: find blocks "FBR_EXPORT ... func_stem(" that end with ");"
    # These are forward declarations with NO body
    
    lines_to_remove = set()
    
    i = 0
    while i < len(lines):
        line = lines[i]
        # Check if this line starts a forward declaration of our function
        if re.search(r'FBR_EXPORT\s+(?:void|int|float|double)\s+' + re.escape(func_stem) + r'\s*\(', line):
            # It starts here. Now find where it ends
            # Collect lines until we find ')' followed by ';' (end of declaration)
            # vs. ')' followed by '{' (start of definition - don't remove)
            block_start = i
            block_lines = [line]
            j = i
            
            # Check if definition or declaration
            # Scan forward to find ')' or '{' or ';'
            found_end = False
            is_decl = False
            while j < len(lines):
                cur = lines[j]
                # Check for declaration end: ')' followed by ';' on same or next line
                if re.search(r'\)\s*;', cur):
                    is_decl = True
                    found_end = True
                    break
                elif '{' in cur:
                    is_decl = False
                    found_end = True
                    break
                j += 1
            
            if is_decl and found_end:
                # Mark these lines for removal
                for k in range(block_start, j + 1):
                    lines_to_remove.add(k)
        i += 1
    
    if not lines_to_remove:
        continue
    
    # Rebuild content without the removed lines
    new_lines = [line for idx, line in enumerate(lines) if idx not in lines_to_remove]
    new_content = '\n'.join(new_lines)
    
    # Fix wrong self-calls: func_stem('L', ...) or func_stem('R', ...) -> larf_helper(...)   
    larf_helper = larf_helpers.get(prefix, '')
    added_extern = False
    if larf_helper:
        # Pattern: func_stem('L'... or func_stem('R'...
        wrong_call = r'\b' + re.escape(func_stem) + r"\s*\(\s*'[LRlr]'"
        if re.search(wrong_call, new_content):
            new_content = re.sub(wrong_call, 
                                  larf_helper + r"('",
                                  new_content)
            # Need to strip the extra quote we introduced
            new_content = re.sub(re.escape(larf_helper) + r"\('", 
                                  larf_helper + r'(',
                                  new_content)
            # Actually, let's do a cleaner replace
            # Redo properly
            new_content_check = new_content
            # Reset and redo
            with open(fpath, 'r', encoding='utf-8', errors='ignore') as f:
                check_orig = f.read()
            # Get current state from new_lines
            test_content = '\n'.join(new_lines)
            # Replace wrong calls
            test_content = re.sub(
                r'\b' + re.escape(func_stem) + r'\b',
                '__PLACEHOLDER__',
                test_content
            )
            # That would replace ALL - too aggressive. Let's do targeted replacement.
            
            # Re-do from scratch for this substitution
            new_content_final = '\n'.join(new_lines)
            # Only replace calls that look like: func_stem('L'... or func_stem('R'...
            new_content_final = re.sub(
                r'\b' + re.escape(func_stem) + r"(\s*\(\s*'[LRlr]')",
                larf_helper + r'\1',
                new_content_final
            )
            new_content = new_content_final
            
            # Add extern declaration for larf helper if not already present
            if larf_helper not in new_content and 'extern void ' + larf_helper not in new_content:
                larf_decl = get_larf_decl(prefix, new_content)
                if larf_decl:
                    # Add after last #include
                    last_include = new_content.rfind('#include')
                    if last_include >= 0:
                        line_end = new_content.find('\n', last_include)
                        if line_end >= 0:
                            new_content = (new_content[:line_end+1] + 
                                          '\n/* Helper: apply elementary reflector */\n' +
                                          larf_decl + '\n' +
                                          new_content[line_end+1:])
                            added_extern = True
    
    with open(fpath, 'w', encoding='utf-8') as f:
        f.write(new_content)
    fixed_files.append(fname + (' (+larf extern)' if added_extern else ''))


print(f"Fixed {len(fixed_files)} files:")
for f in fixed_files:
    print(f"  {f}")
