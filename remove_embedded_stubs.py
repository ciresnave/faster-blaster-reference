#!/usr/bin/env python3
"""
Remove embedded stub functions (FBR_EXPORT void fn_(...) { *info = 0; })
from all source files in faster-blaster-reference.
"""
import os, re, sys

SRC_DIR = r'c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src'

# Match a full function: FBR_EXPORT <type> <name>(<params>) { <body> }
# The body must not contain '}' (so it won't match nested-brace bodies)
FN_PATTERN = re.compile(
    r'(FBR_EXPORT\s+[^{;]+?'           # return type + FBR_EXPORT
    r'\w+\s*\([^)]*\)\s*)'             # function name + params
    r'\{([^}]*)\}',                    # flat body (no nested {})
    re.DOTALL
)

# Optional: comment lines immediately before a stub (will also be removed)
STUB_SECTION_COMMENT = re.compile(
    r'(/\*[^*]*\*+(?:[^/*][^*]*\*+)*/\s*\n?)(?=FBR_EXPORT)',
    re.DOTALL
)


def is_stub_body(body: str) -> bool:
    """Return True if the function body is only *info=0 with no real work."""
    lines = [l.strip() for l in body.strip().split('\n') if l.strip()]
    if not lines:
        return False
    has_info = any('*info = 0' in l or '*info=0' in l for l in lines)
    if not has_info:
        return False
    for l in lines:
        if l.startswith('//') or l.startswith('/*') or l.startswith('*'):
            continue
        if re.match(r'^\(void\)\w+;$', l):
            continue
        if '*info = 0' in l or '*info=0' in l:
            continue
        return False  # Found a non-stub line
    return True


def remove_stubs_from_content(content: str) -> tuple[str, list[str]]:
    """Remove stub functions from content. Returns (new_content, removed_names)."""
    removed = []
    
    def replace_stub(m):
        header = m.group(1)
        body = m.group(2)
        if is_stub_body(body):
            # Extract function name for logging
            name_m = re.search(r'(\w+)\s*\([^)]*\)\s*$', header.strip())
            name = name_m.group(1) if name_m else '<unknown>'
            removed.append(name)
            return ''
        return m.group(0)
    
    new_content = FN_PATTERN.sub(replace_stub, content)
    
    # Clean up orphaned section-header comments for stubs
    # (lines like "/* ==== Stubs =====" followed by blank lines)
    new_content = re.sub(
        r'/\*[^\n]*[Ss]tub[^\n]*\*/\s*\n',
        '',
        new_content
    )
    
    # Remove runs of 3+ blank lines left behind
    new_content = re.sub(r'\n{4,}', '\n\n\n', new_content)
    
    return new_content, removed


def count_fbr_exports(content: str) -> int:
    return len(re.findall(r'\bFBR_EXPORT\b', content))


removed_summary = {}  # file -> [names]
files_deleted = []
files_modified = []

for root, dirs, files in os.walk(SRC_DIR):
    for fname in sorted(files):
        if not fname.endswith('.c'):
            continue
        path = os.path.join(root, fname)
        with open(path, encoding='utf-8', errors='replace') as f:
            original = f.read()
        
        new_content, removed = remove_stubs_from_content(original)
        
        if not removed:
            continue
        
        rel = os.path.relpath(path, os.path.dirname(SRC_DIR))
        
        # Check if any FBR_EXPORT remains in the file
        remaining_exports = count_fbr_exports(new_content)
        
        if remaining_exports == 0:
            # File only had stubs — check if it has any real utility code
            # (non-FBR_EXPORT functions, macros, non-trivial includes)
            # Strip all comments and preprocessor directives
            code_lines = [l.strip() for l in new_content.split('\n')
                         if l.strip() and not l.strip().startswith('#')
                         and not l.strip().startswith('//')
                         and not l.strip().startswith('/*')
                         and not l.strip().startswith('*')
                         and l.strip() not in ('', '{', '}')]
            if not code_lines:
                # File is essentially empty - delete it
                os.remove(path)
                files_deleted.append(rel)
                removed_summary[rel] = removed
                continue
        
        # Write modified content
        with open(path, 'w', encoding='utf-8', newline='\n') as f:
            f.write(new_content)
        files_modified.append(rel)
        removed_summary[rel] = removed

# Summary
total_stubs = sum(len(v) for v in removed_summary.values())
print(f"\n=== Stub Removal Summary ===")
print(f"Total stub functions removed: {total_stubs}")
print(f"Files with stubs removed (modified): {len(files_modified)}")
print(f"Files deleted (all stubs): {len(files_deleted)}")

if files_deleted:
    print(f"\nDeleted files:")
    for f in files_deleted:
        print(f"  {f}")

print(f"\nModified files:")
for f in sorted(files_modified):
    print(f"  {f}: {removed_summary[f]}")
