#!/usr/bin/env python3
"""
Phase 2 cleanup: fix issues left by stub removal.
1. Remove orphaned LAPACK_AUX tokens left when stub bodies were removed
2. Remove alias wrappers (void fnname(...) { fnname_(...); }) pointing to removed stubs
3. Additionally catch LAPACK_AUX FBR_EXPORT stub functions missed in phase 1
4. Delete files that are now effectively empty
"""
import os, re, sys

SRC_DIR = r'c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src'

# Pattern: LAPACK_AUX FBR_EXPORT <type> fn_(<params>) { <flat body = *info=0> }
LAPACK_AUX_STUB = re.compile(
    r'LAPACK_AUX\s+FBR_EXPORT\s+[^{;]+?\w+\s*\([^)]*\)\s*\{([^}]*)\}',
    re.DOTALL
)

# Pattern: FBR_EXPORT void fnname( ...params... ) { fnname_(same_params_or_similar); }
# matches alias wrappers that forward to a _ function
ALIAS_WRAPPER = re.compile(
    r'FBR_EXPORT\s+\w[\w\s*]*\s+(\w+)\s*\([^)]*\)\s*\{([^}]*)\}',
    re.DOTALL
)


def is_stub_body(body: str) -> bool:
    lines = [l.strip() for l in body.strip().split('\n') if l.strip()]
    if not lines:
        return False
    has_info = any('*info = 0' in l or '*info=0' in l for l in lines)
    if not has_info:
        return False
    for l in lines:
        if l.startswith('//') or l.startswith('/*') or l.startswith('*'):
            continue
        if re.match(r'^\(void\)\w+;', l):
            continue
        if '*info = 0' in l or '*info=0' in l:
            continue
        return False
    return True


def is_forwarding_alias(name: str, body: str) -> bool:
    """Return True if body is just: name_(args...) or return name_(args...)."""
    stripped = body.strip()
    if not stripped or stripped == '':
        return False
    # Should have exactly one statement: forwarding call
    # Pattern: name_(anything, comma, args...); possibly with (void) casts
    lines = [l.strip() for l in stripped.split('\n') if l.strip()
             and not l.strip().startswith('//')
             and not l.strip().startswith('/*')]
    if not lines:
        return False
    # All real lines should be either: forwarding call or return stmt
    canonical_name = name.rstrip('_')  # strip trailing underscore
    for l in lines:
        if re.match(r'return\s+' + re.escape(canonical_name) + r'_\s*\(', l):
            return True
        if re.match(re.escape(canonical_name) + r'_\s*\(', l):
            return True
        # Could also be cblas_ variant calling regular
        if re.match(re.escape(name) + r'_\s*\(', l):
            return True
    return False


total_removed = 0
total_deleted = 0
total_modified = 0

for root, dirs, files in os.walk(SRC_DIR):
    for fname in sorted(files):
        if not fname.endswith('.c'):
            continue
        path = os.path.join(root, fname)
        with open(path, encoding='utf-8', errors='replace') as f:
            content = f.read()
        
        original = content
        removed_names = []
        
        # Pass 1: Remove LAPACK_AUX FBR_EXPORT stubs we missed before
        def remove_lapack_aux_stubs(m):
            body = m.group(1)
            if is_stub_body(body):
                nm = re.search(r'FBR_EXPORT\s+\w[\w\s*]*\s+(\w+)\s*\(', m.group(0))
                removed_names.append(nm.group(1) if nm else '?')
                return ''
            return m.group(0)
        
        content = LAPACK_AUX_STUB.sub(remove_lapack_aux_stubs, content)
        
        # Pass 2: Remove orphaned LAPACK_AUX tokens (alone on a line or with whitespace)
        content = re.sub(r'^\s*LAPACK_AUX\s*\n', '', content, flags=re.MULTILINE)
        
        # Pass 3: Remove FBR_EXPORT alias wrappers that forward to removed stubs
        # We look for fn bodies that only contain "realname_(args);" 
        def remove_alias(m):
            name = m.group(1)
            body = m.group(2)
            # Check if body is only a forwarding call to a _ variant
            body_stripped = body.strip()
            lines = [l.strip() for l in body_stripped.split('\n') if l.strip()
                     and not l.strip().startswith('//')
                     and not l.strip().startswith('/*')]
            if len(lines) == 1:
                l = lines[0]
                # Does the body only call name_(...)? or return name_(...)?
                # Generalize: body has exactly one call to <anything>_(\w+)
                call_m = re.match(r'^(?:return\s+)?(\w+_)\s*\(', l)
                if call_m:
                    called = call_m.group(1)
                    # Check if called function no longer exists in cleaned content
                    # (We look for FBR_EXPORT void called in the file or via declaration)
                    if f'FBR_EXPORT void {called}' not in content and \
                       f'FBR_EXPORT int {called}' not in content and \
                       f'FBR_EXPORT float {called}' not in content and \
                       f'FBR_EXPORT double {called}' not in content:
                        removed_names.append(f'{name} (alias→{called})')
                        return ''
            return m.group(0)
        
        content = ALIAS_WRAPPER.sub(remove_alias, content)
        
        # Pass 4: Clean up double/triple blank lines
        content = re.sub(r'\n{4,}', '\n\n\n', content)
        
        if content == original:
            continue
        
        rel = os.path.relpath(path, os.path.dirname(SRC_DIR))
        
        # Check if meaningful code remains
        code_lines = [l.strip() for l in content.split('\n')
                     if l.strip()
                     and not l.strip().startswith('#include')
                     and not l.strip().startswith('//')
                     and not l.strip().startswith('/*')
                     and not l.strip().startswith('*')
                     and not l.strip().startswith('#define')
                     and not l.strip().startswith('#ifdef')
                     and not l.strip().startswith('#endif')
                     and not l.strip().startswith('#ifndef')
                     and l.strip() not in ('', '{', '}', 'LAPACK_AUX')
                     and 'FBR_EXPORT' not in l
                     and 'LAPACK_AUX' not in l]
        
        # Count remaining FBR_EXPORT
        remaining = len(re.findall(r'\bFBR_EXPORT\b', content))
        
        if remaining == 0 and not [l for l in code_lines if not re.match(r'^[{}()\s]*$', l)]:
            os.remove(path)
            total_deleted += 1
            print(f"DELETED(empty): {rel}")
            continue
        
        with open(path, 'w', encoding='utf-8', newline='\n') as f:
            f.write(content)
        total_modified += 1
        if removed_names:
            print(f"MODIFIED: {rel}: {removed_names}")

print(f"\n=== Phase 2 Cleanup Summary ===")
print(f"Files modified: {total_modified}")
print(f"Files deleted (now empty): {total_deleted}")
