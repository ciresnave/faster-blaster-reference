#!/usr/bin/env python3
"""
Phase 3: Remove FBR_EXPORT functions that call now-undefined symbols.
Also remove their extern declarations.
"""
import os, re

SRC_DIR = r'c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src'

# The symbols that are now undefined (removed stubs that others depend on)
# Add newly removed ScaLAPACK functions from Phase 3 pass
UNDEFINED = {
    'slauum_', 'dlauum_', 'clauum_', 'zlauum_',
    'ssygvd_', 'dsygvd_', 'ssygvx_', 'dsygvx_',
    'cggev_', 'zggev_', 'cggevx_', 'zggevx_',
    'sgelsy_', 'dgelsy_', 'cgelsy_', 'zgelsy_',
    'cptsv_', 'zptsv_',
    'pspttrf_', 'pdpttrf_',
    # Phase 3 removed these, now alias wrappers that call them need cleanup:
    'pcggev_', 'pzggev_', 'pcggevx_', 'pzggevx_',
    'pssygvd_', 'pdsygvd_', 'pssygvx_', 'pdsygvx_',
    'pslauum_', 'pdlauum_', 'pclauum_', 'pzlauum_',
    'pcptsv_', 'pzptsv_',
    'psgelsy_', 'pdgelsy_', 'pcgelsy_', 'pzgelsy_',
    'pcpttrf_', 'pzpttrf_',  # cascading from pspttrf_/pdpttrf_ removal
}

# Match a full function with { body containing nested braces (using a block-counting approach)
# We need to handle functions with nested {}

def find_fbr_export_functions(content):
    """Find all FBR_EXPORT function spans: (start, end, name, body)."""
    results = []
    # Find each 'FBR_EXPORT' occurrence
    pattern = re.compile(r'FBR_EXPORT\s+\w[\w\s*]*\s+(\w+)\s*\([^)]*\)\s*\{', re.DOTALL)
    for m in pattern.finditer(content):
        name = m.group(1)
        # Find matching closing brace
        brace_pos = m.end() - 1  # position of the opening {
        depth = 1
        pos = brace_pos + 1
        while pos < len(content) and depth > 0:
            if content[pos] == '{':
                depth += 1
            elif content[pos] == '}':
                depth -= 1
            pos += 1
        end = pos  # position after the closing }
        body = content[brace_pos+1:pos-1]
        results.append((m.start(), end, name, body))
    return results


def body_calls_undefined(body, undefined):
    """Check if function body calls any of the undefined symbols."""
    for sym in undefined:
        # Look for: sym( or sym ; - but not as part of a longer identifier
        if re.search(r'\b' + re.escape(sym) + r'\s*\(', body):
            return sym
    return None


def process_file(path, undefined):
    with open(path, encoding='utf-8', errors='replace') as f:
        content = f.read()
    
    original = content
    removed = []
    
    # Find all FBR_EXPORT functions
    functions = find_fbr_export_functions(content)
    
    # Find ones that call undefined symbols - remove largest spans first
    to_remove = []
    for (start, end, name, body) in functions:
        called = body_calls_undefined(body, undefined)
        if called:
            to_remove.append((start, end, name, called))
    
    if not to_remove:
        return False, []
    
    # Remove from end to start to preserve positions
    for (start, end, name, called) in sorted(to_remove, key=lambda x: x[0], reverse=True):
        # Also remove any preceding comment line(s)
        pre_start = start
        # Scan backwards to remove comment lines
        i = start - 1
        while i >= 0 and content[i] in ' \t\n':
            i -= 1
        if i >= 2 and content[i] == '/' and content[i-1] == '*':
            # Go back to find start of comment
            j = i
            while j >= 1 and not (content[j-1] == '/' and content[j] == '*'):
                j -= 1
            if j > 0:
                pre_start = j - 1
        
        content = content[:pre_start] + content[end:]
        removed.append(f'{name} (calls {called})')
    
    # Also remove extern declarations for undefined symbols
    for sym in undefined:
        content = re.sub(
            r'extern\s+\w[\w\s*]*\s+' + re.escape(sym) + r'\s*\([^;]*\);\s*\n?',
            '',
            content
        )
    
    # Clean up multiple blank lines
    content = re.sub(r'\n{4,}', '\n\n\n', content)
    
    if content == original:
        return False, []
    
    with open(path, 'w', encoding='utf-8', newline='\n') as f:
        f.write(content)
    
    return True, removed


total_modified = 0
total_removed = 0

for root, dirs, files in os.walk(SRC_DIR):
    for fname in sorted(files):
        if not fname.endswith('.c'):
            continue
        path = os.path.join(root, fname)
        modified, removed = process_file(path, UNDEFINED)
        if modified:
            rel = os.path.relpath(path, os.path.dirname(SRC_DIR))
            print(f"MODIFIED: {rel}: {removed}")
            total_modified += 1
            total_removed += len(removed)

print(f"\n=== Phase 3 Summary ===")
print(f"Files modified: {total_modified}")
print(f"Functions removed: {total_removed}")
