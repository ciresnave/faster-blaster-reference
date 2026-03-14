#!/usr/bin/env python3
"""
fix_ref_exports.py

Eliminates wasteful _ref export symbols from faster-blaster-reference.

Strategy:
  A) BLAS Level 1 files (src/blas/level1/*.c):
       - If cblas_* wrapper calls _ref with SAME arguments (no *ptr dereference):
           -> Inline _ref body into cblas_*, remove _ref function
       - If cblas_* wrapper calls _ref with *ptr dereference (alpha pointer case):
           -> Add 'static ' before _ref function (unexported, compiler inlines it)
       - For idamax/icamax variants (0-based conversion):
           -> Inline the body, adjust the return by -1 in it
  B) All other files that define function(s) with FBR_EXPORT *_ref pattern:
       - Remove 'FBR_EXPORT ' decorator from *_ref function definitions
       - This covers LAPACK *_ref.c files and BLAS L2/L3 files
"""

import os
import re
import sys

ROOT = r'c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference'
SRC = os.path.join(ROOT, 'src')

def find_function_body(content, func_name):
    """
    Find the full source range of a function definition (from the start of
    the return-type keyword before func_name, through the closing brace).
    Returns (start_idx, end_idx) into content, or None.
    The start_idx points to the first character of the return type / decorator
    (including any BLAS_L?_KERNEL or similar attribute on a preceding line).
    The end_idx is one past the closing '}'.
    """
    # Known decorator macros that appear on the line BEFORE the return type
    # Optional leading 'static ' is included so dm.start() covers the whole prefix
    decorator_re = re.compile(
        r'((?:static\s+)?(?:BLAS_L[123]_KERNEL|LAPACK_KERNEL|FBR_EXPORT))[ \t]*\n'
    )

    # Find the function name followed by '('
    pattern = re.compile(r'\b' + re.escape(func_name) + r'\s*\(')
    for m in pattern.finditer(content):
        # Walk backward to find the start of the return type / decorator
        start = m.start()
        # Walk back past whitespace and non-; non-} chars to find the
        # beginning of the declaration line
        i = start - 1
        while i >= 0 and content[i] in ' \t':
            i -= 1
        # If preceded by ']' (attribute like [[gnu::...]]), walk back further
        if i >= 0 and content[i] == ']':
            depth = 0
            while i >= 0:
                if content[i] == ']':
                    depth += 1
                elif content[i] == '[':
                    depth -= 1
                    if depth == 0:
                        i -= 1
                        break
                i -= 1
            while i >= 0 and content[i] in ' \t':
                i -= 1
        # Now walk back to beginning of the line / after a ';' or '}'
        while i >= 0 and content[i] not in ';\n}':
            i -= 1
        decl_start = i + 1

        # Check if the line immediately before decl_start is a decorator
        # e.g. "BLAS_L1_KERNEL\n" — include it in the range
        if decl_start > 0:
            preceding = content[:decl_start]
            dm = decorator_re.search(preceding)
            if dm and dm.end() == decl_start:
                # The decorator ends exactly at decl_start → include it
                decl_start = dm.start()

        # Find the opening brace
        brace_pos = content.find('{', m.end())
        if brace_pos == -1:
            continue
        # Verify this is a definition not a declaration (no ';' before '{')
        between = content[m.end():brace_pos]
        if ';' in between:
            continue

        # Find matching closing brace
        depth = 1
        pos = brace_pos + 1
        while pos < len(content) and depth > 0:
            if content[pos] == '{':
                depth += 1
            elif content[pos] == '}':
                depth -= 1
            pos += 1

        end = pos  # one past the closing '}'
        # Skip trailing newline
        if end < len(content) and content[end] == '\n':
            end += 1

        return (decl_start, end)
    return None


def extract_body(content, start, end):
    """Extract the text content[start:end]."""
    return content[start:end]


def get_function_body_text(func_text):
    """
    Given the full text of a function definition, extract just the body
    (the content between the outermost { }).
    Returns the body text including the braces.
    """
    start = func_text.index('{')
    depth = 1
    pos = start + 1
    while pos < len(func_text) and depth > 0:
        if func_text[pos] == '{':
            depth += 1
        elif func_text[pos] == '}':
            depth -= 1
        pos += 1
    return func_text[start:pos]


def is_simple_wrapper(wrapper_text, ref_name):
    """
    Check if the cblas_ wrapper body is EXACTLY one statement:
        [return] ref_name(arg1, arg2, ...);
    where none of the arguments use pointer dereference (*arg).
    Returns 'simple', 'deref', or None (not a recognised pattern).
    """
    body = get_function_body_text(wrapper_text)
    # Strip block/line comments
    body_clean = re.sub(r'/\*.*?\*/', '', body, flags=re.DOTALL)
    body_clean = re.sub(r'//[^\n]*', '', body_clean)
    # Extract inner content between the outermost { }
    inner = body_clean.strip()[1:-1].strip()   # remove leading '{' and trailing '}'

    # The entire body must be exactly: [return] ref_name(args);
    # Nothing else (no *result = ..., no - 1, no cast, no extra statements)
    simple_re = re.compile(
        r'^(return\s+)?' + re.escape(ref_name) + r'\s*\([^;]*\)\s*;$',
        re.DOTALL
    )
    if not simple_re.match(inner.strip()):
        # Not a simple direct-forward wrapper — make _ref static instead
        return 'make_static'

    # Extract the argument list to check for pointer dereferences
    call_m = re.search(re.escape(ref_name) + r'\s*\(([^;]*)\)', inner)
    call_args = call_m.group(1) if call_m else ''
    if re.search(r'\*[a-zA-Z_]', call_args):
        return 'deref'
    return 'simple'


def get_function_params(func_text):
    """Extract parameter list as a string from a function definition text."""
    m = re.search(r'\(([^)]*)\)', func_text)
    if m:
        return m.group(1)
    return ''


def process_blas_l1_file(filepath, dry_run=False):
    """
    Process a BLAS level1 source file.
    Returns (changed: bool, action_log: str)
    """
    with open(filepath, 'r', encoding='utf-8') as f:
        content = f.read()

    original = content
    log = []

    # Find all _ref function definitions (non-cblas, non-Fortran)
    # Naming: <name>_ref (NOT cblas_ prefix, NOT ending in just _)
    ref_fn_re = re.compile(r'\b([a-zA-Z][a-zA-Z0-9_]*)_ref\s*\(')
    ref_funcs = set()
    for m in ref_fn_re.finditer(content):
        name = m.group(1) + '_ref'
        # Make sure this is a definition (has a body), not just a call
        loc = find_function_body(content, name)
        if loc:
            ref_funcs.add(name)

    for ref_name in sorted(ref_funcs):
        base_name = ref_name[:-4]  # strip _ref suffix
        cblas_name = 'cblas_' + base_name

        # Find cblas_ wrapper
        cblas_loc = find_function_body(content, cblas_name)
        if not cblas_loc:
            # No matching cblas_ wrapper in this file — just unexport _ref
            ref_loc = find_function_body(content, ref_name)
            if ref_loc is None:
                continue
            ref_text = content[ref_loc[0]:ref_loc[1]]
            if 'FBR_EXPORT' in ref_text and 'static' not in ref_text[:ref_text.index(ref_name)]:
                # Remove FBR_EXPORT
                new_ref = ref_text.replace('FBR_EXPORT ', '', 1)
                content = content[:ref_loc[0]] + new_ref + content[ref_loc[1]:]
                log.append(f'  Removed FBR_EXPORT from {ref_name} (no cblas_ wrapper found)')
            continue

        cblas_text = content[cblas_loc[0]:cblas_loc[1]]
        wrapper_kind = is_simple_wrapper(cblas_text, ref_name)

        if wrapper_kind is None:
            log.append(f'  SKIP {ref_name}: cblas_ wrapper not recognized')
            continue
        if wrapper_kind == 'make_static':
            wrapper_kind = 'deref'  # treat same

        # Re-find locations (content may have been modified)
        ref_loc = find_function_body(content, ref_name)
        if ref_loc is None:
            continue
        ref_text = content[ref_loc[0]:ref_loc[1]]

        if wrapper_kind == 'simple':
            # Full merge: replace cblas_ wrapper with _ref body, remove _ref
            ref_body = get_function_body_text(ref_text)

            # Re-find cblas_ location (after any earlier modifications)
            cblas_loc2 = find_function_body(content, cblas_name)
            if cblas_loc2 is None:
                continue
            cblas_text2 = content[cblas_loc2[0]:cblas_loc2[1]]

            # Build new cblas_ function: keep cblas_ signature, use _ref body
            # Find the opening { in cblas_ and replace from there
            cblas_open = cblas_text2.index('{')
            new_cblas = cblas_text2[:cblas_open] + ref_body
            # Preserve trailing newline
            if cblas_text2.endswith('\n') and not new_cblas.endswith('\n'):
                new_cblas += '\n'

            # Replace cblas_ wrapper first
            content = content[:cblas_loc2[0]] + new_cblas + content[cblas_loc2[1]:]

            # Now remove the _ref definition (re-find after content change)
            ref_loc2 = find_function_body(content, ref_name)
            if ref_loc2:
                # Remove _ref block and preceding blank line if any
                remove_start = ref_loc2[0]
                remove_end = ref_loc2[1]
                # Remove a blank line before if present
                if remove_start > 0 and content[remove_start-1] == '\n':
                    if remove_start > 1 and content[remove_start-2] == '\n':
                        remove_start -= 1
                content = content[:remove_start] + content[remove_end:]

            # Fix any remaining calls to ref_name in this file
            # (e.g., Fortran wrappers like name_() that also called _ref)
            ref_call_re = re.compile(r'\b' + re.escape(ref_name) + r'\s*\(')
            if ref_call_re.search(content):
                content = ref_call_re.sub(cblas_name + '(', content)
                log.append(f'  Updated remaining {ref_name}() calls -> {cblas_name}()')

                # If cblas_name is now called before its definition, add a forward decl.
                # Only needed if no prototype (ending with ';') already exists before
                # the definition (whether via header or explicit decl).
                cblas_loc_final = find_function_body(content, cblas_name)
                if cblas_loc_final:
                    first_call_pos = content.find(cblas_name + '(')
                    if first_call_pos < cblas_loc_final[0]:
                        # Check for a genuine forward declaration (function prototype).
                        # Must start at line beginning (^[\t ]*) and NOT be a 'return'
                        # statement. This avoids matching calls like
                        # "    return cblas_xxx(...);"
                        fwd_re = re.compile(
                            r'(?m)^[ \t]*(?:FBR_EXPORT\s+)?(?!return)'
                            r'[\w_]+(?:[\s\*]+[\w_]+)*\s+'
                            + re.escape(cblas_name)
                            + r'\s*\([^;{]*\)\s*;')
                        has_fwd_decl = bool(fwd_re.search(
                            content[:cblas_loc_final[0]]))
                        if not has_fwd_decl:
                            cblas_fn_text = content[cblas_loc_final[0]:cblas_loc_final[1]]
                            open_brace = cblas_fn_text.index('{')
                            cblas_sig = cblas_fn_text[:open_brace].strip()
                            forward_decl = cblas_sig + ';\n'
                            # Insert after last #include before the first call
                            includes = list(re.finditer(r'#include\s+\S+[^\n]*\n',
                                                        content[:first_call_pos]))
                            insert_pos = includes[-1].end() if includes else 0
                            content = (content[:insert_pos]
                                       + '\n' + forward_decl
                                       + content[insert_pos:])
                            log.append(f'  Added forward decl for {cblas_name}')

            log.append(f'  MERGED: {ref_name} -> {cblas_name}')

        elif wrapper_kind == 'deref':
            # These _ref functions have no FBR_EXPORT so are already NOT exported.
            # Making them static would break cross-TU calls within the library.
            # Only act if FBR_EXPORT is present (remove it).
            ref_loc2 = find_function_body(content, ref_name)
            if ref_loc2 is None:
                continue
            ref_text2 = content[ref_loc2[0]:ref_loc2[1]]
            decl_part = ref_text2[:ref_text2.index(ref_name)]
            if 'FBR_EXPORT' in decl_part:
                new_ref = ref_text2.replace('FBR_EXPORT ', '', 1)
                content = content[:ref_loc2[0]] + new_ref + content[ref_loc2[1]:]
                log.append(f'  Removed FBR_EXPORT from {ref_name} (deref wrapper)')
            else:
                log.append(f'  SKIP: {ref_name} (deref, no FBR_EXPORT, already unexported)')

    if content != original:
        if not dry_run:
            with open(filepath, 'w', encoding='utf-8', newline='\n') as f:
                f.write(content)
        return True, '\n'.join(log)
    return False, '\n'.join(log) if log else ''


def process_other_file(filepath, dry_run=False):
    """
    For non-BLAS-L1 files: remove FBR_EXPORT from *_ref function definitions.
    Returns (changed: bool, action_log: str)
    """
    with open(filepath, 'r', encoding='utf-8') as f:
        content = f.read()

    original = content
    log = []

    # Find all FBR_EXPORT ... funcname_ref( definitions
    # Pattern: FBR_EXPORT <type> <name>_ref(
    export_ref_re = re.compile(
        r'(FBR_EXPORT\s+)([\w\s\*]+?\s+\w+_ref\s*\()',
        re.DOTALL
    )

    def remove_export(m):
        ref_fname = re.search(r'(\w+_ref)\s*\(', m.group(2))
        if ref_fname:
            log.append(f'  Removed FBR_EXPORT from {ref_fname.group(1)}')
        return m.group(2)

    new_content = export_ref_re.sub(remove_export, content)

    if new_content != original:
        if not dry_run:
            with open(filepath, 'w', encoding='utf-8', newline='\n') as f:
                f.write(new_content)
        return True, '\n'.join(log)
    return False, ''


def main():
    dry_run = '--dry-run' in sys.argv
    verbose = '--verbose' in sys.argv or dry_run

    l1_dir = os.path.join(SRC, 'blas', 'level1')
    l1_changed = 0
    l1_total = 0
    merged_refs = {}  # ref_name -> cblas_name for all merged functions

    print("=== Processing BLAS Level 1 files ===")
    for fname in sorted(os.listdir(l1_dir)):
        if not fname.endswith('.c'):
            continue
        fpath = os.path.join(l1_dir, fname)
        l1_total += 1
        changed, log = process_blas_l1_file(fpath, dry_run=dry_run)
        if changed:
            l1_changed += 1
            if verbose or True:
                print(f"{fname}:")
                print(log)
            # Track which _ref names were merged (deleted)
            for line in log.split('\n'):
                m = re.match(r'\s+MERGED:\s+(\w+_ref)\s+->\s+(\w+)', line)
                if m:
                    merged_refs[m.group(1)] = m.group(2)
        elif verbose and log:
            print(f"{fname}: {log}")

    print(f"\nBLAS L1: {l1_changed}/{l1_total} files modified")

    # Cross-file cleanup: update any L1 file that still calls a now-deleted _ref
    if merged_refs:
        print("\n=== Fixing cross-file callers of merged (deleted) _ref functions ===")
        for fname in sorted(os.listdir(l1_dir)):
            if not fname.endswith('.c'):
                continue
            fpath = os.path.join(l1_dir, fname)
            with open(fpath, 'r', encoding='utf-8') as f:
                content = f.read()
            original = content
            updates = []
            for ref_name, cblas_name in merged_refs.items():
                ref_call_re = re.compile(r'\b' + re.escape(ref_name) + r'\s*\(')
                if ref_call_re.search(content):
                    content = ref_call_re.sub(cblas_name + '(', content)
                    updates.append(f'  {ref_name}() -> {cblas_name}()')
            if content != original:
                if not dry_run:
                    with open(fpath, 'w', encoding='utf-8', newline='\n') as f:
                        f.write(content)
                print(f"{fname}:")
                for u in updates:
                    print(u)

    # Process all other source files (remove FBR_EXPORT from _ref definitions)
    print("\n=== Removing FBR_EXPORT from _ref in non-L1 files ===")
    other_changed = 0
    other_total = 0

    for dirpath, dirnames, filenames in os.walk(SRC):
        # Skip level1 (already handled)
        if os.path.join(SRC, 'blas', 'level1') in dirpath:
            continue
        for fname in sorted(filenames):
            if not fname.endswith('.c'):
                continue
            fpath = os.path.join(dirpath, fname)
            other_total += 1
            changed, log = process_other_file(fpath, dry_run=dry_run)
            if changed:
                other_changed += 1
                rel = os.path.relpath(fpath, ROOT)
                print(f"{rel}:")
                print(log)

    print(f"\nOther files: {other_changed}/{other_total} files modified")


if __name__ == '__main__':
    main()
