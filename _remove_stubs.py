#!/usr/bin/env python3
"""
Remove stub functions from faster-blaster-reference.

A stub is a FBR_EXPORT function whose body does NOTHING except:
  - Cast arguments to void: (void)x;
  - Set *info = -999
  - return -999 or return -1
  - Comments

Stubs should not exist in this project.  Either the function has a real
implementation or it simply doesn't exist yet.

Usage:  python _remove_stubs.py [--dry-run]
"""

import re, os, sys

ROOT = r'C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference'

# --------------------------------------------------------------------------
# Individual files that are 100% stubs — delete entirely
# --------------------------------------------------------------------------
DELETE_FILES = [
    # computational
    'src/lapack/computational/ssytrs.c',
    'src/lapack/computational/sstev.c',
    'src/lapack/computational/sgerqf.c',
    'src/lapack/computational/dstev.c',
    'src/lapack/computational/dsytrs.c',
    'src/lapack/computational/ssytrf.c',
    'src/lapack/computational/ssyev.c',
    'src/lapack/computational/ssytrd.c',
    'src/lapack/computational/dsyev.c',
    'src/lapack/computational/strord.c',
    'src/lapack/computational/dtrord.c',
    'src/lapack/computational/sormbr.c',
    'src/lapack/computational/sormtr.c',
    'src/lapack/computational/dgtsvx.c',
    'src/lapack/computational/sormhr.c',
    'src/lapack/computational/dsprfs.c',
    'src/lapack/computational/dsytrf.c',
    'src/lapack/computational/sgtsvx.c',
    'src/lapack/computational/sgees.c',
    'src/lapack/computational/dgees.c',
    'src/lapack/computational/ztgsen.c',
    'src/lapack/computational/ctgsen.c',
    'src/lapack/computational/stgsen.c',
    'src/lapack/computational/stgsja.c',
    'src/lapack/computational/ztgsja.c',
    'src/lapack/computational/dtgsja.c',
    'src/lapack/computational/dtgsen.c',
    'src/lapack/computational/ctgsja.c',
    # auxiliary
    'src/lapack/auxiliary/cnstb.c',
    'src/lapack/auxiliary/ccon2.c',
    'src/lapack/auxiliary/clagge.c',
]

# --------------------------------------------------------------------------
# Mixed files — remove individual stub functions from within
# --------------------------------------------------------------------------
PROCESS_FILES = [
    'src/lapack/computational/lapack_cblas_wrappers.c',
    'src/lapack/computational/lapack_computational_cblas_wrappers.c',
    'src/lapack/auxiliary/lapack_auxiliary_cblas_wrappers.c',
    'src/lapack/drivers/lapack_drivers_cblas_wrappers.c',
    'src/lapack/drivers/gesv_ref.c',
    'src/lapack/drivers/sysv_ref.c',
]

# --------------------------------------------------------------------------
# C parser — find top-level { } blocks
# --------------------------------------------------------------------------

def find_function_blocks(text):
    """
    Yield (preamble_start, open_brace, close_brace_plus1) for every
    top-level brace block in the C source.  Comment and string contents
    are skipped so nested braces are handled correctly.
    """
    n = len(text)
    i = 0
    prev_end = 0

    while i < n:
        c = text[i]

        # Skip block comments
        if c == '/' and i + 1 < n and text[i+1] == '*':
            end = text.find('*/', i + 2)
            i = end + 2 if end != -1 else n
            continue

        # Skip line comments
        if c == '/' and i + 1 < n and text[i+1] == '/':
            end = text.find('\n', i + 2)
            i = (end + 1) if end != -1 else n
            continue

        # Skip string literals
        if c == '"':
            i += 1
            while i < n:
                if text[i] == '\\':
                    i += 2
                elif text[i] == '"':
                    i += 1
                    break
                else:
                    i += 1
            continue

        # Skip char literals
        if c == "'":
            i += 1
            while i < n:
                if text[i] == '\\':
                    i += 2
                elif text[i] == "'":
                    i += 1
                    break
                else:
                    i += 1
            continue

        if c == '{':
            preamble_start = prev_end
            open_brace = i
            depth = 1
            i += 1
            while i < n and depth > 0:
                cc = text[i]
                if cc == '/' and i + 1 < n and text[i+1] == '*':
                    end = text.find('*/', i + 2)
                    i = end + 2 if end != -1 else n
                    continue
                if cc == '/' and i + 1 < n and text[i+1] == '/':
                    end = text.find('\n', i + 2)
                    i = (end + 1) if end != -1 else n
                    continue
                if cc == '"':
                    i += 1
                    while i < n:
                        if text[i] == '\\':
                            i += 2
                        elif text[i] == '"':
                            i += 1
                            break
                        else:
                            i += 1
                    continue
                if cc == "'":
                    i += 1
                    while i < n:
                        if text[i] == '\\':
                            i += 2
                        elif text[i] == "'":
                            i += 1
                            break
                        else:
                            i += 1
                    continue
                if cc == '{':
                    depth += 1
                elif cc == '}':
                    depth -= 1
                i += 1

            close_plus1 = i
            yield (preamble_start, open_brace, close_plus1)
            prev_end = close_plus1
            continue

        i += 1

    return prev_end


def final_tail(text, blocks):
    """Return text after the last block."""
    if not blocks:
        return text
    last_end = blocks[-1][2]
    return text[last_end:]


# --------------------------------------------------------------------------
# Stub detector
# --------------------------------------------------------------------------

# After removing comments and splitting on ';', lines that belong to a stub.
# NOTE: trailing ';' is stripped from each token before matching (see is_stub_body).
_STUB_LINE_PATTERNS = [
    re.compile(r'^\(void\)\s*[*]?\s*\w+\s*$'),          # (void)x  or  (void)*x
    re.compile(r'^\(void\)\s*\([^)]+\)\s*$'),            # (void)(expr)
    re.compile(r'^[*]?\s*info\s*=\s*-999\s*$'),          # *info = -999
    re.compile(r'^return\s*-999\s*$'),                   # return -999
    re.compile(r'^return\s*-1\s*$'),                     # return -1
    re.compile(r'^return\s*$'),                          # bare return;
    re.compile(r'^if\s*\(\s*[*]?\s*\w*info\b'),         # if (info...)  (prefix match)
    re.compile(r'^[{}]\s*$'),                            # lone brace
    re.compile(r'^$'),                                   # blank
]

def _remove_comments(text):
    text = re.sub(r'/\*.*?\*/', ' ', text, flags=re.DOTALL)
    text = re.sub(r'//[^\n]*', ' ', text)
    return text

def is_stub_body(body_inner):
    """Return True iff every statement in the function body is stub-pattern."""
    clean = _remove_comments(body_inner)
    # Normalise: split at ';' so multi-statement lines are handled
    clean = clean.replace(';', ';\n')
    # Strip trailing ';' that remains after the split, then discard blanks
    lines = [tok.strip().rstrip(';').strip() for tok in clean.split('\n')]
    lines = [l for l in lines if l]

    if not lines:
        return True   # empty body after FBR_EXPORT = empty stub

    for line in lines:
        if any(p.match(line) for p in _STUB_LINE_PATTERNS):
            continue
        return False  # found a non-stub statement

    return True


def has_fbr_export(preamble):
    clean = _remove_comments(preamble)
    return 'FBR_EXPORT' in clean


# --------------------------------------------------------------------------
# File processor
# --------------------------------------------------------------------------

def process_file(text):
    """
    Return (new_text, list_of_removed_signatures).
    """
    block_list = list(find_function_blocks(text))
    if not block_list:
        return text, []

    removed_sigs = []
    out = []

    for (pre_start, op, cl) in block_list:
        preamble = text[pre_start:op]
        body_with_braces = text[op:cl]
        body_inner = body_with_braces[1:-1]

        if has_fbr_export(preamble) and is_stub_body(body_inner):
            # Removed.  Keep ONLY the content before this stub's own comment.
            # Trim back through blank lines and the trailing comment block.
            trimmed = _trim_stub_preamble(preamble)
            out.append(trimmed)
            # Record a short signature for reporting
            sig = _short_sig(preamble)
            removed_sigs.append(sig)
        else:
            out.append(preamble + body_with_braces)

    # Append trailing text after the last block
    if block_list:
        last_end = block_list[-1][2]
        out.append(text[last_end:])

    new_text = ''.join(out)
    # Collapse 3+ consecutive blank lines to 2
    new_text = re.sub(r'\n{4,}', '\n\n\n', new_text)
    return new_text, removed_sigs


def _trim_stub_preamble(preamble):
    """
    Remove the stub's own leading comment from the preamble, keeping only
    whitespace/content that belonged to the previous function's tail.
    """
    stripped = preamble.rstrip()
    # Walk back over the trailing comment block belonging to this stub
    # A function comment starts with /* on its own line (or with only spaces before it)
    pos = len(stripped)
    # Find the last block comment
    last_close = stripped.rfind('*/')
    if last_close != -1:
        last_open = stripped.rfind('/*', 0, last_close)
        if last_open != -1:
            # Check that nothing meaningful follows the comment (only whitespace + signature)
            after_comment = stripped[last_close+2:].strip()
            # after_comment is the function signature; if it has FBR_EXPORT it's this stub's sig
            if 'FBR_EXPORT' in after_comment or after_comment == '':
                # Remove from last_open backwards
                result = stripped[:last_open].rstrip()
                return (result + '\n') if result else ''
    # No block comment found — just strip the signature line(s)
    # Remove lines containing FBR_EXPORT backwards
    lines = stripped.split('\n')
    while lines:
        last = lines[-1].strip()
        if 'FBR_EXPORT' in last or (lines[-1].strip() and not lines[-1].strip().startswith('/')):
            lines.pop()
        else:
            break
    result = '\n'.join(lines).rstrip()
    return (result + '\n') if result else ''


def _short_sig(preamble):
    """Extract a short one-line signature from the preamble for reporting."""
    clean = _remove_comments(preamble)
    # Find the FBR_EXPORT line
    for line in reversed(clean.split('\n')):
        line = line.strip()
        if 'FBR_EXPORT' in line:
            return line[:120]
    return preamble.strip()[:80]


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------

def main():
    dry_run = '--dry-run' in sys.argv

    print("=" * 70)
    print("faster-blaster-reference  stub removal")
    print("=" * 70)

    # Phase 1: delete whole files
    total_deleted = 0
    print("\n--- Phase 1: Delete entire stub files ---")
    for rel in DELETE_FILES:
        path = os.path.join(ROOT, rel.replace('/', os.sep))
        if os.path.exists(path):
            if not dry_run:
                os.remove(path)
            print(f"  {'[DRY]' if dry_run else 'DEL '} {rel}")
            total_deleted += 1
        else:
            print(f"  SKIP (not found): {rel}")

    # Phase 2: strip stubs from mixed files
    total_stubs_removed = 0
    print("\n--- Phase 2: Remove stub functions from mixed files ---")
    for rel in PROCESS_FILES:
        path = os.path.join(ROOT, rel.replace('/', os.sep))
        if not os.path.exists(path):
            print(f"  SKIP (not found): {rel}")
            continue

        with open(path, 'r', encoding='utf-8', errors='replace') as f:
            original = f.read()

        new_text, removed = process_file(original)

        if not removed:
            print(f"  OK   {rel} (no stubs found)")
            continue

        print(f"\n  {'[DRY] ' if dry_run else ''}PROCESSED {rel}: removed {len(removed)} stub(s)")
        for sig in removed:
            print(f"    - {sig}")

        if not dry_run:
            with open(path, 'w', encoding='utf-8', newline='\n') as f:
                f.write(new_text)

        total_stubs_removed += len(removed)

    print("\n" + "=" * 70)
    print(f"Files deleted:        {total_deleted}")
    print(f"Stub functions removed: {total_stubs_removed}")
    if dry_run:
        print("[DRY RUN — no files were modified]")
    print("=" * 70)


if __name__ == '__main__':
    main()
