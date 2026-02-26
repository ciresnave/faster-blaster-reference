"""
append_no_underscore_aliases.py

For each operation listed in missing_impl.txt that has a `funcname_` Fortran
implementation in a source file but lacks a no-underscore `funcname` C alias,
this script appends the alias directly to the SAME source file.

Advantages over a separate alias file:
 - No include path issues (already in the same compilation unit)
 - No forward-declaration issues (funcname_ is defined above the alias)
 - No typedef mismatches (same headers already included)
"""

import re
import os

ROOT = os.path.dirname(os.path.abspath(__file__))

# ── 1. Load missing operations ────────────────────────────────────────────────
with open(os.path.join(ROOT, "missing_impl.txt"), encoding="utf-8") as fh:
    missing_ops = {line.strip() for line in fh if line.strip()}

print(f"Loaded {len(missing_ops)} missing operations")

# ── 2. Collect ALL .c source files ────────────────────────────────────────────
all_c_files = []
for dirpath, dirnames, filenames in os.walk(os.path.join(ROOT, "src")):
    for fname in filenames:
        if fname.endswith(".c"):
            all_c_files.append(os.path.join(dirpath, fname))

print(f"Scanning {len(all_c_files)} source files …")

# ── 3. Find existing no-underscore forms ─────────────────────────────────────
# Regex: function definition starts at beginning of line (non-indented)
# Handles optional macro prefix like BLAS_L2_KERNEL, LAPACK_AUX, etc.
# Also handles non-void return types (double, float, int)
_RET = r'(?:void|double|float|int|size_t)'
nounder_def_re = re.compile(
    r'^(?:[A-Z_]+\w*\s+)*' + _RET + r'\s+([A-Za-z][A-Za-z0-9]*[^_\s(])\s*\(',
    re.MULTILINE
)
existing_no_under: set[str] = set()

for c_file in all_c_files:
    with open(c_file, encoding="utf-8-sig", errors="replace") as fh:
        src = fh.read()
    for m in nounder_def_re.finditer(src):
        existing_no_under.add(m.group(1))

print(f"Found {len(existing_no_under)} existing no-underscore definitions")

# ── 4. Find Fortran _  implementations and their parameter blocks ─────────────
# Maps: bare_name -> (param_block_text, source_file_path)
# Extended: capture return type AND function name for non-void functions
FUNCNAME_PATTERN = re.compile(
    r'^(?:[A-Z_]+\w*\s+)*(?P<ret>void|double|float|int|size_t)\s+(?P<name>[A-Za-z_]\w*)_\s*\(',
    re.MULTILINE
)

underscore_funcs: dict[str, tuple[str, str]] = {}

def extract_param_block(source: str, paren_start: int) -> str:
    """Extract characters from opening '(' to matching closing ')' (inclusive)."""
    depth = 0
    collecting = False
    result = []
    i = paren_start
    while i < len(source):
        ch = source[i]
        if ch == '(':
            depth += 1
            collecting = True
        if collecting:
            result.append(ch)
        if ch == ')' and collecting:
            depth -= 1
            if depth == 0:
                break
        i += 1
    return "".join(result)

for c_file in all_c_files:
    with open(c_file, encoding="utf-8-sig", errors="replace") as fh:
        src = fh.read()
    for m in FUNCNAME_PATTERN.finditer(src):
        bare_name = m.group('name')
        ret_type = m.group('ret')
        if bare_name in underscore_funcs:
            continue
        # Position of '(' in the full source
        paren_pos = m.start() + len(m.group()) - 1  # last char of match is '('
        param_block = extract_param_block(src, paren_pos)
        underscore_funcs[bare_name] = (param_block, ret_type, c_file)

print(f"Found {len(underscore_funcs)} Fortran-convention (_) implementations")

# ── 5. Determine aliases to generate ─────────────────────────────────────────
# Group by source file: {file_path: [(bare_name, param_block), ...]}
to_append: dict[str, list[tuple[str, str]]] = {}

for bare_name, (param_block, ret_type, src_file) in underscore_funcs.items():
    if bare_name in existing_no_under:
        continue
    if bare_name not in missing_ops:
        continue
    to_append.setdefault(src_file, []).append((bare_name, param_block, ret_type))

total_aliases = sum(len(v) for v in to_append.values())
print(f"Aliases to generate across {len(to_append)} source files: {total_aliases}")

# ── 6. Parameter name extractor ───────────────────────────────────────────────
def extract_param_names(param_block: str) -> list[str]:
    """
    Extract parameter names from a parameter block like
    '(const char *uplo, int *n, float _Complex *a, int *lda, int *info)'.

    All Fortran-convention params are pointers, so the name follows the last '*'.
    Falls back to the last identifier for non-pointer params.
    """
    inner = param_block.strip()
    if inner.startswith("("):
        inner = inner[1:]
    if inner.endswith(")"):
        inner = inner[:-1]

    names = []
    for param in inner.split(","):
        param = param.strip()
        if not param:
            continue
        # Try: last '*' followed by identifier
        m = re.search(r'\*\s*(\w+)\s*(?:\[.*?\])?\s*$', param)
        if m:
            names.append(m.group(1))
        else:
            # No pointer: last identifier
            m2 = re.search(r'(\w+)\s*$', param)
            if m2:
                names.append(m2.group(1))
    return names

# ── 7. Append aliases to source files ─────────────────────────────────────────
appended_count = 0
skipped_count = 0

for src_file, aliases in to_append.items():
    with open(src_file, encoding="utf-8-sig", errors="replace") as fh:
        original = fh.read()

    additions = []
    for bare_name, param_block, ret_type in sorted(aliases, key=lambda x: x[0]):
        param_names = extract_param_names(param_block)
        args = ", ".join(param_names)  # empty string for no-param stubs
        if ret_type == 'void':
            body = f"    {bare_name}_({args});\n"
        else:
            body = f"    return {bare_name}_({args});\n"
        alias_code = (
            f"\n/* {bare_name}: no-underscore C alias for Fortran-convention {bare_name}_ */\n"
            f"{ret_type} {bare_name}{param_block} {{\n"
            + body +
            f"}}\n"
        )
        additions.append(alias_code)
        appended_count += 1

    if additions:
        new_content = original.rstrip() + "\n" + "".join(additions)
        with open(src_file, "w", encoding="utf-8") as fh:
            fh.write(new_content)

print(f"\nAppended {appended_count} aliases across {len(to_append)} files")
print(f"Skipped {skipped_count} (empty param lists)")
print()
print("Next steps:")
print("  1. cd build && cmake .. && ninja blas_lapack_reference")
print("  2. python3 check_categories.py")
