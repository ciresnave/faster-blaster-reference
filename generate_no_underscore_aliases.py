"""
generate_no_underscore_aliases.py

Scans all .c source files for Fortran-convention function definitions
of the form `void funcname_(...)`, then generates no-underscore C alias
wrapper implementations (and header declarations) for any function that
appears in missing_impl.txt but lacks a direct `void funcname(...)`.

Outputs:
  src/lapack/lapack_no_underscore_aliases.c   -- LAPACK aliases
  src/scalapack/scalapack_no_underscore_aliases.c -- ScaLAPACK aliases
  (header declarations written into lapack_forward_decls.h and
   scalapack_reference.h)
"""

import re
import os
import glob

ROOT = os.path.dirname(os.path.abspath(__file__))

# ── 1. Load list of operations that are missing (token-based) ─────────────────
missing_file = os.path.join(ROOT, "missing_impl.txt")
if not os.path.exists(missing_file):
    print("ERROR: missing_impl.txt not found. Run check_categories.py first.")
    raise SystemExit(1)

with open(missing_file, encoding="utf-8") as fh:
    missing_ops = {line.strip() for line in fh if line.strip()}

print(f"Loaded {len(missing_ops)} missing operations from missing_impl.txt")

# ── 2. Collect ALL .c source files ────────────────────────────────────────────
all_c_files = []
for dirpath, dirnames, filenames in os.walk(os.path.join(ROOT, "src")):
    for fname in filenames:
        if fname.endswith(".c"):
            all_c_files.append(os.path.join(dirpath, fname))

print(f"Scanning {len(all_c_files)} source files …")

# ── 3. Parse every file for `void name_(...) {` blocks ───────────────────────
# We'll collect: {bare_name: {'sig_lines': [...], 'file': path}}
# sig_lines = all text from `void name_(` up to and including `) {`

funcname_re = re.compile(r'^(void)\s+([A-Za-z_]\w*)_\s*\(', re.MULTILINE)

# Map: funcname (without trailing _) -> (param_lines_text, source_file)
underscore_funcs: dict[str, tuple[str, str]] = {}

def extract_param_block(source: str, match_start: int) -> str:
    """Return everything between the opening '(' and the closing ') {' or ')\\n{'."""
    depth = 0
    collecting = False
    result = []
    i = match_start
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
    return "".join(result)  # includes the leading ( and trailing )

for c_file in all_c_files:
    with open(c_file, encoding="utf-8", errors="replace") as fh:
        src = fh.read()

    for m in funcname_re.finditer(src):
        bare_name = m.group(2)  # e.g. "psormqr"
        if bare_name in underscore_funcs:
            continue  # first occurrence wins
        param_block = extract_param_block(src, m.start() + m.group().index("("))
        underscore_funcs[bare_name] = (param_block, c_file)

print(f"Found {len(underscore_funcs)} Fortran-convention (_) functions")

# ── 4. Find which functions already have no-underscore forms ─────────────────
nounder_re = re.compile(r'^void\s+([A-Za-z_]\w*[^_])\s*\(', re.MULTILINE)
existing_no_under: set[str] = set()

for c_file in all_c_files:
    with open(c_file, encoding="utf-8", errors="replace") as fh:
        src = fh.read()
    for m in nounder_re.finditer(src):
        existing_no_under.add(m.group(1))

print(f"Found {len(existing_no_under)} existing no-underscore function definitions")

# ── 5. Determine which aliases to generate ───────────────────────────────────
# We want: ops that are in missing_ops AND have an underscore form AND lack a
# no-underscore form.  We also add any underscore-func whose bare name is in
# missing_ops even if the check_categories script didn't list them (belt+suspenders).

to_generate_lapack: dict[str, str] = {}   # bare_name -> param_block
to_generate_scalap: dict[str, str] = {}

for bare_name, (param_block, src_file) in underscore_funcs.items():
    if bare_name in existing_no_under:
        continue  # already has no-underscore form

    # Only generate for ops that are actually listed as missing
    if bare_name not in missing_ops:
        continue

    # Classify by prefix
    if re.match(r'^p[sdcz]|^pc|^pz', bare_name):
        to_generate_scalap[bare_name] = param_block
    else:
        to_generate_lapack[bare_name] = param_block

print(f"Aliases to generate — LAPACK: {len(to_generate_lapack)}, "
      f"ScaLAPACK: {len(to_generate_scalap)}")

# ── 6. Parameter-name extractor ──────────────────────────────────────────────
def extract_param_names(param_block: str) -> list[str]:
    """
    Given a string like '(const char *uplo, int *n, float _Complex *a, int *info)'
    return ['uplo', 'n', 'a', 'info'].

    Strategy: all Fortran-convention parameters are pass-by-pointer, so the
    parameter name is always the \w+ immediately following the last '*'.
    """
    # Remove outer parens
    inner = param_block.strip()
    if inner.startswith("("):
        inner = inner[1:]
    if inner.endswith(")"):
        inner = inner[:-1]

    # Split by comma (but be careful of nested parens — there are none in LAPACK)
    names = []
    for param in inner.split(","):
        param = param.strip()
        if not param:
            continue
        # Find the last identifier after the last '*'
        m = re.search(r'\*\s*(\w+)\s*$', param)
        if m:
            names.append(m.group(1))
        else:
            # No pointer — rare in Fortran ABI but handle it (e.g. void foo_(int n))
            m2 = re.search(r'(\w+)\s*$', param)
            if m2:
                names.append(m2.group(1))
    return names

# ── 7. Code generators ────────────────────────────────────────────────────────
def make_alias_impl(bare_name: str, param_block: str) -> str:
    """Generate a C forwarding alias like:
        void bare_name(PARAMS) {
            bare_name_(ARGS);
        }
    """
    param_names = extract_param_names(param_block)
    args = ", ".join(param_names)
    return (
        f"void {bare_name}{param_block} {{\n"
        f"    {bare_name}_{param_block.split('(')[0].strip()}({args});\n"
        f"}}\n"
    )

def make_alias_impl_v2(bare_name: str, param_block: str) -> str:
    """More robust version that reconstructs the signature cleanly."""
    param_names = extract_param_names(param_block)
    args = ", ".join(param_names)
    # param_block starts with '(' and ends with ')'
    return (
        f"void {bare_name}{param_block} {{\n"
        f"    {bare_name}_({args});\n"
        f"}}\n"
    )

def make_decl(bare_name: str, param_block: str) -> str:
    """Generate a C header declaration."""
    return f"void {bare_name}{param_block};\n"

# ── 8. Write LAPACK alias source file ─────────────────────────────────────────
lapack_alias_file = os.path.join(ROOT, "src", "lapack", "lapack_no_underscore_aliases.c")
os.makedirs(os.path.dirname(lapack_alias_file), exist_ok=True)

lapack_decls: list[str] = []

if to_generate_lapack:
    lines = [
        "/**\n",
        " * @file lapack_no_underscore_aliases.c\n",
        " * @brief No-underscore C aliases for LAPACK Fortran-convention wrappers\n",
        " *\n",
        " * Auto-generated by generate_no_underscore_aliases.py\n",
        " *\n",
        " * Each function `funcname(...)` simply forwards to `funcname_(...)` which\n",
        " * contains the actual implementation in pass-by-reference Fortran convention.\n",
        " */\n",
        "\n",
        "#include \"lapack_forward_decls.h\"\n",
        "\n",
    ]
    for bare_name in sorted(to_generate_lapack):
        pb = to_generate_lapack[bare_name]
        impl = make_alias_impl_v2(bare_name, pb)
        lines.append(f"/* {bare_name} -- no-underscore C alias */\n")
        lines.append(impl)
        lines.append("\n")
        lapack_decls.append(make_decl(bare_name, pb))

    with open(lapack_alias_file, "w", encoding="utf-8") as fh:
        fh.writelines(lines)
    print(f"Wrote {len(to_generate_lapack)} LAPACK aliases → {lapack_alias_file}")
else:
    print("No LAPACK aliases to generate.")

# ── 9. Write ScaLAPACK alias source file ──────────────────────────────────────
scalap_alias_file = os.path.join(ROOT, "src", "scalapack", "scalapack_no_underscore_aliases.c")

scalap_decls: list[str] = []

if to_generate_scalap:
    lines = [
        "/**\n",
        " * @file scalapack_no_underscore_aliases.c\n",
        " * @brief No-underscore C aliases for ScaLAPACK Fortran-convention wrappers\n",
        " *\n",
        " * Auto-generated by generate_no_underscore_aliases.py\n",
        " */\n",
        "\n",
        "#include \"../../include/scalapack_reference.h\"\n",
        "\n",
    ]
    for bare_name in sorted(to_generate_scalap):
        pb = to_generate_scalap[bare_name]
        impl = make_alias_impl_v2(bare_name, pb)
        lines.append(f"/* {bare_name} -- no-underscore C alias */\n")
        lines.append(impl)
        lines.append("\n")
        scalap_decls.append(make_decl(bare_name, pb))

    with open(scalap_alias_file, "w", encoding="utf-8") as fh:
        fh.writelines(lines)
    print(f"Wrote {len(to_generate_scalap)} ScaLAPACK aliases → {scalap_alias_file}")
else:
    print("No ScaLAPACK aliases to generate.")

# ── 10. Inject declarations into lapack_forward_decls.h ──────────────────────
if lapack_decls:
    fwd_h = os.path.join(ROOT, "include", "lapack_forward_decls.h")
    with open(fwd_h, encoding="utf-8") as fh:
        content = fh.read()

    # Check which ones are already declared
    new_decls = []
    for d in lapack_decls:
        fname = re.match(r'void\s+(\w+)', d).group(1)
        if fname not in content:
            new_decls.append(d)

    if new_decls:
        insertion_block = (
            "\n/* === Auto-generated no-underscore LAPACK C aliases === */\n"
            + "".join(new_decls)
            + "/* === End auto-generated === */\n"
        )
        # Inject before the closing #endif
        if "#endif" in content:
            content = content.replace(
                "#endif",
                insertion_block + "\n#endif",
                1  # replace last occurrence
            )
            # Actually replace the LAST #endif
            last_endif = content.rfind("#endif")
            content = (
                content[:last_endif]
                + insertion_block
                + "\n#endif\n"
            )
        else:
            content += insertion_block

        with open(fwd_h, "w", encoding="utf-8") as fh:
            fh.write(content)
        print(f"Added {len(new_decls)} declarations → {fwd_h}")
    else:
        print("All LAPACK declarations already present in lapack_forward_decls.h")

# ── 11. Inject declarations into scalapack_reference.h ───────────────────────
if scalap_decls:
    scalap_h = os.path.join(ROOT, "include", "scalapack_reference.h")
    with open(scalap_h, encoding="utf-8") as fh:
        content = fh.read()

    new_decls = []
    for d in scalap_decls:
        fname = re.match(r'void\s+(\w+)', d).group(1)
        if fname not in content:
            new_decls.append(d)

    if new_decls:
        insertion_block = (
            "\n/* === Auto-generated no-underscore ScaLAPACK C aliases === */\n"
            + "".join(new_decls)
            + "/* === End auto-generated === */\n"
        )
        last_endif = content.rfind("#endif")
        if last_endif >= 0:
            content = (
                content[:last_endif]
                + insertion_block
                + "\n#endif\n"
            )
        else:
            content += insertion_block

        with open(scalap_h, "w", encoding="utf-8") as fh:
            fh.write(content)
        print(f"Added {len(new_decls)} declarations → {scalap_h}")
    else:
        print("All ScaLAPACK declarations already present in scalapack_reference.h")

# ── 12. Summary ───────────────────────────────────────────────────────────────
total = len(to_generate_lapack) + len(to_generate_scalap)
print(f"\n=== Done: generated {total} no-underscore aliases ===")
print(f"  LAPACK  : {len(to_generate_lapack)}")
print(f"  ScaLAPACK: {len(to_generate_scalap)}")
print()
print("Next steps:")
print("  1. Add the new .c alias files to CMakeLists.txt")
print("  2. Build: cd build && ninja")
print("  3. Re-run: python3 check_categories.py")
