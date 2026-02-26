"""fix_header_declarations.py

Re-runs the header declaration injection with correct word-boundary checks.
Adds no-underscore function declarations that are genuinely missing from headers.
"""

import re
import os

ROOT = os.path.dirname(os.path.abspath(__file__))

def inject_decls(header_path: str, decls: list[str], section_comment: str) -> int:
    """
    Injects declarations into a header file before the final #endif.
    Uses word-boundary regex to check for genuine absence (not substring match).
    Returns count of newly added declarations.
    """
    with open(header_path, encoding="utf-8") as fh:
        content = fh.read()

    new_decls = []
    for d in decls:
        m = re.match(r'void\s+(\w+)', d)
        if not m:
            continue
        fname = m.group(1)
        # Proper boundary check: look for `void funcname(` or `void funcname ` without underscore
        if re.search(r'\bvoid\s+' + re.escape(fname) + r'\b[^_]', content):
            continue  # already declared as no-underscore form
        new_decls.append(d)

    if not new_decls:
        print(f"  {os.path.basename(header_path)}: no new declarations needed")
        return 0

    insertion_block = (
        f"\n/* {section_comment} */\n"
        + "".join(new_decls)
        + f"/* end {section_comment} */\n"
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

    with open(header_path, "w", encoding="utf-8") as fh:
        fh.write(content)

    print(f"  {os.path.basename(header_path)}: added {len(new_decls)} declarations")
    return len(new_decls)


# ── Load alias source files and extract their declarations ────────────────────

def load_declarations_from_c_file(c_path: str) -> list[str]:
    """
    Parse a generated aliases .c file and produce one-line declarations for
    each `void funcname(...)` definition found.
    """
    with open(c_path, encoding="utf-8") as fh:
        src = fh.read()

    decls = []
    # Match multi-line function signatures: void name(params...) {
    # We extract the signature up to ') {'
    func_re = re.compile(r'^void\s+\w[^{]+\)\s*\{', re.MULTILINE | re.DOTALL)
    for m in func_re.finditer(src):
        sig = m.group(0).rstrip()
        # Remove trailing ' {'
        if sig.endswith('{'):
            sig = sig[:-1].rstrip()
        # Collapse whitespace / newlines to single line
        sig_oneline = re.sub(r'\s+', ' ', sig).strip()
        decls.append(sig_oneline + ";\n")

    return decls


# ── ScaLAPACK header fix ───────────────────────────────────────────────────────
scalap_alias_c = os.path.join(ROOT, "src", "scalapack", "scalapack_no_underscore_aliases.c")
scalap_h = os.path.join(ROOT, "include", "scalapack_reference.h")

if os.path.exists(scalap_alias_c):
    scalap_decls = load_declarations_from_c_file(scalap_alias_c)
    print(f"ScaLAPACK: {len(scalap_decls)} declarations to check")
    n = inject_decls(scalap_h, scalap_decls, "Auto-generated no-underscore ScaLAPACK C aliases")
    print(f"  -> Injected {n}")
else:
    print("ScaLAPACK alias file not found, skipping")

# ── LAPACK forward_decls header fix ──────────────────────────────────────────
lapack_alias_c = os.path.join(ROOT, "src", "lapack", "computational", "lapack_no_underscore_aliases.c")
lapack_fwd_h = os.path.join(ROOT, "include", "lapack_forward_decls.h")

if os.path.exists(lapack_alias_c):
    lapack_decls = load_declarations_from_c_file(lapack_alias_c)
    print(f"LAPACK: {len(lapack_decls)} declarations to check")
    n = inject_decls(lapack_fwd_h, lapack_decls, "Auto-generated no-underscore LAPACK C aliases")
    print(f"  -> Injected {n}")
else:
    print("LAPACK alias file not found, skipping")

print("\nDone.")
