#!/usr/bin/env python3
"""
annotate_fb_exports.py
----------------------
Adds FBR_EXPORT to all public fb_* function declarations in fb_*.h headers
and all public fb_* function definitions in extended-op .c source files.

Also injects `#include "fbr_export.h"` into any fb_* header that doesn't
already have it.

Run from the faster-blaster-reference project root.
"""
import re
import sys
from pathlib import Path

ROOT = Path(__file__).parent

# ── Return-type prefixes that start a public fb_* function line ─────────────
# Matches lines like:
#   void fb_vssin(...)
#   fb_status_t fb_sparse_gemm(...)
#   int fb_rng_seed(...)
# The pattern anchors at start of line (after leading whitespace stripped),
# and the function name must begin with fb_ followed by a lowercase letter.
DECL_PAT = re.compile(
    r'^(void|int|float|double|size_t|bool|fb_\w+_t)\s+(fb_[a-z])'
)
# Already annotated — skip to avoid double-annotation
ALREADY = re.compile(r'^FBR_EXPORT\s')

# ── Headers needing fbr_export.h injected ───────────────────────────────────
FB_HEADERS = [
    ROOT / "include" / h for h in [
        "fb_math.h",    # already has blas_attributes.h which includes fbr_export.h
        "fb_rng.h",
        "fb_unified.h",
        "fb_sparse.h",
        "fb_fft.h",
        "fb_parallel.h",
        "fb_tensor.h",
        "fb_dnn.h",
        "fb_stats.h",
        "fb_lpgemm.h",
        "fb_geodl.h",
        "fb_chem.h",
        "fb_prim.h",
        "fb_nccl.h",
    ]
]

# ── Source directories with fb_* definitions ────────────────────────────────
# (excludes blas/ and lapack/ which use the cblas_* path)
EXTENDED_SRCDIRS = [
    ROOT / "src" / d for d in [
        "math", "rng", "unified", "sparse", "fft",
        "parallel", "tensor", "dnn", "stats", "lpgemm",
        "geodl", "chem", "precision", "utils",
    ]
]

# ─────────────────────────────────────────────────────────────────────────────

def inject_include(path: Path) -> bool:
    """Add #include "fbr_export.h" after the #define GUARD line if missing."""
    text = path.read_text(encoding='utf-8')
    if 'fbr_export.h' in text or 'blas_attributes.h' in text:
        return False  # already present via direct include or blas_attributes chain

    # Insert after the #define <GUARD> line (the second line of the guard block)
    guard_def = re.compile(r'^(#define\s+\S+_H\b.*)', re.MULTILINE)
    m = guard_def.search(text)
    if not m:
        print(f"  WARNING: no header guard found in {path.name}", file=sys.stderr)
        return False

    insert_pos = m.end()
    new_text = (
        text[:insert_pos]
        + '\n\n#include "fbr_export.h"'
        + text[insert_pos:]
    )
    path.write_text(new_text, encoding='utf-8')
    return True


def annotate_decls(path: Path) -> int:
    """Prepend FBR_EXPORT to every matching fb_* declaration/definition."""
    lines = path.read_text(encoding='utf-8').splitlines(keepends=True)
    changed = 0
    new_lines = []
    for line in lines:
        stripped = line.lstrip()
        if DECL_PAT.match(stripped) and not ALREADY.match(stripped):
            indent = line[: len(line) - len(stripped)]
            new_lines.append(f"{indent}FBR_EXPORT {stripped}")
            changed += 1
        else:
            new_lines.append(line)
    if changed:
        path.write_text(''.join(new_lines), encoding='utf-8')
    return changed


# ─── Process headers ──────────────────────────────────────────────────────────
total_decls = 0
headers_modified = 0

for hp in FB_HEADERS:
    if not hp.exists():
        print(f"  SKIP (not found): {hp.name}", file=sys.stderr)
        continue
    injected = inject_include(hp)
    n = annotate_decls(hp)
    if injected or n:
        print(f"  {hp.name}: include_injected={injected}  declarations_annotated={n}")
        headers_modified += 1
    total_decls += n

# ─── Process source files ─────────────────────────────────────────────────────
total_defs = 0
srcs_modified = 0

for srcdir in EXTENDED_SRCDIRS:
    if not srcdir.exists():
        continue
    for src in sorted(srcdir.glob("*.c")):
        n = annotate_decls(src)
        if n:
            rel = src.relative_to(ROOT)
            print(f"  {rel}: definitions_annotated={n}")
            srcs_modified += 1
        total_defs += n

print(f"\nSummary:")
print(f"  Headers modified  : {headers_modified}  ({total_decls} declarations annotated)")
print(f"  Sources modified  : {srcs_modified}  ({total_defs} definitions annotated)")
print(f"  Total FBR_EXPORT  : {total_decls + total_defs}")
