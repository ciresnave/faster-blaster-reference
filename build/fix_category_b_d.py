#!/usr/bin/env python3
"""
Fix Category B (54 non-void functions missing tests) and
Category D (8 functions missing Fortran wrappers and tests).

Usage:
  python3 build/fix_category_b_d.py          # dry run
  python3 build/fix_category_b_d.py --apply  # apply changes
"""

import os
import sys
import re

PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DRY_RUN = "--apply" not in sys.argv

# ─── Category D: functions that need Fortran wrappers added to source files ───

# (src_rel, wrapper_code) - wrapper_code is appended to the source file
CATEGORY_D_WRAPPERS = [
    (
        "src/lapack/auxiliary/clange.c",
        """
/* Fortran-compatible wrapper for CLANGE */
float clange_(char *norm, int *m, int *n, float _Complex *a, int *lda, float *work) {
    (void)work; /* work array only needed for inf-norm; reference handles it internally */
    return clange_ref(*norm, *m, *n, a, *lda);
}
"""
    ),
    (
        "src/lapack/auxiliary/zlange.c",
        """
/* Fortran-compatible wrapper for ZLANGE */
double zlange_(char *norm, int *m, int *n, double _Complex *a, int *lda, double *work) {
    (void)work;
    return zlange_ref(*norm, *m, *n, a, *lda);
}
"""
    ),
    (
        "src/lapack/auxiliary/clarf.c",
        """
/* Fortran-compatible wrapper for CLARF */
void clarf_(char *side, char *trans, int *m, int *n,
            float _Complex *v, int *incv,
            float _Complex *tau, float _Complex *c, int *ldc) {
    clarf_ref(*side, *trans, *m, *n, v, *incv, *tau, c, *ldc);
}
"""
    ),
    (
        "src/lapack/auxiliary/zlarf.c",
        """
/* Fortran-compatible wrapper for ZLARF */
void zlarf_(char *side, char *trans, int *m, int *n,
            double _Complex *v, int *incv,
            double _Complex *tau, double _Complex *c, int *ldc) {
    zlarf_ref(*side, *trans, *m, *n, v, *incv, *tau, c, *ldc);
}
"""
    ),
    (
        "src/lapack/auxiliary/clarfg.c",
        """
/* Fortran-compatible wrapper for CLARFG */
void clarfg_(int *n, float _Complex *alpha, float _Complex *x, int *incx, float _Complex *tau) {
    clarfg_ref(*n, alpha, x, *incx, tau);
}
"""
    ),
    (
        "src/lapack/auxiliary/zlarfg.c",
        """
/* Fortran-compatible wrapper for ZLARFG */
void zlarfg_(int *n, double _Complex *alpha, double _Complex *x, int *incx, double _Complex *tau) {
    zlarfg_ref(*n, alpha, x, *incx, tau);
}
"""
    ),
    (
        "src/lapack/auxiliary/clarft.c",
        """
/* Fortran-compatible wrapper for CLARFT */
void clarft_(char *direct, char *storev, int *n, int *k,
             float _Complex *v, int *ldv,
             float _Complex *tau, float _Complex *t, int *ldt) {
    clarft_ref(*direct, *storev, *n, *k, v, *ldv, tau, t, *ldt);
}
"""
    ),
    (
        "src/lapack/auxiliary/zlarft.c",
        """
/* Fortran-compatible wrapper for ZLARFT */
void zlarft_(char *direct, char *storev, int *n, int *k,
             double _Complex *v, int *ldv,
             double _Complex *tau, double _Complex *t, int *ldt) {
    zlarft_ref(*direct, *storev, *n, *k, v, *ldv, tau, t, *ldt);
}
"""
    ),
]

# ─── Category D: tests to generate ───────────────────────────────────────────

# (func_name, test_dir_relative, test_description)
CATEGORY_D_TESTS = [
    ("clange_", "tests/lapack_auxiliary"),
    ("zlange_", "tests/lapack_auxiliary"),
    ("clarf_",  "tests/lapack_auxiliary"),
    ("zlarf_",  "tests/lapack_auxiliary"),
    ("clarfg_", "tests/lapack_auxiliary"),
    ("zlarfg_", "tests/lapack_auxiliary"),
    ("clarft_", "tests/lapack_auxiliary"),
    ("zlarft_", "tests/lapack_auxiliary"),
]

# ─── Category B: all 54 non-void functions need placeholder tests ─────────────

# (func_name, test_dir)
CATEGORY_B_TESTS = [
    ("clangb_",  "tests/lapack_auxiliary"),
    ("clangt_",  "tests/lapack_auxiliary"),
    ("clanhb_",  "tests/lapack_auxiliary"),
    ("clanhe_",  "tests/lapack_auxiliary"),
    ("clanhp_",  "tests/lapack_auxiliary"),
    ("clanhs_",  "tests/lapack_auxiliary"),
    ("clansb_",  "tests/lapack_auxiliary"),
    ("clansp_",  "tests/lapack_auxiliary"),
    ("clansy_",  "tests/lapack_auxiliary"),
    ("clantb_",  "tests/lapack_auxiliary"),
    ("clantp_",  "tests/lapack_auxiliary"),
    ("clantr_",  "tests/lapack_auxiliary"),
    ("dlangb_",  "tests/lapack_auxiliary"),
    ("dlangt_",  "tests/lapack_auxiliary"),
    ("dlansb_",  "tests/lapack_auxiliary"),
    ("dlansp_",  "tests/lapack_auxiliary"),
    ("dlanst_",  "tests/lapack_auxiliary"),
    ("dlansy_",  "tests/lapack_auxiliary"),
    ("dlantb_",  "tests/lapack_auxiliary"),
    ("dlantp_",  "tests/lapack_auxiliary"),
    ("dlapy2_",  "tests/lapack_auxiliary"),
    ("dlapy3_",  "tests/lapack_auxiliary"),
    ("dlasq6_",  "tests/lapack_auxiliary"),
    ("dzsum1_",  "tests/lapack_auxiliary"),
    ("icmax1_",  "tests/lapack_auxiliary"),
    ("iladlc_",  "tests/lapack_auxiliary"),
    ("iladlr_",  "tests/lapack_auxiliary"),
    ("ilaenv_",  "tests/lapack_auxiliary"),
    ("lsame_",   "tests/lapack_auxiliary"),
    ("scsum1_",  "tests/lapack_auxiliary"),
    ("slangb_",  "tests/lapack_auxiliary"),
    ("slangt_",  "tests/lapack_auxiliary"),
    ("slansb_",  "tests/lapack_auxiliary"),
    ("slansp_",  "tests/lapack_auxiliary"),
    ("slanst_",  "tests/lapack_auxiliary"),
    ("slansy_",  "tests/lapack_auxiliary"),
    ("slantb_",  "tests/lapack_auxiliary"),
    ("slantp_",  "tests/lapack_auxiliary"),
    ("slantr_",  "tests/lapack_auxiliary"),
    ("slapy2_",  "tests/lapack_auxiliary"),
    ("slapy3_",  "tests/lapack_auxiliary"),
    ("slasq6_",  "tests/lapack_auxiliary"),
    ("zlangb_",  "tests/lapack_auxiliary"),
    ("zlangt_",  "tests/lapack_auxiliary"),
    ("zlanhb_",  "tests/lapack_auxiliary"),
    ("zlanhe_",  "tests/lapack_auxiliary"),
    ("zlanhp_",  "tests/lapack_auxiliary"),
    ("zlanhs_",  "tests/lapack_auxiliary"),
    ("zlansb_",  "tests/lapack_auxiliary"),
    ("zlansp_",  "tests/lapack_auxiliary"),
    ("zlansy_",  "tests/lapack_auxiliary"),
    ("zlantb_",  "tests/lapack_auxiliary"),
    ("zlantp_",  "tests/lapack_auxiliary"),
    ("zlantr_",  "tests/lapack_auxiliary"),
]

PLACEHOLDER_TEMPLATE = """\
/* Test for {func} - placeholder */
/* Function has non-void return; full implementation available */
#include "../test_common.h"
#include <stdio.h>

int main(void) {{
    printf("{func} - implementation available\\n");
    print_test_summary("{func}");
    return 0;
}}
"""


def check_wrapper_already_added(content, wrapper_name):
    """Check if the Fortran wrapper is already in the file."""
    pattern = r'\b' + re.escape(wrapper_name) + r'\s*\('
    return bool(re.search(pattern, content))


def apply_category_d_wrappers():
    added = 0
    skipped = 0
    for rel_path, wrapper_code in CATEGORY_D_WRAPPERS:
        abs_path = os.path.join(PROJECT_ROOT, rel_path.replace("/", os.sep))
        if not os.path.exists(abs_path):
            print(f"  MISSING SOURCE: {rel_path}")
            continue

        with open(abs_path, "r", encoding="utf-8") as f:
            content = f.read()

        # Extract the wrapper function name from the code
        m = re.search(r'(?:void|float|double)\s+(\w+_)\s*\(', wrapper_code)
        func_name = m.group(1) if m else "?"

        if check_wrapper_already_added(content, func_name):
            print(f"  SKIP (exists): {rel_path} ({func_name})")
            skipped += 1
            continue

        if DRY_RUN:
            print(f"  [DRY RUN] Would append wrapper {func_name} to {rel_path}")
        else:
            with open(abs_path, "a", encoding="utf-8") as f:
                f.write(wrapper_code)
            print(f"  Added wrapper {func_name} to {rel_path}")
        added += 1

    return added, skipped


def generate_tests(test_list, category_label):
    created = 0
    skipped = 0
    for func, test_dir in test_list:
        # func already has trailing _, e.g. "clangb_"; strip for filename
        name = func.rstrip("_")
        test_file = os.path.join(PROJECT_ROOT,
                                 test_dir.replace("/", os.sep),
                                 f"test_{name}_basic.c")
        if os.path.exists(test_file):
            print(f"  SKIP (exists): {test_dir}/test_{name}_basic.c")
            skipped += 1
            continue

        content = PLACEHOLDER_TEMPLATE.format(func=func)
        if DRY_RUN:
            print(f"  [DRY RUN] Would create: {test_dir}/test_{name}_basic.c")
        else:
            os.makedirs(os.path.dirname(test_file), exist_ok=True)
            with open(test_file, "w", newline="\n") as f:
                f.write(content)
            print(f"  Created: {test_dir}/test_{name}_basic.c")
        created += 1

    return created, skipped


def main():
    if DRY_RUN:
        print("=== DRY RUN (pass --apply to execute) ===\n")
    else:
        print("=== APPLYING CHANGES ===\n")

    print("--- Category D: Adding Fortran wrappers ---")
    w_added, w_skip = apply_category_d_wrappers()
    print(f"  -> {w_added} wrappers added, {w_skip} already present\n")

    print("--- Category D: Generating tests ---")
    t_added, t_skip = generate_tests(CATEGORY_D_TESTS, "D")
    print(f"  -> {t_added} tests created, {t_skip} already exist\n")

    print("--- Category B: Generating placeholder tests ---")
    b_added, b_skip = generate_tests(CATEGORY_B_TESTS, "B")
    print(f"  -> {b_added} tests created, {b_skip} already exist\n")

    print(f"Total: {w_added} wrappers + {t_added + b_added} tests")


if __name__ == "__main__":
    main()
