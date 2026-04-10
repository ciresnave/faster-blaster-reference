#!/usr/bin/env python3
"""Fix heap corruption from OOB writes in sparse _mm test bodies (Round 5).

The _mm implementations (fb_sparse_c_mm, d_mm, s_mm, z_mm) use row-major
indexing: B[ci*ldB + j] and C[r*ldC + j].  For a 2x1 (n_cols=1) test:
  - With ldB=2: B[1*2+0] = B[2] — OOB for B[2] (only has indices 0..1)
  - With ldC=2: C[1*2+0] = C[2] — OOB write, corrupts adjacent stack
Fix: use ldB=1, ldC=1 (n_cols per row for row-major with 1 column).
"""

TEST_FILE = "tests/test_judge_missing.c"

with open(TEST_FILE, "r", encoding="utf-8") as f:
    content = f.read()

original = content
applied = 0

def replace_once(old, new, description):
    global content, applied
    if old in content:
        content = content.replace(old, new, 1)
        applied += 1
        print(f"  APPLIED: {description}")
    else:
        print(f"  NOT FOUND: {description}")

# Fix fb_sparse_c_mm: ldB=2 -> ldB=1, ldC=2 -> ldC=1
replace_once(
    "fb_sparse_c_mm(mat, FB_SPARSE_NON_TRANSPOSE, 1, "
    "MAKE_CFLOAT(1,0), vB, 2, MAKE_CFLOAT(0,0), C, 2);",

    "fb_sparse_c_mm(mat, FB_SPARSE_NON_TRANSPOSE, 1, "
    "MAKE_CFLOAT(1,0), vB, 1, MAKE_CFLOAT(0,0), C, 1);",

    "fb_sparse_c_mm: ldB=2->1, ldC=2->1"
)

# Fix fb_sparse_d_mm: ldB=2 -> ldB=1, ldC=2 -> ldC=1
replace_once(
    "fb_sparse_d_mm(mat, FB_SPARSE_NON_TRANSPOSE, 1, 1.0, vB, 2, 0.0, C, 2);",
    "fb_sparse_d_mm(mat, FB_SPARSE_NON_TRANSPOSE, 1, 1.0, vB, 1, 0.0, C, 1);",
    "fb_sparse_d_mm: ldB=2->1, ldC=2->1"
)

# Fix fb_sparse_s_mm: ldB=2 -> ldB=1, ldC=2 -> ldC=1
replace_once(
    "fb_sparse_s_mm(mat, FB_SPARSE_NON_TRANSPOSE, 1, 1.0f, vB, 2, 0.0f, C, 2);",
    "fb_sparse_s_mm(mat, FB_SPARSE_NON_TRANSPOSE, 1, 1.0f, vB, 1, 0.0f, C, 1);",
    "fb_sparse_s_mm: ldB=2->1, ldC=2->1"
)

# Fix fb_sparse_z_mm: ldB=2 -> ldB=1, ldC=2 -> ldC=1
replace_once(
    "fb_sparse_z_mm(mat, FB_SPARSE_NON_TRANSPOSE, 1, "
    "MAKE_CDOUBLE(1,0), vB, 2, MAKE_CDOUBLE(0,0), C, 2);",

    "fb_sparse_z_mm(mat, FB_SPARSE_NON_TRANSPOSE, 1, "
    "MAKE_CDOUBLE(1,0), vB, 1, MAKE_CDOUBLE(0,0), C, 1);",

    "fb_sparse_z_mm: ldB=2->1, ldC=2->1"
)

print(f"\nTotal applied: {applied}/4")

if content != original:
    with open(TEST_FILE, "w", encoding="utf-8") as f:
        f.write(content)
    print("File written.")
else:
    print("No changes made.")
