#!/usr/bin/env python3
"""Fix export_csr tests: remove incorrect free() calls on non-heap pointers."""
with open("tests/test_judge_missing.c", "r", encoding="utf-8") as f:
    content = f.read()

norm = content.replace("\r\n", "\n")

# Fix the export_csr_d test
old1 = '        ASSERT_EQ_INT(0, st, "fb_sparse_export_csr_d should succeed");\n        free(out_rp); free(out_ci); free(out_v);\n        if (mat) fb_sparse_destroy(mat);\n    }    TEST_CASE("fb_sparse_export_csr_s")'
new1 = '        ASSERT_EQ_INT(0, st, "fb_sparse_export_csr_d should succeed");\n        /* export_csr_d returns internal pointers, NOT heap-allocated copies; do NOT free */\n        if (mat) fb_sparse_destroy(mat);\n    }    TEST_CASE("fb_sparse_export_csr_s")'

if old1 in norm:
    norm = norm.replace(old1, new1, 1)
    print("Fixed export_csr_d free calls")
else:
    print("ERROR: could not find export_csr_d pattern")
    import sys; sys.exit(1)

# Fix the export_csr_s test
old2 = '        ASSERT_EQ_INT(0, st, "fb_sparse_export_csr_s should succeed");\n        free(out_rp); free(out_ci); free(out_v);\n        if (mat) fb_sparse_destroy(mat);\n    }    TEST_CASE("fb_sparse_fgmres_c")'
new2 = '        ASSERT_EQ_INT(0, st, "fb_sparse_export_csr_s should succeed");\n        /* export_csr_s returns internal pointers, NOT heap-allocated copies; do NOT free */\n        if (mat) fb_sparse_destroy(mat);\n    }    TEST_CASE("fb_sparse_fgmres_c")'

if old2 in norm:
    norm = norm.replace(old2, new2, 1)
    print("Fixed export_csr_s free calls")
else:
    print("ERROR: could not find export_csr_s pattern")
    import sys; sys.exit(1)

if "\r\n" in content:
    norm = norm.replace("\n", "\r\n")

with open("tests/test_judge_missing.c", "w", encoding="utf-8") as f:
    f.write(norm)

print("Done")
