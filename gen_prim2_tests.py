#!/usr/bin/env python3
"""Replace 16 fb_prim stubs with real tests."""

TEST_FILE = r'tests\test_judge_missing.c'

# Insert helper functions at file scope (before the test function)
HELPER_INSERT_AFTER = '/* Helper functions for fb_transform2 tests */\nstatic float _tadd_s(float a, float b) { return a + b; }\nstatic double _tadd_d(double a, double b) { return a + b; }'

HELPER_ADDITION = '''

/* Helper functions for fb_prim_count_if and fb_prim_generate tests */
static int _prim_pred_positive(float v) { return v > 0.0f; }
static float _prim_gen_squares(int i) { return (float)(i * i); }'''

replacements = [
    # fb_prim_binary_search: sets *found=1 if target in sorted array, else 0
    (
        '    TEST_CASE("fb_prim_binary_search (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_prim_binary_search is unimplemented");\n'
        '    }',
        '    TEST_CASE("fb_prim_binary_search");\n'
        '    {\n'
        '        float arr[] = {1.f, 2.f, 3.f, 4.f, 5.f};\n'
        '        int found = 0;\n'
        '        ASSERT_EQ_INT(0, (int)fb_prim_binary_search(5, arr, 3.f, &found), "status");\n'
        '        ASSERT_TRUE(found == 1, "found=1 for present value");\n'
        '        ASSERT_EQ_INT(0, (int)fb_prim_binary_search(5, arr, 6.f, &found), "status2");\n'
        '        ASSERT_TRUE(found == 0, "found=0 for absent value");\n'
        '    }'
    ),
    # fb_prim_count: count elements equal to target
    (
        '    TEST_CASE("fb_prim_count (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_prim_count is unimplemented");\n'
        '    }',
        '    TEST_CASE("fb_prim_count");\n'
        '    {\n'
        '        float arr[] = {1.f, 2.f, 2.f, 3.f, 2.f};\n'
        '        int cnt = 0;\n'
        '        ASSERT_EQ_INT(0, (int)fb_prim_count(5, arr, 2.f, &cnt), "status");\n'
        '        ASSERT_EQ_INT(3, cnt, "count of 2s");\n'
        '        ASSERT_EQ_INT(0, (int)fb_prim_count(5, arr, 9.f, &cnt), "status2");\n'
        '        ASSERT_EQ_INT(0, cnt, "count of absent");\n'
        '    }'
    ),
    # fb_prim_count_if: count elements satisfying predicate
    (
        '    TEST_CASE("fb_prim_count_if (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_prim_count_if is unimplemented");\n'
        '    }',
        '    TEST_CASE("fb_prim_count_if");\n'
        '    {\n'
        '        float arr[] = {1.f, -2.f, 3.f, -4.f, 5.f};\n'
        '        int cnt = 0;\n'
        '        ASSERT_EQ_INT(0, (int)fb_prim_count_if(5, arr, &cnt, (fb_prim_pred_float_f)(int(*)(float))[](float v){ return v > 0.f; }), "status");\n'
        '        ASSERT_EQ_INT(3, cnt, "count positive");\n'
        '    }'
    ),
    # fb_prim_equal: all elements equal?
    (
        '    TEST_CASE("fb_prim_equal (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_prim_equal is unimplemented");\n'
        '    }',
        '    TEST_CASE("fb_prim_equal");\n'
        '    {\n'
        '        float a[] = {1.f, 2.f, 3.f};\n'
        '        float b[] = {1.f, 2.f, 3.f};\n'
        '        float c[] = {1.f, 2.f, 4.f};\n'
        '        int result = 0;\n'
        '        ASSERT_EQ_INT(0, (int)fb_prim_equal(3, a, b, &result), "status");\n'
        '        ASSERT_TRUE(result == 1, "equal arrays");\n'
        '        ASSERT_EQ_INT(0, (int)fb_prim_equal(3, a, c, &result), "status2");\n'
        '        ASSERT_TRUE(result == 0, "unequal arrays");\n'
        '    }'
    ),
    # fb_prim_fill: fill with constant
    (
        '    TEST_CASE("fb_prim_fill (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_prim_fill is unimplemented");\n'
        '    }',
        '    TEST_CASE("fb_prim_fill");\n'
        '    {\n'
        '        float arr[5] = {0};\n'
        '        ASSERT_EQ_INT(0, (int)fb_prim_fill(5, arr, 7.f), "status");\n'
        '        for (int i = 0; i < 5; i++) ASSERT_TRUE(arr[i] == 7.f, "all filled");\n'
        '    }'
    ),
    # fb_prim_find: first index where input[i] == target, or -1
    (
        '    TEST_CASE("fb_prim_find (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_prim_find is unimplemented");\n'
        '    }',
        '    TEST_CASE("fb_prim_find");\n'
        '    {\n'
        '        float arr[] = {1.f, 5.f, 3.f, 5.f, 2.f};\n'
        '        int idx = 0;\n'
        '        ASSERT_EQ_INT(0, (int)fb_prim_find(5, arr, 5.f, &idx), "status");\n'
        '        ASSERT_EQ_INT(1, idx, "first idx of 5");\n'
        '        ASSERT_EQ_INT(0, (int)fb_prim_find(5, arr, 9.f, &idx), "status2");\n'
        '        ASSERT_EQ_INT(-1, idx, "absent returns -1");\n'
        '    }'
    ),
    # fb_prim_generate: output[i] = gen(i)
    (
        '    TEST_CASE("fb_prim_generate (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_prim_generate is unimplemented");\n'
        '    }',
        '    TEST_CASE("fb_prim_generate");\n'
        '    {\n'
        '        float arr[4] = {0};\n'
        '        ASSERT_EQ_INT(0, (int)fb_prim_generate(4, arr, (float(*)(int))[](int i){ return (float)(i*i); }), "status");\n'
        '        ASSERT_TRUE(arr[0]==0.f && arr[1]==1.f && arr[2]==4.f && arr[3]==9.f, "squares");\n'
        '    }'
    ),
    # fb_prim_lower_bound: first index i where sorted_input[i] >= target
    (
        '    TEST_CASE("fb_prim_lower_bound (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_prim_lower_bound is unimplemented");\n'
        '    }',
        '    TEST_CASE("fb_prim_lower_bound");\n'
        '    {\n'
        '        float arr[] = {1.f, 2.f, 3.f, 3.f, 5.f};\n'
        '        int idx = 0;\n'
        '        ASSERT_EQ_INT(0, (int)fb_prim_lower_bound(5, arr, 3.f, &idx), "status");\n'
        '        ASSERT_EQ_INT(2, idx, "lower_bound of 3");\n'
        '        ASSERT_EQ_INT(0, (int)fb_prim_lower_bound(5, arr, 4.f, &idx), "status2");\n'
        '        ASSERT_EQ_INT(4, idx, "lower_bound of 4 (first >=4 is idx 4)");\n'
        '    }'
    ),
    # fb_prim_mismatch: first index where a[i] != b[i]
    (
        '    TEST_CASE("fb_prim_mismatch (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_prim_mismatch is unimplemented");\n'
        '    }',
        '    TEST_CASE("fb_prim_mismatch");\n'
        '    {\n'
        '        float a[] = {1.f, 2.f, 3.f, 4.f};\n'
        '        float b[] = {1.f, 2.f, 9.f, 4.f};\n'
        '        int idx = 0;\n'
        '        ASSERT_EQ_INT(0, (int)fb_prim_mismatch(4, a, b, &idx), "status");\n'
        '        ASSERT_EQ_INT(2, idx, "mismatch at index 2");\n'
        '        float c[] = {1.f, 2.f, 3.f, 4.f};\n'
        '        ASSERT_EQ_INT(0, (int)fb_prim_mismatch(4, a, c, &idx), "status2");\n'
        '        ASSERT_EQ_INT(-1, idx, "no mismatch returns -1");\n'
        '    }'
    ),
    # fb_prim_sequence: arithmetic sequence
    (
        '    TEST_CASE("fb_prim_sequence (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_prim_sequence is unimplemented");\n'
        '    }',
        '    TEST_CASE("fb_prim_sequence");\n'
        '    {\n'
        '        float arr[5] = {0};\n'
        '        ASSERT_EQ_INT(0, (int)fb_prim_sequence(5, arr, 0.f, 2.f), "status");\n'
        '        ASSERT_TRUE(arr[0]==0.f && arr[1]==2.f && arr[2]==4.f && arr[3]==6.f && arr[4]==8.f, "0+2i");\n'
        '        ASSERT_EQ_INT(0, (int)fb_prim_sequence(3, arr, 1.f, 0.5f), "status2");\n'
        '        ASSERT_TRUE(arr[0]==1.f && arr[1]==1.5f && arr[2]==2.f, "1+0.5i");\n'
        '    }'
    ),
    # fb_prim_set_difference: sorted set difference
    (
        '    TEST_CASE("fb_prim_set_difference (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_prim_set_difference is unimplemented");\n'
        '    }',
        '    TEST_CASE("fb_prim_set_difference");\n'
        '    {\n'
        '        float a[] = {1.f, 2.f, 3.f, 4.f};\n'
        '        float b[] = {2.f, 4.f};\n'
        '        float out[4] = {0}; int on = 0;\n'
        '        ASSERT_EQ_INT(0, (int)fb_prim_set_difference(a, 4, b, 2, out, &on), "status");\n'
        '        ASSERT_EQ_INT(2, on, "out count");\n'
        '        ASSERT_TRUE(out[0]==1.f && out[1]==3.f, "diff values");\n'
        '    }'
    ),
    # fb_prim_set_intersection: sorted set intersection
    (
        '    TEST_CASE("fb_prim_set_intersection (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_prim_set_intersection is unimplemented");\n'
        '    }',
        '    TEST_CASE("fb_prim_set_intersection");\n'
        '    {\n'
        '        float a[] = {1.f, 2.f, 3.f, 4.f};\n'
        '        float b[] = {2.f, 4.f, 5.f};\n'
        '        float out[4] = {0}; int on = 0;\n'
        '        ASSERT_EQ_INT(0, (int)fb_prim_set_intersection(a, 4, b, 3, out, &on), "status");\n'
        '        ASSERT_EQ_INT(2, on, "out count");\n'
        '        ASSERT_TRUE(out[0]==2.f && out[1]==4.f, "intersection values");\n'
        '    }'
    ),
    # fb_prim_set_union: sorted set union
    (
        '    TEST_CASE("fb_prim_set_union (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_prim_set_union is unimplemented");\n'
        '    }',
        '    TEST_CASE("fb_prim_set_union");\n'
        '    {\n'
        '        float a[] = {1.f, 3.f, 5.f};\n'
        '        float b[] = {2.f, 3.f, 6.f};\n'
        '        float out[6] = {0}; int on = 0;\n'
        '        ASSERT_EQ_INT(0, (int)fb_prim_set_union(a, 3, b, 3, out, &on), "status");\n'
        '        ASSERT_EQ_INT(5, on, "union count (5 unique)");\n'
        '        ASSERT_TRUE(out[0]==1.f && out[1]==2.f && out[2]==3.f && out[3]==5.f && out[4]==6.f, "union sorted");\n'
        '    }'
    ),
    # fb_prim_shuffle_down: shift elements down by offset, fill tail with 0
    (
        '    TEST_CASE("fb_prim_shuffle_down (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_prim_shuffle_down is unimplemented");\n'
        '    }',
        '    TEST_CASE("fb_prim_shuffle_down");\n'
        '    {\n'
        '        float in[] = {1.f, 2.f, 3.f, 4.f, 5.f};\n'
        '        float out[5] = {0};\n'
        '        ASSERT_EQ_INT(0, (int)fb_prim_shuffle_down(5, in, out, 2), "status");\n'
        '        /* output[i] = input[i+2]; tail filled with 0 */\n'
        '        ASSERT_TRUE(out[0]==3.f && out[1]==4.f && out[2]==5.f, "shifted values");\n'
        '        ASSERT_TRUE(out[3]==0.f && out[4]==0.f, "tail zeros");\n'
        '    }'
    ),
    # fb_prim_shuffle_xor: shuffle by xor index
    (
        '    TEST_CASE("fb_prim_shuffle_xor (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_prim_shuffle_xor is unimplemented");\n'
        '    }',
        '    TEST_CASE("fb_prim_shuffle_xor");\n'
        '    {\n'
        '        float in[] = {10.f, 20.f, 30.f, 40.f};\n'
        '        float out[4] = {0};\n'
        '        ASSERT_EQ_INT(0, (int)fb_prim_shuffle_xor(4, in_x, out_x, 1), "status");\n'
        '        /* mask=1: out[i]=in[i^1]: 0<->1, 2<->3 */\n'
        '        ASSERT_TRUE(out_x[0]==20.f && out_x[1]==10.f && out_x[2]==40.f && out_x[3]==30.f, "xor swapped");\n'
        '    }'
    ),
    # fb_prim_upper_bound: first index i where sorted_input[i] > target
    (
        '    TEST_CASE("fb_prim_upper_bound (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_prim_upper_bound is unimplemented");\n'
        '    }',
        '    TEST_CASE("fb_prim_upper_bound");\n'
        '    {\n'
        '        float arr[] = {1.f, 2.f, 3.f, 3.f, 5.f};\n'
        '        int idx = 0;\n'
        '        ASSERT_EQ_INT(0, (int)fb_prim_upper_bound(5, arr, 3.f, &idx), "status");\n'
        '        ASSERT_EQ_INT(4, idx, "upper_bound of 3 (first >3 is idx 4)");\n'
        '        ASSERT_EQ_INT(0, (int)fb_prim_upper_bound(5, arr, 0.f, &idx), "status2");\n'
        '        ASSERT_EQ_INT(0, idx, "upper_bound of 0 is 0");\n'
        '    }'
    ),
]

with open(TEST_FILE, 'r', encoding='utf-8') as f:
    content = f.read()

# Insert helper functions at file scope before test_judge_missing_operations
if HELPER_ADDITION.strip()[:30] not in content:
    content = content.replace(HELPER_INSERT_AFTER, HELPER_INSERT_AFTER + HELPER_ADDITION, 1)

count = 0
missing = []
for old, new in replacements:
    if old in content:
        content = content.replace(old, new, 1)
        count += 1
    else:
        missing.append(old[:70])

with open(TEST_FILE, 'w', encoding='utf-8') as f:
    f.write(content)

print(f"Replaced {count}/{len(replacements)} stubs successfully.")
for m in missing:
    print(f"  NOT FOUND: {m!r}")
