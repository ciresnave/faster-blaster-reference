#ifndef SCALAPACK_PLARF_FN
#error SCALAPACK_PLARF_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARF_ALIAS_FN
#error SCALAPACK_PLARF_ALIAS_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARF_LABEL
#error SCALAPACK_PLARF_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARF_VALUE_TYPE
#error SCALAPACK_PLARF_VALUE_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARF_VALUE
#error SCALAPACK_PLARF_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARF_ASSERT_EQ
#error SCALAPACK_PLARF_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void plarf_alias_fill_desc(int desc[9], int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index * 9;
    }
}

static void plarf_alias_assert_array_eq(const SCALAPACK_PLARF_VALUE_TYPE *actual,
                                        const SCALAPACK_PLARF_VALUE_TYPE *expected,
                                        int count,
                                        const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PLARF_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_left_reflector_alias_matches_underscore(void) {
    TEST_SUITE(SCALAPACK_PLARF_LABEL " basic");
    TEST_CASE(SCALAPACK_PLARF_LABEL ": left reflector alias matches underscore");

    char side = 'L';
    int m = 2;
    int n = 2;
    int incv = 1;
    int iv = 3;
    int jv = 5;
    int ic = 7;
    int jc = 9;
    int descv[9];
    int descc[9];
    SCALAPACK_PLARF_VALUE_TYPE v[2] = {
        SCALAPACK_PLARF_VALUE(1.0),
        SCALAPACK_PLARF_VALUE(0.0)
    };
    SCALAPACK_PLARF_VALUE_TYPE tau = SCALAPACK_PLARF_VALUE(1.0);
    SCALAPACK_PLARF_VALUE_TYPE direct_c[4] = {
        SCALAPACK_PLARF_VALUE(1.0),
        SCALAPACK_PLARF_VALUE(2.0),
        SCALAPACK_PLARF_VALUE(3.0),
        SCALAPACK_PLARF_VALUE(4.0)
    };
    SCALAPACK_PLARF_VALUE_TYPE alias_c[4];
    SCALAPACK_PLARF_VALUE_TYPE direct_work[2] = {
        SCALAPACK_PLARF_VALUE(0.0),
        SCALAPACK_PLARF_VALUE(0.0)
    };
    SCALAPACK_PLARF_VALUE_TYPE alias_work[2] = {
        SCALAPACK_PLARF_VALUE(0.0),
        SCALAPACK_PLARF_VALUE(0.0)
    };

    plarf_alias_fill_desc(descv, 101);
    plarf_alias_fill_desc(descc, 201);
    memcpy(alias_c, direct_c, sizeof(direct_c));

    SCALAPACK_PLARF_FN(&side, &m, &n, v, &iv, &jv, descv, &incv, &tau, direct_c, &ic, &jc, descc, direct_work);
    SCALAPACK_PLARF_ALIAS_FN(&side, &m, &n, v, &iv, &jv, descv, &incv, &tau, alias_c, &ic, &jc, descc, alias_work);

    plarf_alias_assert_array_eq(alias_c, direct_c, 4, SCALAPACK_PLARF_LABEL " left c");
    plarf_alias_assert_array_eq(alias_work, direct_work, 2, SCALAPACK_PLARF_LABEL " left work");
}

static void test_right_reflector_alias_matches_underscore(void) {
    TEST_CASE(SCALAPACK_PLARF_LABEL ": right reflector alias matches underscore");

    char side = 'R';
    int m = 2;
    int n = 2;
    int incv = 1;
    int iv = 11;
    int jv = 13;
    int ic = 15;
    int jc = 17;
    int descv[9];
    int descc[9];
    SCALAPACK_PLARF_VALUE_TYPE v[2] = {
        SCALAPACK_PLARF_VALUE(1.0),
        SCALAPACK_PLARF_VALUE(0.0)
    };
    SCALAPACK_PLARF_VALUE_TYPE tau = SCALAPACK_PLARF_VALUE(1.0);
    SCALAPACK_PLARF_VALUE_TYPE direct_c[4] = {
        SCALAPACK_PLARF_VALUE(1.0),
        SCALAPACK_PLARF_VALUE(2.0),
        SCALAPACK_PLARF_VALUE(3.0),
        SCALAPACK_PLARF_VALUE(4.0)
    };
    SCALAPACK_PLARF_VALUE_TYPE alias_c[4];
    SCALAPACK_PLARF_VALUE_TYPE direct_work[2] = {
        SCALAPACK_PLARF_VALUE(0.0),
        SCALAPACK_PLARF_VALUE(0.0)
    };
    SCALAPACK_PLARF_VALUE_TYPE alias_work[2] = {
        SCALAPACK_PLARF_VALUE(0.0),
        SCALAPACK_PLARF_VALUE(0.0)
    };

    plarf_alias_fill_desc(descv, 301);
    plarf_alias_fill_desc(descc, 401);
    memcpy(alias_c, direct_c, sizeof(direct_c));

    SCALAPACK_PLARF_FN(&side, &m, &n, v, &iv, &jv, descv, &incv, &tau, direct_c, &ic, &jc, descc, direct_work);
    SCALAPACK_PLARF_ALIAS_FN(&side, &m, &n, v, &iv, &jv, descv, &incv, &tau, alias_c, &ic, &jc, descc, alias_work);

    plarf_alias_assert_array_eq(alias_c, direct_c, 4, SCALAPACK_PLARF_LABEL " right c");
    plarf_alias_assert_array_eq(alias_work, direct_work, 2, SCALAPACK_PLARF_LABEL " right work");
}

int main(void) {
    test_left_reflector_alias_matches_underscore();
    test_right_reflector_alias_matches_underscore();
    print_test_summary(SCALAPACK_PLARF_LABEL);
    return global_stats.failed_tests > 0 ? 1 : 0;
}