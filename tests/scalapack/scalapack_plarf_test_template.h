#ifndef SCALAPACK_PLARF_FN
#error SCALAPACK_PLARF_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARF_DIRECT_FN
#error SCALAPACK_PLARF_DIRECT_FN must be defined before including this template.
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

static void plarf_fill_desc(int desc[9], int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index * 9;
    }
}

static void plarf_assert_array_eq(const SCALAPACK_PLARF_VALUE_TYPE *actual,
                                  const SCALAPACK_PLARF_VALUE_TYPE *expected,
                                  int count,
                                  const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PLARF_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_left_reflector_matches_direct_routine(void) {
    TEST_SUITE(SCALAPACK_PLARF_LABEL " basic");
    TEST_CASE(SCALAPACK_PLARF_LABEL ": left reflector matches direct routine");

    char side = 'L';
    char trans = 'N';
    int m = 2;
    int n = 2;
    int incv = 1;
    int ldc = 2;
    int iv = 3;
    int jv = 5;
    int ic = 7;
    int jc = 9;
    int descv[9];
    int descc[9];
    SCALAPACK_PLARF_VALUE_TYPE v[2] = {
        SCALAPACK_PLARF_VALUE(1.0, 0.0),
        SCALAPACK_PLARF_VALUE(0.0, 0.0)
    };
    SCALAPACK_PLARF_VALUE_TYPE tau = SCALAPACK_PLARF_VALUE(1.0, 0.0);
    SCALAPACK_PLARF_VALUE_TYPE direct_c[4] = {
        SCALAPACK_PLARF_VALUE(1.0, 0.0),
        SCALAPACK_PLARF_VALUE(2.0, 1.0),
        SCALAPACK_PLARF_VALUE(3.0, -1.0),
        SCALAPACK_PLARF_VALUE(4.0, 0.5)
    };
    SCALAPACK_PLARF_VALUE_TYPE wrapper_c[4];
    SCALAPACK_PLARF_VALUE_TYPE wrapper_work[2] = {
        SCALAPACK_PLARF_VALUE(99.0, -1.0),
        SCALAPACK_PLARF_VALUE(-77.0, 2.0)
    };
    const SCALAPACK_PLARF_VALUE_TYPE expected_work[2] = {
        SCALAPACK_PLARF_VALUE(99.0, -1.0),
        SCALAPACK_PLARF_VALUE(-77.0, 2.0)
    };

    plarf_fill_desc(descv, 101);
    plarf_fill_desc(descc, 201);
    memcpy(wrapper_c, direct_c, sizeof(direct_c));

    SCALAPACK_PLARF_DIRECT_FN(&side, &trans, &m, &n, v, &incv, &tau, direct_c, &ldc);
    SCALAPACK_PLARF_FN(
        &side, &m, &n, v, &iv, &jv, descv, &incv, &tau, wrapper_c, &ic, &jc, descc, wrapper_work);

    plarf_assert_array_eq(wrapper_c, direct_c, 4, SCALAPACK_PLARF_LABEL " left c");
    plarf_assert_array_eq(wrapper_work, expected_work, 2, SCALAPACK_PLARF_LABEL " left work");
}

static void test_right_reflector_matches_direct_routine(void) {
    TEST_CASE(SCALAPACK_PLARF_LABEL ": right reflector matches direct routine");

    char side = 'r';
    char trans = 'N';
    int m = 2;
    int n = 2;
    int incv = 1;
    int ldc = 2;
    int iv = 11;
    int jv = 13;
    int ic = 15;
    int jc = 17;
    int descv[9];
    int descc[9];
    SCALAPACK_PLARF_VALUE_TYPE v[2] = {
        SCALAPACK_PLARF_VALUE(1.0, 0.0),
        SCALAPACK_PLARF_VALUE(0.0, 0.0)
    };
    SCALAPACK_PLARF_VALUE_TYPE tau = SCALAPACK_PLARF_VALUE(1.0, 0.0);
    SCALAPACK_PLARF_VALUE_TYPE direct_c[4] = {
        SCALAPACK_PLARF_VALUE(1.0, 0.0),
        SCALAPACK_PLARF_VALUE(2.0, -1.0),
        SCALAPACK_PLARF_VALUE(3.0, 1.0),
        SCALAPACK_PLARF_VALUE(4.0, 0.5)
    };
    SCALAPACK_PLARF_VALUE_TYPE wrapper_c[4];
    SCALAPACK_PLARF_VALUE_TYPE wrapper_work[2] = {
        SCALAPACK_PLARF_VALUE(3.0, 30.0),
        SCALAPACK_PLARF_VALUE(4.0, 40.0)
    };
    const SCALAPACK_PLARF_VALUE_TYPE expected_work[2] = {
        SCALAPACK_PLARF_VALUE(3.0, 30.0),
        SCALAPACK_PLARF_VALUE(4.0, 40.0)
    };

    plarf_fill_desc(descv, 301);
    plarf_fill_desc(descc, 401);
    memcpy(wrapper_c, direct_c, sizeof(direct_c));

    SCALAPACK_PLARF_DIRECT_FN(&side, &trans, &m, &n, v, &incv, &tau, direct_c, &ldc);
    SCALAPACK_PLARF_FN(
        &side, &m, &n, v, &iv, &jv, descv, &incv, &tau, wrapper_c, &ic, &jc, descc, wrapper_work);

    plarf_assert_array_eq(wrapper_c, direct_c, 4, SCALAPACK_PLARF_LABEL " right c");
    plarf_assert_array_eq(wrapper_work, expected_work, 2, SCALAPACK_PLARF_LABEL " right work");
}

static void test_metadata_changes_do_not_alter_results(void) {
    TEST_CASE(SCALAPACK_PLARF_LABEL
              ": descriptor, offsets, and work do not alter results");

    char side = 'L';
    int m = 2;
    int n = 2;
    int incv = 1;
    int iv1 = 1;
    int jv1 = 1;
    int ic1 = 1;
    int jc1 = 1;
    int iv2 = 23;
    int jv2 = 25;
    int ic2 = 27;
    int jc2 = 29;
    int descv1[9];
    int descc1[9];
    int descv2[9];
    int descc2[9];
    SCALAPACK_PLARF_VALUE_TYPE v[2] = {
        SCALAPACK_PLARF_VALUE(1.0, 0.0),
        SCALAPACK_PLARF_VALUE(0.0, 1.0)
    };
    SCALAPACK_PLARF_VALUE_TYPE tau = SCALAPACK_PLARF_VALUE(0.5, -0.25);
    SCALAPACK_PLARF_VALUE_TYPE c1[4] = {
        SCALAPACK_PLARF_VALUE(2.0, 1.0),
        SCALAPACK_PLARF_VALUE(-3.0, 0.5),
        SCALAPACK_PLARF_VALUE(4.0, -1.5),
        SCALAPACK_PLARF_VALUE(5.0, 2.5)
    };
    SCALAPACK_PLARF_VALUE_TYPE c2[4] = {
        SCALAPACK_PLARF_VALUE(2.0, 1.0),
        SCALAPACK_PLARF_VALUE(-3.0, 0.5),
        SCALAPACK_PLARF_VALUE(4.0, -1.5),
        SCALAPACK_PLARF_VALUE(5.0, 2.5)
    };
    SCALAPACK_PLARF_VALUE_TYPE work1[2] = {
        SCALAPACK_PLARF_VALUE(12.0, 2.0),
        SCALAPACK_PLARF_VALUE(13.0, 3.0)
    };
    SCALAPACK_PLARF_VALUE_TYPE work2[2] = {
        SCALAPACK_PLARF_VALUE(-12.0, -2.0),
        SCALAPACK_PLARF_VALUE(-13.0, -3.0)
    };
    const SCALAPACK_PLARF_VALUE_TYPE expected_work1[2] = {
        SCALAPACK_PLARF_VALUE(12.0, 2.0),
        SCALAPACK_PLARF_VALUE(13.0, 3.0)
    };
    const SCALAPACK_PLARF_VALUE_TYPE expected_work2[2] = {
        SCALAPACK_PLARF_VALUE(-12.0, -2.0),
        SCALAPACK_PLARF_VALUE(-13.0, -3.0)
    };

    plarf_fill_desc(descv1, 501);
    plarf_fill_desc(descc1, 601);
    plarf_fill_desc(descv2, 1501);
    plarf_fill_desc(descc2, 1601);

    SCALAPACK_PLARF_FN(&side, &m, &n, v, &iv1, &jv1, descv1, &incv, &tau, c1, &ic1, &jc1, descc1, work1);
    SCALAPACK_PLARF_FN(&side, &m, &n, v, &iv2, &jv2, descv2, &incv, &tau, c2, &ic2, &jc2, descc2, work2);

    plarf_assert_array_eq(c1, c2, 4, SCALAPACK_PLARF_LABEL " ignored metadata c");
    plarf_assert_array_eq(work1, expected_work1, 2, SCALAPACK_PLARF_LABEL " ignored metadata work1");
    plarf_assert_array_eq(work2, expected_work2, 2, SCALAPACK_PLARF_LABEL " ignored metadata work2");
}

static void test_zero_tau_preserves_matrix_and_work(void) {
    TEST_CASE(SCALAPACK_PLARF_LABEL ": zero tau preserves matrix and work");

    char side = 'R';
    int m = 2;
    int n = 2;
    int incv = 1;
    int iv = 31;
    int jv = 33;
    int ic = 35;
    int jc = 37;
    int descv[9];
    int descc[9];
    SCALAPACK_PLARF_VALUE_TYPE v[2] = {
        SCALAPACK_PLARF_VALUE(1.0, 0.0),
        SCALAPACK_PLARF_VALUE(0.0, 0.0)
    };
    SCALAPACK_PLARF_VALUE_TYPE tau = SCALAPACK_PLARF_VALUE(0.0, 0.0);
    SCALAPACK_PLARF_VALUE_TYPE c[4] = {
        SCALAPACK_PLARF_VALUE(5.0, 0.0),
        SCALAPACK_PLARF_VALUE(6.0, 1.0),
        SCALAPACK_PLARF_VALUE(7.0, 0.0),
        SCALAPACK_PLARF_VALUE(8.0, 1.0)
    };
    SCALAPACK_PLARF_VALUE_TYPE work[2] = {
        SCALAPACK_PLARF_VALUE(-1.0, 4.0),
        SCALAPACK_PLARF_VALUE(-2.0, 5.0)
    };
    const SCALAPACK_PLARF_VALUE_TYPE expected_c[4] = {
        SCALAPACK_PLARF_VALUE(5.0, 0.0),
        SCALAPACK_PLARF_VALUE(6.0, 1.0),
        SCALAPACK_PLARF_VALUE(7.0, 0.0),
        SCALAPACK_PLARF_VALUE(8.0, 1.0)
    };
    const SCALAPACK_PLARF_VALUE_TYPE expected_work[2] = {
        SCALAPACK_PLARF_VALUE(-1.0, 4.0),
        SCALAPACK_PLARF_VALUE(-2.0, 5.0)
    };

    plarf_fill_desc(descv, 701);
    plarf_fill_desc(descc, 801);

    SCALAPACK_PLARF_FN(&side, &m, &n, v, &iv, &jv, descv, &incv, &tau, c, &ic, &jc, descc, work);

    plarf_assert_array_eq(c, expected_c, 4, SCALAPACK_PLARF_LABEL " zero-tau c");
    plarf_assert_array_eq(work, expected_work, 2, SCALAPACK_PLARF_LABEL " zero-tau work");
}

static void test_zero_dimensions_preserve_matrix_and_work(void) {
    TEST_CASE(SCALAPACK_PLARF_LABEL ": zero dimensions preserve matrix and work");

    char side = 'L';
    int m = 0;
    int n = 2;
    int incv = 1;
    int iv = 41;
    int jv = 43;
    int ic = 45;
    int jc = 47;
    int descv[9];
    int descc[9];
    SCALAPACK_PLARF_VALUE_TYPE v[2] = {
        SCALAPACK_PLARF_VALUE(1.0, 0.0),
        SCALAPACK_PLARF_VALUE(2.0, 0.0)
    };
    SCALAPACK_PLARF_VALUE_TYPE tau = SCALAPACK_PLARF_VALUE(1.0, 0.0);
    SCALAPACK_PLARF_VALUE_TYPE c[2] = {
        SCALAPACK_PLARF_VALUE(10.0, 10.0),
        SCALAPACK_PLARF_VALUE(11.0, 11.0)
    };
    SCALAPACK_PLARF_VALUE_TYPE work[2] = {
        SCALAPACK_PLARF_VALUE(21.0, -1.0),
        SCALAPACK_PLARF_VALUE(22.0, -2.0)
    };
    const SCALAPACK_PLARF_VALUE_TYPE expected_c[2] = {
        SCALAPACK_PLARF_VALUE(10.0, 10.0),
        SCALAPACK_PLARF_VALUE(11.0, 11.0)
    };
    const SCALAPACK_PLARF_VALUE_TYPE expected_work[2] = {
        SCALAPACK_PLARF_VALUE(21.0, -1.0),
        SCALAPACK_PLARF_VALUE(22.0, -2.0)
    };

    plarf_fill_desc(descv, 901);
    plarf_fill_desc(descc, 1001);

    SCALAPACK_PLARF_FN(&side, &m, &n, v, &iv, &jv, descv, &incv, &tau, c, &ic, &jc, descc, work);

    plarf_assert_array_eq(c, expected_c, 2, SCALAPACK_PLARF_LABEL " zero-dim c");
    plarf_assert_array_eq(work, expected_work, 2, SCALAPACK_PLARF_LABEL " zero-dim work");
}

int main(void) {
    test_left_reflector_matches_direct_routine();
    test_right_reflector_matches_direct_routine();
    test_metadata_changes_do_not_alter_results();
    test_zero_tau_preserves_matrix_and_work();
    test_zero_dimensions_preserve_matrix_and_work();
    print_test_summary(SCALAPACK_PLARF_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}