#ifndef SCALAPACK_PLAPIV_FN
#error SCALAPACK_PLAPIV_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLAPIV_LABEL
#error SCALAPACK_PLAPIV_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PLAPIV_VALUE_TYPE
#error SCALAPACK_PLAPIV_VALUE_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLAPIV_VALUE
#error SCALAPACK_PLAPIV_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLAPIV_ASSERT_EQ
#error SCALAPACK_PLAPIV_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>

static void plapiv_fill_desc(int desc[9], int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index * 7;
    }
}

static void plapiv_assert_array_eq(const SCALAPACK_PLAPIV_VALUE_TYPE *actual,
                                   const SCALAPACK_PLAPIV_VALUE_TYPE *expected,
                                   int count,
                                   const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PLAPIV_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void plapiv_assert_perm_eq(const int *actual,
                                  const int *expected,
                                  int count,
                                  const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        ASSERT_EQ_INT(actual[index], expected[index], label);
    }
}

static void test_forward_cycle_reorders_columns_and_restores_pivots(void) {
    TEST_SUITE(SCALAPACK_PLAPIV_LABEL " basic");
    TEST_CASE(SCALAPACK_PLAPIV_LABEL
              ": forward permutation reorders columns and restores pivots");

    int forwrd = 1;
    int m = 2;
    int n = 3;
    int ix = 5;
    int jx = 7;
    int descx[9];
    int descipiv[9];
    SCALAPACK_PLAPIV_VALUE_TYPE x[6] = {
        SCALAPACK_PLAPIV_VALUE(1.0, 10.0),
        SCALAPACK_PLAPIV_VALUE(2.0, 20.0),
        SCALAPACK_PLAPIV_VALUE(3.0, 30.0),
        SCALAPACK_PLAPIV_VALUE(4.0, 40.0),
        SCALAPACK_PLAPIV_VALUE(5.0, 50.0),
        SCALAPACK_PLAPIV_VALUE(6.0, 60.0)
    };
    int ipiv[3] = {3, 1, 2};
    const SCALAPACK_PLAPIV_VALUE_TYPE expected_x[6] = {
        SCALAPACK_PLAPIV_VALUE(5.0, 50.0),
        SCALAPACK_PLAPIV_VALUE(6.0, 60.0),
        SCALAPACK_PLAPIV_VALUE(1.0, 10.0),
        SCALAPACK_PLAPIV_VALUE(2.0, 20.0),
        SCALAPACK_PLAPIV_VALUE(3.0, 30.0),
        SCALAPACK_PLAPIV_VALUE(4.0, 40.0)
    };
    const int expected_ipiv[3] = {3, 1, 2};

    plapiv_fill_desc(descx, 11);
    plapiv_fill_desc(descipiv, 71);

    SCALAPACK_PLAPIV_FN(&forwrd, &m, &n, x, &ix, &jx, descx, ipiv, descipiv);

    plapiv_assert_array_eq(x, expected_x, 6, SCALAPACK_PLAPIV_LABEL " forward x");
    plapiv_assert_perm_eq(ipiv, expected_ipiv, 3, SCALAPACK_PLAPIV_LABEL " forward ipiv");
}

static void test_backward_cycle_reorders_columns_and_restores_pivots(void) {
    TEST_CASE(SCALAPACK_PLAPIV_LABEL
              ": backward permutation reorders columns and restores pivots");

    int forwrd = 0;
    int m = 2;
    int n = 3;
    int ix = 3;
    int jx = 9;
    int descx[9];
    int descipiv[9];
    SCALAPACK_PLAPIV_VALUE_TYPE x[6] = {
        SCALAPACK_PLAPIV_VALUE(1.0, 10.0),
        SCALAPACK_PLAPIV_VALUE(2.0, 20.0),
        SCALAPACK_PLAPIV_VALUE(3.0, 30.0),
        SCALAPACK_PLAPIV_VALUE(4.0, 40.0),
        SCALAPACK_PLAPIV_VALUE(5.0, 50.0),
        SCALAPACK_PLAPIV_VALUE(6.0, 60.0)
    };
    int ipiv[3] = {3, 1, 2};
    const SCALAPACK_PLAPIV_VALUE_TYPE expected_x[6] = {
        SCALAPACK_PLAPIV_VALUE(3.0, 30.0),
        SCALAPACK_PLAPIV_VALUE(4.0, 40.0),
        SCALAPACK_PLAPIV_VALUE(5.0, 50.0),
        SCALAPACK_PLAPIV_VALUE(6.0, 60.0),
        SCALAPACK_PLAPIV_VALUE(1.0, 10.0),
        SCALAPACK_PLAPIV_VALUE(2.0, 20.0)
    };
    const int expected_ipiv[3] = {3, 1, 2};

    plapiv_fill_desc(descx, 101);
    plapiv_fill_desc(descipiv, 151);

    SCALAPACK_PLAPIV_FN(&forwrd, &m, &n, x, &ix, &jx, descx, ipiv, descipiv);

    plapiv_assert_array_eq(x, expected_x, 6, SCALAPACK_PLAPIV_LABEL " backward x");
    plapiv_assert_perm_eq(ipiv, expected_ipiv, 3, SCALAPACK_PLAPIV_LABEL " backward ipiv");
}

static void test_offsets_and_descriptors_are_ignored(void) {
    TEST_CASE(SCALAPACK_PLAPIV_LABEL
              ": descriptor and offset changes do not alter permutation results");

    int forwrd = 1;
    int m = 2;
    int n = 3;
    int ix1 = 1;
    int jx1 = 1;
    int ix2 = 13;
    int jx2 = 17;
    int descx1[9];
    int descipiv1[9];
    int descx2[9];
    int descipiv2[9];
    SCALAPACK_PLAPIV_VALUE_TYPE x1[6] = {
        SCALAPACK_PLAPIV_VALUE(-1.0, 2.0),
        SCALAPACK_PLAPIV_VALUE(3.0, -4.0),
        SCALAPACK_PLAPIV_VALUE(5.0, 6.0),
        SCALAPACK_PLAPIV_VALUE(-7.0, 8.0),
        SCALAPACK_PLAPIV_VALUE(9.0, -10.0),
        SCALAPACK_PLAPIV_VALUE(11.0, 12.0)
    };
    SCALAPACK_PLAPIV_VALUE_TYPE x2[6] = {
        SCALAPACK_PLAPIV_VALUE(-1.0, 2.0),
        SCALAPACK_PLAPIV_VALUE(3.0, -4.0),
        SCALAPACK_PLAPIV_VALUE(5.0, 6.0),
        SCALAPACK_PLAPIV_VALUE(-7.0, 8.0),
        SCALAPACK_PLAPIV_VALUE(9.0, -10.0),
        SCALAPACK_PLAPIV_VALUE(11.0, 12.0)
    };
    int ipiv1[3] = {2, 3, 1};
    int ipiv2[3] = {2, 3, 1};
    const int expected_ipiv[3] = {2, 3, 1};

    plapiv_fill_desc(descx1, 21);
    plapiv_fill_desc(descipiv1, 31);
    plapiv_fill_desc(descx2, 221);
    plapiv_fill_desc(descipiv2, 331);

    SCALAPACK_PLAPIV_FN(&forwrd, &m, &n, x1, &ix1, &jx1, descx1, ipiv1, descipiv1);
    SCALAPACK_PLAPIV_FN(&forwrd, &m, &n, x2, &ix2, &jx2, descx2, ipiv2, descipiv2);

    plapiv_assert_array_eq(x1, x2, 6, SCALAPACK_PLAPIV_LABEL " ignored metadata x");
    plapiv_assert_perm_eq(ipiv1, expected_ipiv, 3, SCALAPACK_PLAPIV_LABEL " ignored metadata ipiv1");
    plapiv_assert_perm_eq(ipiv2, expected_ipiv, 3, SCALAPACK_PLAPIV_LABEL " ignored metadata ipiv2");
}

static void test_single_column_quick_return_preserves_matrix_and_pivots(void) {
    TEST_CASE(SCALAPACK_PLAPIV_LABEL
              ": single-column input preserves matrix and pivots");

    int forwrd = 1;
    int m = 3;
    int n = 1;
    int ix = 4;
    int jx = 8;
    int descx[9];
    int descipiv[9];
    SCALAPACK_PLAPIV_VALUE_TYPE x[3] = {
        SCALAPACK_PLAPIV_VALUE(7.0, 70.0),
        SCALAPACK_PLAPIV_VALUE(8.0, 80.0),
        SCALAPACK_PLAPIV_VALUE(9.0, 90.0)
    };
    int ipiv[1] = {1};
    const SCALAPACK_PLAPIV_VALUE_TYPE expected_x[3] = {
        SCALAPACK_PLAPIV_VALUE(7.0, 70.0),
        SCALAPACK_PLAPIV_VALUE(8.0, 80.0),
        SCALAPACK_PLAPIV_VALUE(9.0, 90.0)
    };
    const int expected_ipiv[1] = {1};

    plapiv_fill_desc(descx, 401);
    plapiv_fill_desc(descipiv, 451);

    SCALAPACK_PLAPIV_FN(&forwrd, &m, &n, x, &ix, &jx, descx, ipiv, descipiv);

    plapiv_assert_array_eq(x, expected_x, 3, SCALAPACK_PLAPIV_LABEL " single-column x");
    plapiv_assert_perm_eq(ipiv, expected_ipiv, 1, SCALAPACK_PLAPIV_LABEL " single-column ipiv");
}

static void test_zero_rows_preserve_output_and_restore_pivots(void) {
    TEST_CASE(SCALAPACK_PLAPIV_LABEL
              ": zero rows preserve output while restoring pivots");

    int forwrd = 0;
    int m = 0;
    int n = 3;
    int ix = 6;
    int jx = 12;
    int descx[9];
    int descipiv[9];
    SCALAPACK_PLAPIV_VALUE_TYPE x[2] = {
        SCALAPACK_PLAPIV_VALUE(12.0, -3.0),
        SCALAPACK_PLAPIV_VALUE(-4.0, 5.0)
    };
    int ipiv[3] = {2, 3, 1};
    const SCALAPACK_PLAPIV_VALUE_TYPE expected_x[2] = {
        SCALAPACK_PLAPIV_VALUE(12.0, -3.0),
        SCALAPACK_PLAPIV_VALUE(-4.0, 5.0)
    };
    const int expected_ipiv[3] = {2, 3, 1};

    plapiv_fill_desc(descx, 501);
    plapiv_fill_desc(descipiv, 551);

    SCALAPACK_PLAPIV_FN(&forwrd, &m, &n, x, &ix, &jx, descx, ipiv, descipiv);

    plapiv_assert_array_eq(x, expected_x, 2, SCALAPACK_PLAPIV_LABEL " zero-row x");
    plapiv_assert_perm_eq(ipiv, expected_ipiv, 3, SCALAPACK_PLAPIV_LABEL " zero-row ipiv");
}

int main(void) {
    test_forward_cycle_reorders_columns_and_restores_pivots();
    test_backward_cycle_reorders_columns_and_restores_pivots();
    test_offsets_and_descriptors_are_ignored();
    test_single_column_quick_return_preserves_matrix_and_pivots();
    test_zero_rows_preserve_output_and_restore_pivots();
    print_test_summary(SCALAPACK_PLAPIV_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}