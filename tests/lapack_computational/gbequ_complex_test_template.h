#ifndef GBEQU_FN
#error GBEQU_FN must be defined before including this template.
#endif

#ifndef GBEQU_LABEL
#error GBEQU_LABEL must be defined before including this template.
#endif

#ifndef GBEQU_MATRIX_TYPE
#error GBEQU_MATRIX_TYPE must be defined before including this template.
#endif

#ifndef GBEQU_REAL_TYPE
#error GBEQU_REAL_TYPE must be defined before including this template.
#endif

#ifndef GBEQU_MATRIX_VALUE
#error GBEQU_MATRIX_VALUE must be defined before including this template.
#endif

#ifndef GBEQU_ASSERT_NEAR
#error GBEQU_ASSERT_NEAR must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>

static void gbequ_assert_array_eq(const GBEQU_REAL_TYPE *actual,
                                  const GBEQU_REAL_TYPE *expected,
                                  int count,
                                  const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        GBEQU_ASSERT_NEAR(actual[index], expected[index], label);
    }
}

static void test_quick_return_sets_identity_scaling(void) {
    TEST_SUITE(GBEQU_LABEL " basic");
    TEST_CASE(GBEQU_LABEL ": m = 0 quick return sets identity scaling");

    int m = 0;
    int n = 2;
    int kl = 0;
    int ku = 0;
    int ldab = 1;
    int info = -9;
    GBEQU_MATRIX_TYPE ab[1] = { GBEQU_MATRIX_VALUE(0.0, 0.0) };
    GBEQU_REAL_TYPE r[1] = { (GBEQU_REAL_TYPE)-1.0 };
    GBEQU_REAL_TYPE c[2] = { (GBEQU_REAL_TYPE)-2.0, (GBEQU_REAL_TYPE)-3.0 };
    GBEQU_REAL_TYPE rowcnd = (GBEQU_REAL_TYPE)-4.0;
    GBEQU_REAL_TYPE colcnd = (GBEQU_REAL_TYPE)-5.0;
    GBEQU_REAL_TYPE amax = (GBEQU_REAL_TYPE)-6.0;

    GBEQU_FN(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &info);

    ASSERT_EQ_INT(info, 0, GBEQU_LABEL " quick-return info");
    GBEQU_ASSERT_NEAR(rowcnd, (GBEQU_REAL_TYPE)1.0, GBEQU_LABEL " quick-return rowcnd");
    GBEQU_ASSERT_NEAR(colcnd, (GBEQU_REAL_TYPE)1.0, GBEQU_LABEL " quick-return colcnd");
    GBEQU_ASSERT_NEAR(amax, (GBEQU_REAL_TYPE)0.0, GBEQU_LABEL " quick-return amax");
}

static void test_invalid_ldab_reports_argument_six(void) {
    TEST_CASE(GBEQU_LABEL ": invalid ldab reports argument six");

    int m = 1;
    int n = 1;
    int kl = 1;
    int ku = 1;
    int ldab = 2;
    int info = -9;
    GBEQU_MATRIX_TYPE ab[2] = {
        GBEQU_MATRIX_VALUE(0.0, 0.0),
        GBEQU_MATRIX_VALUE(1.0, 0.0)
    };
    GBEQU_REAL_TYPE r[1] = { 0 };
    GBEQU_REAL_TYPE c[1] = { 0 };
    GBEQU_REAL_TYPE rowcnd = (GBEQU_REAL_TYPE)0.0;
    GBEQU_REAL_TYPE colcnd = (GBEQU_REAL_TYPE)0.0;
    GBEQU_REAL_TYPE amax = (GBEQU_REAL_TYPE)0.0;

    GBEQU_FN(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &info);

    ASSERT_EQ_INT(info, -6, GBEQU_LABEL " invalid-ldab info");
}

static void test_zero_row_reports_row_index(void) {
    TEST_CASE(GBEQU_LABEL ": zero row reports row index");

    int m = 2;
    int n = 2;
    int kl = 0;
    int ku = 0;
    int ldab = 1;
    int info = -9;
    GBEQU_MATRIX_TYPE ab[2] = {
        GBEQU_MATRIX_VALUE(0.0, 0.0),
        GBEQU_MATRIX_VALUE(2.0, 0.0)
    };
    GBEQU_REAL_TYPE r[2] = { 0 };
    GBEQU_REAL_TYPE c[2] = { 0 };
    GBEQU_REAL_TYPE rowcnd = (GBEQU_REAL_TYPE)0.0;
    GBEQU_REAL_TYPE colcnd = (GBEQU_REAL_TYPE)0.0;
    GBEQU_REAL_TYPE amax = (GBEQU_REAL_TYPE)0.0;

    GBEQU_FN(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &info);

    ASSERT_EQ_INT(info, 1, GBEQU_LABEL " zero-row info");
}

static void test_zero_column_reports_column_index(void) {
    TEST_CASE(GBEQU_LABEL ": zero column reports column index");

    int m = 1;
    int n = 2;
    int kl = 0;
    int ku = 1;
    int ldab = 2;
    int info = -9;
    GBEQU_MATRIX_TYPE ab[4] = {
        GBEQU_MATRIX_VALUE(0.0, 0.0),
        GBEQU_MATRIX_VALUE(1.0, 0.0),
        GBEQU_MATRIX_VALUE(0.0, 0.0),
        GBEQU_MATRIX_VALUE(0.0, 0.0)
    };
    GBEQU_REAL_TYPE r[1] = { 0 };
    GBEQU_REAL_TYPE c[2] = { 0 };
    GBEQU_REAL_TYPE rowcnd = (GBEQU_REAL_TYPE)0.0;
    GBEQU_REAL_TYPE colcnd = (GBEQU_REAL_TYPE)0.0;
    GBEQU_REAL_TYPE amax = (GBEQU_REAL_TYPE)0.0;

    GBEQU_FN(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &info);

    ASSERT_EQ_INT(info, 3, GBEQU_LABEL " zero-column info");
}

static void test_one_by_one_scaling_matches_expected_values(void) {
    TEST_CASE(GBEQU_LABEL ": 1x1 scaling matches expected values");

    int m = 1;
    int n = 1;
    int kl = 0;
    int ku = 0;
    int ldab = 1;
    int info = -9;
    GBEQU_MATRIX_TYPE ab[1] = { GBEQU_MATRIX_VALUE(4.0, 0.0) };
    GBEQU_REAL_TYPE r[1] = { 0 };
    GBEQU_REAL_TYPE c[1] = { 0 };
    GBEQU_REAL_TYPE expected_r[1] = { (GBEQU_REAL_TYPE)0.25 };
    GBEQU_REAL_TYPE expected_c[1] = { (GBEQU_REAL_TYPE)1.0 };
    GBEQU_REAL_TYPE rowcnd = (GBEQU_REAL_TYPE)0.0;
    GBEQU_REAL_TYPE colcnd = (GBEQU_REAL_TYPE)0.0;
    GBEQU_REAL_TYPE amax = (GBEQU_REAL_TYPE)0.0;

    GBEQU_FN(&m, &n, &kl, &ku, ab, &ldab, r, c, &rowcnd, &colcnd, &amax, &info);

    ASSERT_EQ_INT(info, 0, GBEQU_LABEL " scaling info");
    gbequ_assert_array_eq(r, expected_r, 1, GBEQU_LABEL " scaling r");
    gbequ_assert_array_eq(c, expected_c, 1, GBEQU_LABEL " scaling c");
    GBEQU_ASSERT_NEAR(rowcnd, (GBEQU_REAL_TYPE)1.0, GBEQU_LABEL " scaling rowcnd");
    GBEQU_ASSERT_NEAR(colcnd, (GBEQU_REAL_TYPE)1.0, GBEQU_LABEL " scaling colcnd");
    GBEQU_ASSERT_NEAR(amax, (GBEQU_REAL_TYPE)4.0, GBEQU_LABEL " scaling amax");
}

int main(void) {
    test_quick_return_sets_identity_scaling();
    test_invalid_ldab_reports_argument_six();
    test_zero_row_reports_row_index();
    test_zero_column_reports_column_index();
    test_one_by_one_scaling_matches_expected_values();
    print_test_summary(GBEQU_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
