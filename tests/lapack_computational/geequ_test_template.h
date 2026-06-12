#ifndef GEEQU_FN
#error GEEQU_FN must be defined before including this template.
#endif

#ifndef GEEQU_LABEL
#error GEEQU_LABEL must be defined before including this template.
#endif

#ifndef GEEQU_MATRIX_TYPE
#error GEEQU_MATRIX_TYPE must be defined before including this template.
#endif

#ifndef GEEQU_REAL_TYPE
#error GEEQU_REAL_TYPE must be defined before including this template.
#endif

#ifndef GEEQU_VALUE
#error GEEQU_VALUE must be defined before including this template.
#endif

#ifndef GEEQU_ASSERT_NEAR
#error GEEQU_ASSERT_NEAR must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>

static void geequ_assert_array_eq(const GEEQU_REAL_TYPE *actual,
                                  const GEEQU_REAL_TYPE *expected,
                                  int count,
                                  const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        GEEQU_ASSERT_NEAR(actual[index], expected[index], label);
    }
}

static void test_quick_return_sets_identity_scaling(void) {
    TEST_SUITE(GEEQU_LABEL " basic");
    TEST_CASE(GEEQU_LABEL ": m = 0 quick return sets identity scaling");

    int m = 0;
    int n = 2;
    int lda = 1;
    int info = -9;
    GEEQU_MATRIX_TYPE a[1] = { GEEQU_VALUE(0.0, 0.0) };
    GEEQU_REAL_TYPE r[1] = { (GEEQU_REAL_TYPE)-1.0 };
    GEEQU_REAL_TYPE c[2] = { (GEEQU_REAL_TYPE)-2.0, (GEEQU_REAL_TYPE)-3.0 };
    GEEQU_REAL_TYPE rowcnd = (GEEQU_REAL_TYPE)-4.0;
    GEEQU_REAL_TYPE colcnd = (GEEQU_REAL_TYPE)-5.0;
    GEEQU_REAL_TYPE amax = (GEEQU_REAL_TYPE)-6.0;

    GEEQU_FN(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &info);

    ASSERT_EQ_INT(info, 0, GEEQU_LABEL " quick-return info");
    GEEQU_ASSERT_NEAR(rowcnd, (GEEQU_REAL_TYPE)1.0, GEEQU_LABEL " quick-return rowcnd");
    GEEQU_ASSERT_NEAR(colcnd, (GEEQU_REAL_TYPE)1.0, GEEQU_LABEL " quick-return colcnd");
    GEEQU_ASSERT_NEAR(amax, (GEEQU_REAL_TYPE)0.0, GEEQU_LABEL " quick-return amax");
}

static void test_invalid_lda_reports_argument_four(void) {
    TEST_CASE(GEEQU_LABEL ": invalid lda reports argument four");

    int m = 2;
    int n = 1;
    int lda = 1;
    int info = -9;
    GEEQU_MATRIX_TYPE a[2] = {
        GEEQU_VALUE(1.0, 0.0),
        GEEQU_VALUE(2.0, 0.0)
    };
    GEEQU_REAL_TYPE r[2] = { 0 };
    GEEQU_REAL_TYPE c[1] = { 0 };
    GEEQU_REAL_TYPE rowcnd = (GEEQU_REAL_TYPE)0.0;
    GEEQU_REAL_TYPE colcnd = (GEEQU_REAL_TYPE)0.0;
    GEEQU_REAL_TYPE amax = (GEEQU_REAL_TYPE)0.0;

    GEEQU_FN(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &info);

    ASSERT_EQ_INT(info, -4, GEEQU_LABEL " invalid-lda info");
}

static void test_zero_row_reports_first_zero_row(void) {
    TEST_CASE(GEEQU_LABEL ": zero row reports row index");

    int m = 2;
    int n = 2;
    int lda = 2;
    int info = -9;
    GEEQU_MATRIX_TYPE a[4] = {
        GEEQU_VALUE(0.0, 0.0),
        GEEQU_VALUE(2.0, 0.0),
        GEEQU_VALUE(0.0, 0.0),
        GEEQU_VALUE(3.0, 0.0)
    };
    GEEQU_REAL_TYPE r[2] = { 0 };
    GEEQU_REAL_TYPE c[2] = { 0 };
    GEEQU_REAL_TYPE rowcnd = (GEEQU_REAL_TYPE)0.0;
    GEEQU_REAL_TYPE colcnd = (GEEQU_REAL_TYPE)0.0;
    GEEQU_REAL_TYPE amax = (GEEQU_REAL_TYPE)0.0;

    GEEQU_FN(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &info);

    ASSERT_EQ_INT(info, 1, GEEQU_LABEL " zero-row info");
}

static void test_zero_column_reports_column_index(void) {
    TEST_CASE(GEEQU_LABEL ": zero column reports column index");

    int m = 2;
    int n = 2;
    int lda = 2;
    int info = -9;
    GEEQU_MATRIX_TYPE a[4] = {
        GEEQU_VALUE(1.0, 0.0),
        GEEQU_VALUE(2.0, 0.0),
        GEEQU_VALUE(0.0, 0.0),
        GEEQU_VALUE(0.0, 0.0)
    };
    GEEQU_REAL_TYPE r[2] = { 0 };
    GEEQU_REAL_TYPE c[2] = { 0 };
    GEEQU_REAL_TYPE rowcnd = (GEEQU_REAL_TYPE)0.0;
    GEEQU_REAL_TYPE colcnd = (GEEQU_REAL_TYPE)0.0;
    GEEQU_REAL_TYPE amax = (GEEQU_REAL_TYPE)0.0;

    GEEQU_FN(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &info);

    ASSERT_EQ_INT(info, 4, GEEQU_LABEL " zero-column info");
}

static void test_scaling_matches_expected_factors(void) {
    TEST_CASE(GEEQU_LABEL ": scaling matches expected factors");

    int m = 2;
    int n = 2;
    int lda = 2;
    int info = -9;
    GEEQU_MATRIX_TYPE a[4] = {
        GEEQU_VALUE(1.0, 0.0),
        GEEQU_VALUE(2.0, 0.0),
        GEEQU_VALUE(4.0, 0.0),
        GEEQU_VALUE(8.0, 0.0)
    };
    GEEQU_REAL_TYPE r[2] = { 0 };
    GEEQU_REAL_TYPE c[2] = { 0 };
    GEEQU_REAL_TYPE expected_r[2] = {
        (GEEQU_REAL_TYPE)0.25,
        (GEEQU_REAL_TYPE)0.125
    };
    GEEQU_REAL_TYPE expected_c[2] = {
        (GEEQU_REAL_TYPE)4.0,
        (GEEQU_REAL_TYPE)1.0
    };
    GEEQU_REAL_TYPE rowcnd = (GEEQU_REAL_TYPE)0.0;
    GEEQU_REAL_TYPE colcnd = (GEEQU_REAL_TYPE)0.0;
    GEEQU_REAL_TYPE amax = (GEEQU_REAL_TYPE)0.0;

    GEEQU_FN(&m, &n, a, &lda, r, c, &rowcnd, &colcnd, &amax, &info);

    ASSERT_EQ_INT(info, 0, GEEQU_LABEL " scaling info");
    geequ_assert_array_eq(r, expected_r, 2, GEEQU_LABEL " scaling r");
    geequ_assert_array_eq(c, expected_c, 2, GEEQU_LABEL " scaling c");
    GEEQU_ASSERT_NEAR(rowcnd, (GEEQU_REAL_TYPE)0.5, GEEQU_LABEL " scaling rowcnd");
    GEEQU_ASSERT_NEAR(colcnd, (GEEQU_REAL_TYPE)0.25, GEEQU_LABEL " scaling colcnd");
    GEEQU_ASSERT_NEAR(amax, (GEEQU_REAL_TYPE)8.0, GEEQU_LABEL " scaling amax");
}

int main(void) {
    test_quick_return_sets_identity_scaling();
    test_invalid_lda_reports_argument_four();
    test_zero_row_reports_first_zero_row();
    test_zero_column_reports_column_index();
    test_scaling_matches_expected_factors();
    print_test_summary(GEEQU_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
