#ifndef SCALAPACK_PLARFB_FN
#error SCALAPACK_PLARFB_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARFB_DIRECT_FN
#error SCALAPACK_PLARFB_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARFB_LABEL
#error SCALAPACK_PLARFB_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARFB_VALUE_TYPE
#error SCALAPACK_PLARFB_VALUE_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARFB_VALUE
#error SCALAPACK_PLARFB_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARFB_ASSERT_EQ
#error SCALAPACK_PLARFB_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void plarfb_fill_desc(int desc[9], int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index * 11;
    }
}

static void plarfb_assert_array_eq(const SCALAPACK_PLARFB_VALUE_TYPE *actual,
                                   const SCALAPACK_PLARFB_VALUE_TYPE *expected,
                                   int count,
                                   const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PLARFB_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_left_column_storev_matches_direct_routine(void) {
    TEST_SUITE(SCALAPACK_PLARFB_LABEL " basic");
    TEST_CASE(SCALAPACK_PLARFB_LABEL ": left column-storev path matches direct routine");

    char side = 'L';
    char trans = 'N';
    char direct = 'F';
    char storev = 'C';
    int m = 3;
    int n = 2;
    int k = 2;
    int ldv = 3;
    int ldt = 2;
    int ldc = 3;
    int ldwork = 2;
    int iv = 3;
    int jv = 5;
    int it = 7;
    int jt = 9;
    int ic = 11;
    int jc = 13;
    int descv[9];
    int desct[9];
    int descc[9];
    SCALAPACK_PLARFB_VALUE_TYPE v[6] = {
        SCALAPACK_PLARFB_VALUE(1.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.5, 0.25),
        SCALAPACK_PLARFB_VALUE(-0.75, 0.5),
        SCALAPACK_PLARFB_VALUE(0.0, 0.0),
        SCALAPACK_PLARFB_VALUE(1.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.25, -0.5)
    };
    SCALAPACK_PLARFB_VALUE_TYPE t[4] = {
        SCALAPACK_PLARFB_VALUE(1.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.0, 0.0),
        SCALAPACK_PLARFB_VALUE(-0.25, 0.5),
        SCALAPACK_PLARFB_VALUE(0.75, -0.125)
    };
    SCALAPACK_PLARFB_VALUE_TYPE direct_c[6] = {
        SCALAPACK_PLARFB_VALUE(1.0, 0.5),
        SCALAPACK_PLARFB_VALUE(-2.0, 1.0),
        SCALAPACK_PLARFB_VALUE(3.0, -1.5),
        SCALAPACK_PLARFB_VALUE(4.0, 2.5),
        SCALAPACK_PLARFB_VALUE(-5.0, -0.25),
        SCALAPACK_PLARFB_VALUE(6.0, 0.75)
    };
    SCALAPACK_PLARFB_VALUE_TYPE wrapper_c[6];
    SCALAPACK_PLARFB_VALUE_TYPE direct_work[4] = {
        SCALAPACK_PLARFB_VALUE(0.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.0, 0.0)
    };
    SCALAPACK_PLARFB_VALUE_TYPE wrapper_work[4] = {
        SCALAPACK_PLARFB_VALUE(0.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.0, 0.0)
    };

    plarfb_fill_desc(descv, 101);
    plarfb_fill_desc(desct, 201);
    plarfb_fill_desc(descc, 301);
    memcpy(wrapper_c, direct_c, sizeof(direct_c));

    SCALAPACK_PLARFB_DIRECT_FN(
        &side, &trans, &direct, &storev, &m, &n, &k,
        v, &ldv, t, &ldt, direct_c, &ldc, direct_work, &ldwork);
    SCALAPACK_PLARFB_FN(
        &side, &trans, &direct, &storev, &m, &n, &k,
        v, &iv, &jv, descv, t, &it, &jt, desct,
        wrapper_c, &ic, &jc, descc, wrapper_work, &ldwork);

    plarfb_assert_array_eq(wrapper_c, direct_c, 6, SCALAPACK_PLARFB_LABEL " left c");
    plarfb_assert_array_eq(wrapper_work, direct_work, 4, SCALAPACK_PLARFB_LABEL " left work");
}

static void test_right_column_storev_non_square_matches_direct_routine(void) {
    TEST_CASE(SCALAPACK_PLARFB_LABEL
              ": right column-storev non-square path matches direct routine");

    char side = 'R';
    char trans = 'C';
    char direct = 'F';
    char storev = 'C';
    int m = 2;
    int n = 3;
    int k = 2;
    int ldv = 3;
    int ldt = 2;
    int ldc = 2;
    int ldwork = 2;
    int iv = 13;
    int jv = 15;
    int it = 17;
    int jt = 19;
    int ic = 21;
    int jc = 23;
    int descv[9];
    int desct[9];
    int descc[9];
    SCALAPACK_PLARFB_VALUE_TYPE v[6] = {
        SCALAPACK_PLARFB_VALUE(1.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.5, -0.25),
        SCALAPACK_PLARFB_VALUE(-0.75, 0.5),
        SCALAPACK_PLARFB_VALUE(0.0, 0.0),
        SCALAPACK_PLARFB_VALUE(1.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.25, 0.75)
    };
    SCALAPACK_PLARFB_VALUE_TYPE t[4] = {
        SCALAPACK_PLARFB_VALUE(1.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.125, -0.25),
        SCALAPACK_PLARFB_VALUE(0.5, 0.25)
    };
    SCALAPACK_PLARFB_VALUE_TYPE direct_c[6] = {
        SCALAPACK_PLARFB_VALUE(1.0, 0.0),
        SCALAPACK_PLARFB_VALUE(2.0, 1.0),
        SCALAPACK_PLARFB_VALUE(3.0, -1.0),
        SCALAPACK_PLARFB_VALUE(4.0, 0.5),
        SCALAPACK_PLARFB_VALUE(5.0, -0.5),
        SCALAPACK_PLARFB_VALUE(6.0, 1.5)
    };
    SCALAPACK_PLARFB_VALUE_TYPE wrapper_c[6];
    SCALAPACK_PLARFB_VALUE_TYPE direct_work[4] = {
        SCALAPACK_PLARFB_VALUE(0.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.0, 0.0)
    };
    SCALAPACK_PLARFB_VALUE_TYPE wrapper_work[4] = {
        SCALAPACK_PLARFB_VALUE(0.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.0, 0.0)
    };

    plarfb_fill_desc(descv, 401);
    plarfb_fill_desc(desct, 501);
    plarfb_fill_desc(descc, 601);
    memcpy(wrapper_c, direct_c, sizeof(direct_c));

    SCALAPACK_PLARFB_DIRECT_FN(
        &side, &trans, &direct, &storev, &m, &n, &k,
        v, &ldv, t, &ldt, direct_c, &ldc, direct_work, &ldwork);
    SCALAPACK_PLARFB_FN(
        &side, &trans, &direct, &storev, &m, &n, &k,
        v, &iv, &jv, descv, t, &it, &jt, desct,
        wrapper_c, &ic, &jc, descc, wrapper_work, &ldwork);

    plarfb_assert_array_eq(wrapper_c, direct_c, 6, SCALAPACK_PLARFB_LABEL " right c");
    plarfb_assert_array_eq(wrapper_work, direct_work, 4, SCALAPACK_PLARFB_LABEL " right work");
}

static void test_left_row_storev_non_square_matches_direct_routine(void) {
    TEST_CASE(SCALAPACK_PLARFB_LABEL
              ": left row-storev non-square path matches direct routine");

    char side = 'L';
    char trans = 'N';
    char direct = 'F';
    char storev = 'R';
    int m = 3;
    int n = 2;
    int k = 2;
    int ldv = 2;
    int ldt = 2;
    int ldc = 3;
    int ldwork = 2;
    int iv = 31;
    int jv = 33;
    int it = 35;
    int jt = 37;
    int ic = 39;
    int jc = 41;
    int descv[9];
    int desct[9];
    int descc[9];
    SCALAPACK_PLARFB_VALUE_TYPE v[9] = {
        SCALAPACK_PLARFB_VALUE(1.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.5, 0.25),
        SCALAPACK_PLARFB_VALUE(1.0, 0.0),
        SCALAPACK_PLARFB_VALUE(-0.75, 0.5),
        SCALAPACK_PLARFB_VALUE(0.25, -0.5),
        SCALAPACK_PLARFB_VALUE(8.0, 8.0),
        SCALAPACK_PLARFB_VALUE(-9.0, 9.0),
        SCALAPACK_PLARFB_VALUE(10.0, -10.0)
    };
    SCALAPACK_PLARFB_VALUE_TYPE t[4] = {
        SCALAPACK_PLARFB_VALUE(1.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.0, 0.0),
        SCALAPACK_PLARFB_VALUE(-0.125, 0.25),
        SCALAPACK_PLARFB_VALUE(0.625, -0.375)
    };
    SCALAPACK_PLARFB_VALUE_TYPE direct_c[6] = {
        SCALAPACK_PLARFB_VALUE(2.0, 0.25),
        SCALAPACK_PLARFB_VALUE(-3.0, 1.5),
        SCALAPACK_PLARFB_VALUE(4.0, -2.0),
        SCALAPACK_PLARFB_VALUE(5.0, 2.5),
        SCALAPACK_PLARFB_VALUE(-6.0, -0.5),
        SCALAPACK_PLARFB_VALUE(7.0, 1.0)
    };
    SCALAPACK_PLARFB_VALUE_TYPE wrapper_c[6];
    SCALAPACK_PLARFB_VALUE_TYPE direct_work[4] = {
        SCALAPACK_PLARFB_VALUE(0.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.0, 0.0)
    };
    SCALAPACK_PLARFB_VALUE_TYPE wrapper_work[4] = {
        SCALAPACK_PLARFB_VALUE(0.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.0, 0.0)
    };

    plarfb_fill_desc(descv, 701);
    plarfb_fill_desc(desct, 801);
    plarfb_fill_desc(descc, 901);
    memcpy(wrapper_c, direct_c, sizeof(direct_c));

    SCALAPACK_PLARFB_DIRECT_FN(
        &side, &trans, &direct, &storev, &m, &n, &k,
        v, &ldv, t, &ldt, direct_c, &ldc, direct_work, &ldwork);
    SCALAPACK_PLARFB_FN(
        &side, &trans, &direct, &storev, &m, &n, &k,
        v, &iv, &jv, descv, t, &it, &jt, desct,
        wrapper_c, &ic, &jc, descc, wrapper_work, &ldwork);

    plarfb_assert_array_eq(wrapper_c, direct_c, 6, SCALAPACK_PLARFB_LABEL " row-storev c");
    plarfb_assert_array_eq(wrapper_work, direct_work, 4, SCALAPACK_PLARFB_LABEL " row-storev work");
}

static void test_metadata_is_ignored(void) {
    TEST_CASE(SCALAPACK_PLARFB_LABEL
              ": descriptor and offset changes do not alter wrapper results");

    char side = 'l';
    char trans = 'n';
    char direct = 'f';
    char storev = 'c';
    int m = 3;
    int n = 2;
    int k = 2;
    int ldwork = 2;
    int iv1 = 1;
    int jv1 = 1;
    int it1 = 1;
    int jt1 = 1;
    int ic1 = 1;
    int jc1 = 1;
    int iv2 = 101;
    int jv2 = 103;
    int it2 = 105;
    int jt2 = 107;
    int ic2 = 109;
    int jc2 = 111;
    int descv1[9];
    int desct1[9];
    int descc1[9];
    int descv2[9];
    int desct2[9];
    int descc2[9];
    SCALAPACK_PLARFB_VALUE_TYPE v[6] = {
        SCALAPACK_PLARFB_VALUE(1.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.5, 0.25),
        SCALAPACK_PLARFB_VALUE(-0.75, 0.5),
        SCALAPACK_PLARFB_VALUE(0.0, 0.0),
        SCALAPACK_PLARFB_VALUE(1.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.25, -0.5)
    };
    SCALAPACK_PLARFB_VALUE_TYPE t[4] = {
        SCALAPACK_PLARFB_VALUE(1.0, 0.0),
        SCALAPACK_PLARFB_VALUE(0.0, 0.0),
        SCALAPACK_PLARFB_VALUE(-0.25, 0.5),
        SCALAPACK_PLARFB_VALUE(0.75, -0.125)
    };
    SCALAPACK_PLARFB_VALUE_TYPE c1[6] = {
        SCALAPACK_PLARFB_VALUE(1.0, 0.5),
        SCALAPACK_PLARFB_VALUE(-2.0, 1.0),
        SCALAPACK_PLARFB_VALUE(3.0, -1.5),
        SCALAPACK_PLARFB_VALUE(4.0, 2.5),
        SCALAPACK_PLARFB_VALUE(-5.0, -0.25),
        SCALAPACK_PLARFB_VALUE(6.0, 0.75)
    };
    SCALAPACK_PLARFB_VALUE_TYPE c2[6] = {
        SCALAPACK_PLARFB_VALUE(1.0, 0.5),
        SCALAPACK_PLARFB_VALUE(-2.0, 1.0),
        SCALAPACK_PLARFB_VALUE(3.0, -1.5),
        SCALAPACK_PLARFB_VALUE(4.0, 2.5),
        SCALAPACK_PLARFB_VALUE(-5.0, -0.25),
        SCALAPACK_PLARFB_VALUE(6.0, 0.75)
    };
    SCALAPACK_PLARFB_VALUE_TYPE work1[4] = {
        SCALAPACK_PLARFB_VALUE(21.0, 1.0),
        SCALAPACK_PLARFB_VALUE(22.0, 2.0),
        SCALAPACK_PLARFB_VALUE(23.0, 3.0),
        SCALAPACK_PLARFB_VALUE(24.0, 4.0)
    };
    SCALAPACK_PLARFB_VALUE_TYPE work2[4] = {
        SCALAPACK_PLARFB_VALUE(-21.0, -1.0),
        SCALAPACK_PLARFB_VALUE(-22.0, -2.0),
        SCALAPACK_PLARFB_VALUE(-23.0, -3.0),
        SCALAPACK_PLARFB_VALUE(-24.0, -4.0)
    };

    plarfb_fill_desc(descv1, 1001);
    plarfb_fill_desc(desct1, 1101);
    plarfb_fill_desc(descc1, 1201);
    plarfb_fill_desc(descv2, 2001);
    plarfb_fill_desc(desct2, 2101);
    plarfb_fill_desc(descc2, 2201);

    SCALAPACK_PLARFB_FN(
        &side, &trans, &direct, &storev, &m, &n, &k,
        v, &iv1, &jv1, descv1, t, &it1, &jt1, desct1,
        c1, &ic1, &jc1, descc1, work1, &ldwork);
    SCALAPACK_PLARFB_FN(
        &side, &trans, &direct, &storev, &m, &n, &k,
        v, &iv2, &jv2, descv2, t, &it2, &jt2, desct2,
        c2, &ic2, &jc2, descc2, work2, &ldwork);

    plarfb_assert_array_eq(c1, c2, 6, SCALAPACK_PLARFB_LABEL " ignored metadata c");
    plarfb_assert_array_eq(work1, work2, 4, SCALAPACK_PLARFB_LABEL " ignored metadata work");
}

static void test_zero_k_preserves_matrix_and_work(void) {
    TEST_CASE(SCALAPACK_PLARFB_LABEL ": zero k preserves matrix and work");

    char side = 'R';
    char trans = 'N';
    char direct = 'F';
    char storev = 'C';
    int m = 2;
    int n = 3;
    int k = 0;
    int ldwork = 2;
    int iv = 51;
    int jv = 53;
    int it = 55;
    int jt = 57;
    int ic = 59;
    int jc = 61;
    int descv[9];
    int desct[9];
    int descc[9];
    SCALAPACK_PLARFB_VALUE_TYPE v[1] = {
        SCALAPACK_PLARFB_VALUE(1.0, 0.0)
    };
    SCALAPACK_PLARFB_VALUE_TYPE t[1] = {
        SCALAPACK_PLARFB_VALUE(2.0, 0.0)
    };
    SCALAPACK_PLARFB_VALUE_TYPE c[6] = {
        SCALAPACK_PLARFB_VALUE(1.0, 0.0),
        SCALAPACK_PLARFB_VALUE(2.0, 1.0),
        SCALAPACK_PLARFB_VALUE(3.0, -1.0),
        SCALAPACK_PLARFB_VALUE(4.0, 0.5),
        SCALAPACK_PLARFB_VALUE(5.0, -0.5),
        SCALAPACK_PLARFB_VALUE(6.0, 1.5)
    };
    SCALAPACK_PLARFB_VALUE_TYPE work[2] = {
        SCALAPACK_PLARFB_VALUE(7.0, 7.0),
        SCALAPACK_PLARFB_VALUE(8.0, 8.0)
    };
    const SCALAPACK_PLARFB_VALUE_TYPE expected_c[6] = {
        SCALAPACK_PLARFB_VALUE(1.0, 0.0),
        SCALAPACK_PLARFB_VALUE(2.0, 1.0),
        SCALAPACK_PLARFB_VALUE(3.0, -1.0),
        SCALAPACK_PLARFB_VALUE(4.0, 0.5),
        SCALAPACK_PLARFB_VALUE(5.0, -0.5),
        SCALAPACK_PLARFB_VALUE(6.0, 1.5)
    };
    const SCALAPACK_PLARFB_VALUE_TYPE expected_work[2] = {
        SCALAPACK_PLARFB_VALUE(7.0, 7.0),
        SCALAPACK_PLARFB_VALUE(8.0, 8.0)
    };

    plarfb_fill_desc(descv, 1301);
    plarfb_fill_desc(desct, 1401);
    plarfb_fill_desc(descc, 1501);

    SCALAPACK_PLARFB_FN(
        &side, &trans, &direct, &storev, &m, &n, &k,
        v, &iv, &jv, descv, t, &it, &jt, desct,
        c, &ic, &jc, descc, work, &ldwork);

    plarfb_assert_array_eq(c, expected_c, 6, SCALAPACK_PLARFB_LABEL " zero-k c");
    plarfb_assert_array_eq(work, expected_work, 2, SCALAPACK_PLARFB_LABEL " zero-k work");
}

int main(void) {
    test_left_column_storev_matches_direct_routine();
    test_right_column_storev_non_square_matches_direct_routine();
    test_left_row_storev_non_square_matches_direct_routine();
    test_metadata_is_ignored();
    test_zero_k_preserves_matrix_and_work();
    print_test_summary(SCALAPACK_PLARFB_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}