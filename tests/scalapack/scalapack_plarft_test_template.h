#ifndef SCALAPACK_PLARFT_FN
#error SCALAPACK_PLARFT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARFT_DIRECT_FN
#error SCALAPACK_PLARFT_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARFT_LABEL
#error SCALAPACK_PLARFT_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARFT_VALUE_TYPE
#error SCALAPACK_PLARFT_VALUE_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARFT_VALUE
#error SCALAPACK_PLARFT_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARFT_ASSERT_EQ
#error SCALAPACK_PLARFT_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void plarft_fill_desc(int desc[9], int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index * 15;
    }
}

static void plarft_assert_array_eq(const SCALAPACK_PLARFT_VALUE_TYPE *actual,
                                   const SCALAPACK_PLARFT_VALUE_TYPE *expected,
                                   int count,
                                   const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PLARFT_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_k_equals_one_matches_direct_routine(void) {
    TEST_SUITE(SCALAPACK_PLARFT_LABEL " basic");
    TEST_CASE(SCALAPACK_PLARFT_LABEL ": k equals one matches direct routine");

    char direct = 'F';
    char storev = 'C';
    int n = 3;
    int k = 1;
    int ldv = 3;
    int ldt = 1;
    int iv = 7;
    int jv = 9;
    int it = 11;
    int jt = 13;
    int descv[9];
    int desct[9];
    SCALAPACK_PLARFT_VALUE_TYPE v[3] = {
        SCALAPACK_PLARFT_VALUE(1.0, 0.0),
        SCALAPACK_PLARFT_VALUE(2.0, 0.0),
        SCALAPACK_PLARFT_VALUE(3.0, 0.0)
    };
    SCALAPACK_PLARFT_VALUE_TYPE tau[1] = {
        SCALAPACK_PLARFT_VALUE(1.25, 0.5)
    };
    SCALAPACK_PLARFT_VALUE_TYPE direct_t[1] = {
        SCALAPACK_PLARFT_VALUE(0.0, 0.0)
    };
    SCALAPACK_PLARFT_VALUE_TYPE wrapper_t[1] = {
        SCALAPACK_PLARFT_VALUE(0.0, 0.0)
    };

    plarft_fill_desc(descv, 101);
    plarft_fill_desc(desct, 201);

    SCALAPACK_PLARFT_DIRECT_FN(&direct, &storev, &n, &k, v, &ldv, tau, direct_t, &ldt);
    SCALAPACK_PLARFT_FN(&direct, &storev, &n, &k, v, &iv, &jv, descv, tau, wrapper_t, &it, &jt, desct);

    plarft_assert_array_eq(wrapper_t, direct_t, 1, SCALAPACK_PLARFT_LABEL " k1 t");
}

static void test_zero_tau_matches_direct_routine(void) {
    TEST_CASE(SCALAPACK_PLARFT_LABEL ": zero tau matches direct routine");

    char direct = 'F';
    char storev = 'C';
    int n = 3;
    int k = 1;
    int ldv = 3;
    int ldt = 1;
    int iv = 17;
    int jv = 19;
    int it = 21;
    int jt = 23;
    int descv[9];
    int desct[9];
    SCALAPACK_PLARFT_VALUE_TYPE v[3] = {
        SCALAPACK_PLARFT_VALUE(1.0, 0.0),
        SCALAPACK_PLARFT_VALUE(2.0, 0.0),
        SCALAPACK_PLARFT_VALUE(3.0, 0.0)
    };
    SCALAPACK_PLARFT_VALUE_TYPE tau[1] = {
        SCALAPACK_PLARFT_VALUE(0.0, 0.0)
    };
    SCALAPACK_PLARFT_VALUE_TYPE direct_t[1] = {
        SCALAPACK_PLARFT_VALUE(9.0, 4.0)
    };
    SCALAPACK_PLARFT_VALUE_TYPE wrapper_t[1] = {
        SCALAPACK_PLARFT_VALUE(9.0, 4.0)
    };

    plarft_fill_desc(descv, 301);
    plarft_fill_desc(desct, 401);

    SCALAPACK_PLARFT_DIRECT_FN(&direct, &storev, &n, &k, v, &ldv, tau, direct_t, &ldt);
    SCALAPACK_PLARFT_FN(&direct, &storev, &n, &k, v, &iv, &jv, descv, tau, wrapper_t, &it, &jt, desct);

    plarft_assert_array_eq(wrapper_t, direct_t, 1, SCALAPACK_PLARFT_LABEL " zero-tau t");
}

static void test_column_storev_matches_direct_routine(void) {
    TEST_CASE(SCALAPACK_PLARFT_LABEL ": column-storev path matches direct routine");

    char direct = 'F';
    char storev = 'C';
    int n = 3;
    int k = 2;
    int ldv = 3;
    int ldt = 2;
    int iv = 31;
    int jv = 33;
    int it = 35;
    int jt = 37;
    int descv[9];
    int desct[9];
    SCALAPACK_PLARFT_VALUE_TYPE v[6] = {
        SCALAPACK_PLARFT_VALUE(1.0, 0.0),
        SCALAPACK_PLARFT_VALUE(0.0, 0.0),
        SCALAPACK_PLARFT_VALUE(0.0, 0.0),
        SCALAPACK_PLARFT_VALUE(0.0, 0.0),
        SCALAPACK_PLARFT_VALUE(1.0, 0.0),
        SCALAPACK_PLARFT_VALUE(0.0, 0.0)
    };
    SCALAPACK_PLARFT_VALUE_TYPE tau[2] = {
        SCALAPACK_PLARFT_VALUE(2.0, 1.0),
        SCALAPACK_PLARFT_VALUE(3.0, -0.5)
    };
    SCALAPACK_PLARFT_VALUE_TYPE direct_t[4] = {
        SCALAPACK_PLARFT_VALUE(-1.0, 0.0),
        SCALAPACK_PLARFT_VALUE(-1.0, 0.0),
        SCALAPACK_PLARFT_VALUE(-1.0, 0.0),
        SCALAPACK_PLARFT_VALUE(-1.0, 0.0)
    };
    SCALAPACK_PLARFT_VALUE_TYPE wrapper_t[4] = {
        SCALAPACK_PLARFT_VALUE(-1.0, 0.0),
        SCALAPACK_PLARFT_VALUE(-1.0, 0.0),
        SCALAPACK_PLARFT_VALUE(-1.0, 0.0),
        SCALAPACK_PLARFT_VALUE(-1.0, 0.0)
    };

    plarft_fill_desc(descv, 501);
    plarft_fill_desc(desct, 601);

    SCALAPACK_PLARFT_DIRECT_FN(&direct, &storev, &n, &k, v, &ldv, tau, direct_t, &ldt);
    SCALAPACK_PLARFT_FN(&direct, &storev, &n, &k, v, &iv, &jv, descv, tau, wrapper_t, &it, &jt, desct);

    plarft_assert_array_eq(wrapper_t, direct_t, 4, SCALAPACK_PLARFT_LABEL " column-storev t");
}

static void test_row_storev_non_square_matches_direct_routine(void) {
    TEST_CASE(SCALAPACK_PLARFT_LABEL
              ": row-storev non-square path matches direct routine");

    char direct = 'B';
    char storev = 'R';
    int n = 4;
    int k = 2;
    int ldv = 2;
    int ldt = 2;
    int iv = 41;
    int jv = 43;
    int it = 45;
    int jt = 47;
    int descv[9];
    int desct[9];
    SCALAPACK_PLARFT_VALUE_TYPE v[16] = {
        SCALAPACK_PLARFT_VALUE(1.0, 0.0),
        SCALAPACK_PLARFT_VALUE(0.0, 0.0),
        SCALAPACK_PLARFT_VALUE(0.5, 0.25),
        SCALAPACK_PLARFT_VALUE(1.0, 0.0),
        SCALAPACK_PLARFT_VALUE(-0.75, 0.5),
        SCALAPACK_PLARFT_VALUE(0.25, -0.5),
        SCALAPACK_PLARFT_VALUE(0.125, 0.75),
        SCALAPACK_PLARFT_VALUE(-0.625, 0.125),
        SCALAPACK_PLARFT_VALUE(8.0, 8.0),
        SCALAPACK_PLARFT_VALUE(-9.0, 9.0),
        SCALAPACK_PLARFT_VALUE(10.0, -10.0),
        SCALAPACK_PLARFT_VALUE(-11.0, 11.0),
        SCALAPACK_PLARFT_VALUE(12.0, -12.0),
        SCALAPACK_PLARFT_VALUE(-13.0, 13.0),
        SCALAPACK_PLARFT_VALUE(14.0, -14.0),
        SCALAPACK_PLARFT_VALUE(-15.0, 15.0)
    };
    SCALAPACK_PLARFT_VALUE_TYPE tau[2] = {
        SCALAPACK_PLARFT_VALUE(0.75, 0.25),
        SCALAPACK_PLARFT_VALUE(-0.5, 0.5)
    };
    SCALAPACK_PLARFT_VALUE_TYPE direct_t[4] = {
        SCALAPACK_PLARFT_VALUE(-1.0, -1.0),
        SCALAPACK_PLARFT_VALUE(-1.0, -1.0),
        SCALAPACK_PLARFT_VALUE(-1.0, -1.0),
        SCALAPACK_PLARFT_VALUE(-1.0, -1.0)
    };
    SCALAPACK_PLARFT_VALUE_TYPE wrapper_t[4] = {
        SCALAPACK_PLARFT_VALUE(-1.0, -1.0),
        SCALAPACK_PLARFT_VALUE(-1.0, -1.0),
        SCALAPACK_PLARFT_VALUE(-1.0, -1.0),
        SCALAPACK_PLARFT_VALUE(-1.0, -1.0)
    };

    plarft_fill_desc(descv, 701);
    plarft_fill_desc(desct, 801);

    SCALAPACK_PLARFT_DIRECT_FN(&direct, &storev, &n, &k, v, &ldv, tau, direct_t, &ldt);
    SCALAPACK_PLARFT_FN(&direct, &storev, &n, &k, v, &iv, &jv, descv, tau, wrapper_t, &it, &jt, desct);

    plarft_assert_array_eq(wrapper_t, direct_t, 4, SCALAPACK_PLARFT_LABEL " row-storev t");
}

static void test_metadata_is_ignored(void) {
    TEST_CASE(SCALAPACK_PLARFT_LABEL
              ": descriptor and offset changes do not alter results");

    char direct = 'F';
    char storev = 'C';
    int n = 3;
    int k = 2;
    int iv1 = 1;
    int jv1 = 1;
    int it1 = 1;
    int jt1 = 1;
    int iv2 = 51;
    int jv2 = 53;
    int it2 = 55;
    int jt2 = 57;
    int descv1[9];
    int desct1[9];
    int descv2[9];
    int desct2[9];
    SCALAPACK_PLARFT_VALUE_TYPE v[6] = {
        SCALAPACK_PLARFT_VALUE(1.0, 0.0),
        SCALAPACK_PLARFT_VALUE(0.0, 0.0),
        SCALAPACK_PLARFT_VALUE(0.0, 0.0),
        SCALAPACK_PLARFT_VALUE(0.0, 0.0),
        SCALAPACK_PLARFT_VALUE(1.0, 0.0),
        SCALAPACK_PLARFT_VALUE(0.0, 0.0)
    };
    SCALAPACK_PLARFT_VALUE_TYPE tau[2] = {
        SCALAPACK_PLARFT_VALUE(2.0, 1.0),
        SCALAPACK_PLARFT_VALUE(3.0, -0.5)
    };
    SCALAPACK_PLARFT_VALUE_TYPE t1[4] = {
        SCALAPACK_PLARFT_VALUE(-1.0, 0.0),
        SCALAPACK_PLARFT_VALUE(-1.0, 0.0),
        SCALAPACK_PLARFT_VALUE(-1.0, 0.0),
        SCALAPACK_PLARFT_VALUE(-1.0, 0.0)
    };
    SCALAPACK_PLARFT_VALUE_TYPE t2[4] = {
        SCALAPACK_PLARFT_VALUE(-1.0, 0.0),
        SCALAPACK_PLARFT_VALUE(-1.0, 0.0),
        SCALAPACK_PLARFT_VALUE(-1.0, 0.0),
        SCALAPACK_PLARFT_VALUE(-1.0, 0.0)
    };

    plarft_fill_desc(descv1, 901);
    plarft_fill_desc(desct1, 1001);
    plarft_fill_desc(descv2, 1901);
    plarft_fill_desc(desct2, 2001);

    SCALAPACK_PLARFT_FN(&direct, &storev, &n, &k, v, &iv1, &jv1, descv1, tau, t1, &it1, &jt1, desct1);
    SCALAPACK_PLARFT_FN(&direct, &storev, &n, &k, v, &iv2, &jv2, descv2, tau, t2, &it2, &jt2, desct2);

    plarft_assert_array_eq(t1, t2, 4, SCALAPACK_PLARFT_LABEL " ignored metadata t");
}

int main(void) {
    test_k_equals_one_matches_direct_routine();
    test_zero_tau_matches_direct_routine();
    test_column_storev_matches_direct_routine();
    test_row_storev_non_square_matches_direct_routine();
    test_metadata_is_ignored();
    print_test_summary(SCALAPACK_PLARFT_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}