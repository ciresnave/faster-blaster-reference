#ifndef SCALAPACK_PSYTRD_COMPLEX_FN
#error SCALAPACK_PSYTRD_COMPLEX_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYTRD_COMPLEX_DIRECT_FN
#error SCALAPACK_PSYTRD_COMPLEX_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYTRD_COMPLEX_LABEL
#error SCALAPACK_PSYTRD_COMPLEX_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYTRD_COMPLEX_TYPE
#error SCALAPACK_PSYTRD_COMPLEX_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYTRD_COMPLEX_REAL_TYPE
#error SCALAPACK_PSYTRD_COMPLEX_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYTRD_COMPLEX_VALUE
#error SCALAPACK_PSYTRD_COMPLEX_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYTRD_COMPLEX_ASSERT_EQ
#error SCALAPACK_PSYTRD_COMPLEX_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYTRD_COMPLEX_ASSERT_REAL_EQ
#error SCALAPACK_PSYTRD_COMPLEX_ASSERT_REAL_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void psytrd_complex_fill_desc(int *desc, int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index;
    }
}

static void psytrd_complex_assert_array_eq(const SCALAPACK_PSYTRD_COMPLEX_TYPE *actual,
                                           const SCALAPACK_PSYTRD_COMPLEX_TYPE *expected,
                                           int count,
                                           const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PSYTRD_COMPLEX_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void psytrd_complex_assert_real_array_eq(const SCALAPACK_PSYTRD_COMPLEX_REAL_TYPE *actual,
                                                const SCALAPACK_PSYTRD_COMPLEX_REAL_TYPE *expected,
                                                int count,
                                                const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PSYTRD_COMPLEX_ASSERT_REAL_EQ(actual[index], expected[index], label);
    }
}

static void test_invalid_n_sets_info_minus_two(void) {
    TEST_SUITE(SCALAPACK_PSYTRD_COMPLEX_LABEL " basic");
    TEST_CASE(SCALAPACK_PSYTRD_COMPLEX_LABEL ": negative n is rejected");

    {
        char uplo = 'U';
        int n = -1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = 123;
        SCALAPACK_PSYTRD_COMPLEX_TYPE a[1] = {SCALAPACK_PSYTRD_COMPLEX_VALUE(0.0, 0.0)};
        SCALAPACK_PSYTRD_COMPLEX_REAL_TYPE d[1] = {0.0};
        SCALAPACK_PSYTRD_COMPLEX_REAL_TYPE e[1] = {0.0};
        SCALAPACK_PSYTRD_COMPLEX_TYPE tau[1] = {SCALAPACK_PSYTRD_COMPLEX_VALUE(0.0, 0.0)};
        SCALAPACK_PSYTRD_COMPLEX_TYPE work[1] = {SCALAPACK_PSYTRD_COMPLEX_VALUE(0.0, 0.0)};

        SCALAPACK_PSYTRD_COMPLEX_FN(&uplo, &n, a, &ia, &ja, desca, d, e, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, -2, SCALAPACK_PSYTRD_COMPLEX_LABEL " invalid n info");
    }
}

static void test_workspace_query_matches_direct(void) {
    TEST_CASE(SCALAPACK_PSYTRD_COMPLEX_LABEL ": workspace query matches direct call");

    {
        char uplo = 'L';
        int n = 3;
        int lda = 3;
        int ia = 47;
        int ja = 53;
        int desca[9];
        int lwork = -1;
        int info_direct = 123;
        int info_wrapper = 123;
        SCALAPACK_PSYTRD_COMPLEX_TYPE direct_a[9] = {0};
        SCALAPACK_PSYTRD_COMPLEX_TYPE wrapper_a[9] = {0};
        SCALAPACK_PSYTRD_COMPLEX_REAL_TYPE direct_d[3] = {0.0, 0.0, 0.0};
        SCALAPACK_PSYTRD_COMPLEX_REAL_TYPE wrapper_d[3] = {0.0, 0.0, 0.0};
        SCALAPACK_PSYTRD_COMPLEX_REAL_TYPE direct_e[2] = {0.0, 0.0};
        SCALAPACK_PSYTRD_COMPLEX_REAL_TYPE wrapper_e[2] = {0.0, 0.0};
        SCALAPACK_PSYTRD_COMPLEX_TYPE direct_tau[2] = {0, 0};
        SCALAPACK_PSYTRD_COMPLEX_TYPE wrapper_tau[2] = {0, 0};
        SCALAPACK_PSYTRD_COMPLEX_TYPE direct_work[1] = {0};
        SCALAPACK_PSYTRD_COMPLEX_TYPE wrapper_work[1] = {0};

        psytrd_complex_fill_desc(desca, 500);

        SCALAPACK_PSYTRD_COMPLEX_DIRECT_FN(&uplo, &n, direct_a, &lda, direct_d, direct_e, direct_tau, direct_work,
                                           &lwork, &info_direct);
        SCALAPACK_PSYTRD_COMPLEX_FN(&uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_d, wrapper_e, wrapper_tau,
                                    wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PSYTRD_COMPLEX_LABEL " workspace info");
        psytrd_complex_assert_array_eq(wrapper_a, direct_a, 9, SCALAPACK_PSYTRD_COMPLEX_LABEL " workspace a");
        psytrd_complex_assert_real_array_eq(wrapper_d, direct_d, 3, SCALAPACK_PSYTRD_COMPLEX_LABEL " workspace d");
        psytrd_complex_assert_real_array_eq(wrapper_e, direct_e, 2, SCALAPACK_PSYTRD_COMPLEX_LABEL " workspace e");
        psytrd_complex_assert_array_eq(wrapper_tau, direct_tau, 2, SCALAPACK_PSYTRD_COMPLEX_LABEL " workspace tau");
        psytrd_complex_assert_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PSYTRD_COMPLEX_LABEL " workspace work");
    }
}

static void test_zero_n_quick_return_matches_direct(void) {
    TEST_CASE(SCALAPACK_PSYTRD_COMPLEX_LABEL ": n=0 quick return matches direct call");

    {
        char uplo = 'U';
        int n = 0;
        int lda = 1;
        int ia = 59;
        int ja = 61;
        int desca[9];
        int lwork = 1;
        int info_direct = 123;
        int info_wrapper = 123;
        SCALAPACK_PSYTRD_COMPLEX_TYPE direct_a[1] = {SCALAPACK_PSYTRD_COMPLEX_VALUE(1.0, 0.0)};
        SCALAPACK_PSYTRD_COMPLEX_TYPE wrapper_a[1] = {SCALAPACK_PSYTRD_COMPLEX_VALUE(1.0, 0.0)};
        SCALAPACK_PSYTRD_COMPLEX_REAL_TYPE direct_d[1] = {-1.0};
        SCALAPACK_PSYTRD_COMPLEX_REAL_TYPE wrapper_d[1] = {-1.0};
        SCALAPACK_PSYTRD_COMPLEX_REAL_TYPE direct_e[1] = {-2.0};
        SCALAPACK_PSYTRD_COMPLEX_REAL_TYPE wrapper_e[1] = {-2.0};
        SCALAPACK_PSYTRD_COMPLEX_TYPE direct_tau[1] = {SCALAPACK_PSYTRD_COMPLEX_VALUE(-3.0, 0.0)};
        SCALAPACK_PSYTRD_COMPLEX_TYPE wrapper_tau[1] = {SCALAPACK_PSYTRD_COMPLEX_VALUE(-3.0, 0.0)};
        SCALAPACK_PSYTRD_COMPLEX_TYPE direct_work[1] = {SCALAPACK_PSYTRD_COMPLEX_VALUE(-4.0, 0.0)};
        SCALAPACK_PSYTRD_COMPLEX_TYPE wrapper_work[1] = {SCALAPACK_PSYTRD_COMPLEX_VALUE(-4.0, 0.0)};

        psytrd_complex_fill_desc(desca, 600);

        SCALAPACK_PSYTRD_COMPLEX_DIRECT_FN(&uplo, &n, direct_a, &lda, direct_d, direct_e, direct_tau, direct_work,
                                           &lwork, &info_direct);
        SCALAPACK_PSYTRD_COMPLEX_FN(&uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_d, wrapper_e, wrapper_tau,
                                    wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PSYTRD_COMPLEX_LABEL " n-zero info");
        psytrd_complex_assert_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PSYTRD_COMPLEX_LABEL " n-zero a");
        psytrd_complex_assert_real_array_eq(wrapper_d, direct_d, 1, SCALAPACK_PSYTRD_COMPLEX_LABEL " n-zero d");
        psytrd_complex_assert_real_array_eq(wrapper_e, direct_e, 1, SCALAPACK_PSYTRD_COMPLEX_LABEL " n-zero e");
        psytrd_complex_assert_array_eq(wrapper_tau, direct_tau, 1, SCALAPACK_PSYTRD_COMPLEX_LABEL " n-zero tau");
        psytrd_complex_assert_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PSYTRD_COMPLEX_LABEL " n-zero work");
    }
}

static void test_upper_2x2_matches_direct(void) {
    TEST_CASE(SCALAPACK_PSYTRD_COMPLEX_LABEL ": upper 2x2 reduction matches direct call");

    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int ia = 67;
        int ja = 71;
        int desca[9];
        int lwork = 2;
        int info_direct = 123;
        int info_wrapper = 123;
        SCALAPACK_PSYTRD_COMPLEX_TYPE direct_a[4] = {
            SCALAPACK_PSYTRD_COMPLEX_VALUE(4.0, 0.0), SCALAPACK_PSYTRD_COMPLEX_VALUE(0.0, 0.0),
            SCALAPACK_PSYTRD_COMPLEX_VALUE(1.5, 0.25), SCALAPACK_PSYTRD_COMPLEX_VALUE(3.0, 0.0)
        };
        SCALAPACK_PSYTRD_COMPLEX_TYPE wrapper_a[4];
        SCALAPACK_PSYTRD_COMPLEX_REAL_TYPE direct_d[2] = {0.0, 0.0};
        SCALAPACK_PSYTRD_COMPLEX_REAL_TYPE wrapper_d[2] = {0.0, 0.0};
        SCALAPACK_PSYTRD_COMPLEX_REAL_TYPE direct_e[1] = {0.0};
        SCALAPACK_PSYTRD_COMPLEX_REAL_TYPE wrapper_e[1] = {0.0};
        SCALAPACK_PSYTRD_COMPLEX_TYPE direct_tau[1] = {SCALAPACK_PSYTRD_COMPLEX_VALUE(9.0, 0.0)};
        SCALAPACK_PSYTRD_COMPLEX_TYPE wrapper_tau[1] = {SCALAPACK_PSYTRD_COMPLEX_VALUE(9.0, 0.0)};
        SCALAPACK_PSYTRD_COMPLEX_TYPE direct_work[2] = {SCALAPACK_PSYTRD_COMPLEX_VALUE(0.0, 0.0), SCALAPACK_PSYTRD_COMPLEX_VALUE(0.0, 0.0)};
        SCALAPACK_PSYTRD_COMPLEX_TYPE wrapper_work[2] = {SCALAPACK_PSYTRD_COMPLEX_VALUE(0.0, 0.0), SCALAPACK_PSYTRD_COMPLEX_VALUE(0.0, 0.0)};

        psytrd_complex_fill_desc(desca, 700);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        SCALAPACK_PSYTRD_COMPLEX_DIRECT_FN(&uplo, &n, direct_a, &lda, direct_d, direct_e, direct_tau, direct_work,
                                           &lwork, &info_direct);
        SCALAPACK_PSYTRD_COMPLEX_FN(&uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_d, wrapper_e, wrapper_tau,
                                    wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PSYTRD_COMPLEX_LABEL " upper info");
        psytrd_complex_assert_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PSYTRD_COMPLEX_LABEL " upper a");
        psytrd_complex_assert_real_array_eq(wrapper_d, direct_d, 2, SCALAPACK_PSYTRD_COMPLEX_LABEL " upper d");
        psytrd_complex_assert_real_array_eq(wrapper_e, direct_e, 1, SCALAPACK_PSYTRD_COMPLEX_LABEL " upper e");
        psytrd_complex_assert_array_eq(wrapper_tau, direct_tau, 1, SCALAPACK_PSYTRD_COMPLEX_LABEL " upper tau");
    }
}

static void test_lower_2x2_matches_direct(void) {
    TEST_CASE(SCALAPACK_PSYTRD_COMPLEX_LABEL ": lower 2x2 reduction matches direct call");

    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int ia = 73;
        int ja = 79;
        int desca[9];
        int lwork = 2;
        int info_direct = 123;
        int info_wrapper = 123;
        SCALAPACK_PSYTRD_COMPLEX_TYPE direct_a[4] = {
            SCALAPACK_PSYTRD_COMPLEX_VALUE(4.0, 0.0), SCALAPACK_PSYTRD_COMPLEX_VALUE(1.5, 0.25),
            SCALAPACK_PSYTRD_COMPLEX_VALUE(0.0, 0.0), SCALAPACK_PSYTRD_COMPLEX_VALUE(3.0, 0.0)
        };
        SCALAPACK_PSYTRD_COMPLEX_TYPE wrapper_a[4];
        SCALAPACK_PSYTRD_COMPLEX_REAL_TYPE direct_d[2] = {0.0, 0.0};
        SCALAPACK_PSYTRD_COMPLEX_REAL_TYPE wrapper_d[2] = {0.0, 0.0};
        SCALAPACK_PSYTRD_COMPLEX_REAL_TYPE direct_e[1] = {0.0};
        SCALAPACK_PSYTRD_COMPLEX_REAL_TYPE wrapper_e[1] = {0.0};
        SCALAPACK_PSYTRD_COMPLEX_TYPE direct_tau[1] = {SCALAPACK_PSYTRD_COMPLEX_VALUE(9.0, 0.0)};
        SCALAPACK_PSYTRD_COMPLEX_TYPE wrapper_tau[1] = {SCALAPACK_PSYTRD_COMPLEX_VALUE(9.0, 0.0)};
        SCALAPACK_PSYTRD_COMPLEX_TYPE direct_work[2] = {SCALAPACK_PSYTRD_COMPLEX_VALUE(0.0, 0.0), SCALAPACK_PSYTRD_COMPLEX_VALUE(0.0, 0.0)};
        SCALAPACK_PSYTRD_COMPLEX_TYPE wrapper_work[2] = {SCALAPACK_PSYTRD_COMPLEX_VALUE(0.0, 0.0), SCALAPACK_PSYTRD_COMPLEX_VALUE(0.0, 0.0)};

        psytrd_complex_fill_desc(desca, 800);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        SCALAPACK_PSYTRD_COMPLEX_DIRECT_FN(&uplo, &n, direct_a, &lda, direct_d, direct_e, direct_tau, direct_work,
                                           &lwork, &info_direct);
        SCALAPACK_PSYTRD_COMPLEX_FN(&uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_d, wrapper_e, wrapper_tau,
                                    wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PSYTRD_COMPLEX_LABEL " lower info");
        psytrd_complex_assert_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PSYTRD_COMPLEX_LABEL " lower a");
        psytrd_complex_assert_real_array_eq(wrapper_d, direct_d, 2, SCALAPACK_PSYTRD_COMPLEX_LABEL " lower d");
        psytrd_complex_assert_real_array_eq(wrapper_e, direct_e, 1, SCALAPACK_PSYTRD_COMPLEX_LABEL " lower e");
        psytrd_complex_assert_array_eq(wrapper_tau, direct_tau, 1, SCALAPACK_PSYTRD_COMPLEX_LABEL " lower tau");
    }
}

int main(void) {
    srand(42);
    reset_test_stats();
    test_invalid_n_sets_info_minus_two();
    test_workspace_query_matches_direct();
    test_zero_n_quick_return_matches_direct();
    test_upper_2x2_matches_direct();
    test_lower_2x2_matches_direct();
    print_test_summary(SCALAPACK_PSYTRD_COMPLEX_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}