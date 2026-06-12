#ifndef SCALAPACK_PHETRD_FN
#error SCALAPACK_PHETRD_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PHETRD_DIRECT_FN
#error SCALAPACK_PHETRD_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PHETRD_LABEL
#error SCALAPACK_PHETRD_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PHETRD_TYPE
#error SCALAPACK_PHETRD_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHETRD_REAL_TYPE
#error SCALAPACK_PHETRD_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHETRD_VALUE
#error SCALAPACK_PHETRD_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHETRD_ASSERT_COMPLEX_EQ
#error SCALAPACK_PHETRD_ASSERT_COMPLEX_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PHETRD_ASSERT_REAL_EQ
#error SCALAPACK_PHETRD_ASSERT_REAL_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void phetrd_fill_desc(int *desc, int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index;
    }
}

static void phetrd_assert_complex_array_eq(const SCALAPACK_PHETRD_TYPE *actual,
                                           const SCALAPACK_PHETRD_TYPE *expected,
                                           int count,
                                           const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PHETRD_ASSERT_COMPLEX_EQ(actual[index], expected[index], label);
    }
}

static void phetrd_assert_real_array_eq(const SCALAPACK_PHETRD_REAL_TYPE *actual,
                                        const SCALAPACK_PHETRD_REAL_TYPE *expected,
                                        int count,
                                        const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PHETRD_ASSERT_REAL_EQ(actual[index], expected[index], label);
    }
}

static void test_lower_path_matches_direct_and_ignore_offsets(void) {
    TEST_SUITE(SCALAPACK_PHETRD_LABEL " basic");
    TEST_CASE(SCALAPACK_PHETRD_LABEL ": lower-storage path matches direct call while offsets and descriptors are ignored");

    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int lwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 5;
        int ja = 10;
        int desca[9];
        SCALAPACK_PHETRD_TYPE direct_a[4] = {
            SCALAPACK_PHETRD_VALUE(4.0, 0.0),
            SCALAPACK_PHETRD_VALUE(1.0, 1.0),
            SCALAPACK_PHETRD_VALUE(1.0, -1.0),
            SCALAPACK_PHETRD_VALUE(2.0, 0.0),
        };
        SCALAPACK_PHETRD_TYPE wrapper_a[4];
        SCALAPACK_PHETRD_REAL_TYPE direct_d[2] = {0, 0};
        SCALAPACK_PHETRD_REAL_TYPE wrapper_d[2] = {0, 0};
        SCALAPACK_PHETRD_REAL_TYPE direct_e[1] = {0};
        SCALAPACK_PHETRD_REAL_TYPE wrapper_e[1] = {0};
        SCALAPACK_PHETRD_TYPE direct_tau[1] = {SCALAPACK_PHETRD_VALUE(0.0, 0.0)};
        SCALAPACK_PHETRD_TYPE wrapper_tau[1] = {SCALAPACK_PHETRD_VALUE(0.0, 0.0)};
        SCALAPACK_PHETRD_TYPE direct_work[8] = {
            SCALAPACK_PHETRD_VALUE(0.0, 0.0), SCALAPACK_PHETRD_VALUE(0.0, 0.0),
            SCALAPACK_PHETRD_VALUE(0.0, 0.0), SCALAPACK_PHETRD_VALUE(0.0, 0.0),
            SCALAPACK_PHETRD_VALUE(0.0, 0.0), SCALAPACK_PHETRD_VALUE(0.0, 0.0),
            SCALAPACK_PHETRD_VALUE(0.0, 0.0), SCALAPACK_PHETRD_VALUE(0.0, 0.0),
        };
        SCALAPACK_PHETRD_TYPE wrapper_work[8] = {
            SCALAPACK_PHETRD_VALUE(0.0, 0.0), SCALAPACK_PHETRD_VALUE(0.0, 0.0),
            SCALAPACK_PHETRD_VALUE(0.0, 0.0), SCALAPACK_PHETRD_VALUE(0.0, 0.0),
            SCALAPACK_PHETRD_VALUE(0.0, 0.0), SCALAPACK_PHETRD_VALUE(0.0, 0.0),
            SCALAPACK_PHETRD_VALUE(0.0, 0.0), SCALAPACK_PHETRD_VALUE(0.0, 0.0),
        };

        phetrd_fill_desc(desca, 100);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        SCALAPACK_PHETRD_DIRECT_FN(&uplo, &n, direct_a, &lda, direct_d, direct_e, direct_tau, direct_work, &lwork,
                                   &info_direct);
        SCALAPACK_PHETRD_FN(&uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_d, wrapper_e, wrapper_tau, wrapper_work,
                            &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHETRD_LABEL " lower info");
        phetrd_assert_complex_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PHETRD_LABEL " lower a");
        phetrd_assert_real_array_eq(wrapper_d, direct_d, 2, SCALAPACK_PHETRD_LABEL " lower d");
        phetrd_assert_real_array_eq(wrapper_e, direct_e, 1, SCALAPACK_PHETRD_LABEL " lower e");
        phetrd_assert_complex_array_eq(wrapper_tau, direct_tau, 1, SCALAPACK_PHETRD_LABEL " lower tau");
    }
}

static void test_upper_path_matches_direct(void) {
    TEST_CASE(SCALAPACK_PHETRD_LABEL ": upper-storage path matches direct call");

    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int lwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 15;
        int ja = 20;
        int desca[9];
        SCALAPACK_PHETRD_TYPE direct_a[4] = {
            SCALAPACK_PHETRD_VALUE(3.0, 0.0),
            SCALAPACK_PHETRD_VALUE(2.0, -1.0),
            SCALAPACK_PHETRD_VALUE(2.0, 1.0),
            SCALAPACK_PHETRD_VALUE(5.0, 0.0),
        };
        SCALAPACK_PHETRD_TYPE wrapper_a[4];
        SCALAPACK_PHETRD_REAL_TYPE direct_d[2] = {0, 0};
        SCALAPACK_PHETRD_REAL_TYPE wrapper_d[2] = {0, 0};
        SCALAPACK_PHETRD_REAL_TYPE direct_e[1] = {0};
        SCALAPACK_PHETRD_REAL_TYPE wrapper_e[1] = {0};
        SCALAPACK_PHETRD_TYPE direct_tau[1] = {SCALAPACK_PHETRD_VALUE(0.0, 0.0)};
        SCALAPACK_PHETRD_TYPE wrapper_tau[1] = {SCALAPACK_PHETRD_VALUE(0.0, 0.0)};
        SCALAPACK_PHETRD_TYPE direct_work[8] = {
            SCALAPACK_PHETRD_VALUE(0.0, 0.0), SCALAPACK_PHETRD_VALUE(0.0, 0.0),
            SCALAPACK_PHETRD_VALUE(0.0, 0.0), SCALAPACK_PHETRD_VALUE(0.0, 0.0),
            SCALAPACK_PHETRD_VALUE(0.0, 0.0), SCALAPACK_PHETRD_VALUE(0.0, 0.0),
            SCALAPACK_PHETRD_VALUE(0.0, 0.0), SCALAPACK_PHETRD_VALUE(0.0, 0.0),
        };
        SCALAPACK_PHETRD_TYPE wrapper_work[8] = {
            SCALAPACK_PHETRD_VALUE(0.0, 0.0), SCALAPACK_PHETRD_VALUE(0.0, 0.0),
            SCALAPACK_PHETRD_VALUE(0.0, 0.0), SCALAPACK_PHETRD_VALUE(0.0, 0.0),
            SCALAPACK_PHETRD_VALUE(0.0, 0.0), SCALAPACK_PHETRD_VALUE(0.0, 0.0),
            SCALAPACK_PHETRD_VALUE(0.0, 0.0), SCALAPACK_PHETRD_VALUE(0.0, 0.0),
        };

        phetrd_fill_desc(desca, 200);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        SCALAPACK_PHETRD_DIRECT_FN(&uplo, &n, direct_a, &lda, direct_d, direct_e, direct_tau, direct_work, &lwork,
                                   &info_direct);
        SCALAPACK_PHETRD_FN(&uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_d, wrapper_e, wrapper_tau, wrapper_work,
                            &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHETRD_LABEL " upper info");
        phetrd_assert_complex_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PHETRD_LABEL " upper a");
        phetrd_assert_real_array_eq(wrapper_d, direct_d, 2, SCALAPACK_PHETRD_LABEL " upper d");
        phetrd_assert_real_array_eq(wrapper_e, direct_e, 1, SCALAPACK_PHETRD_LABEL " upper e");
        phetrd_assert_complex_array_eq(wrapper_tau, direct_tau, 1, SCALAPACK_PHETRD_LABEL " upper tau");
    }
}

static void test_workspace_query_matches_direct(void) {
    TEST_CASE(SCALAPACK_PHETRD_LABEL ": workspace query matches direct call");

    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int lwork = -1;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 25;
        int ja = 30;
        int desca[9];
        SCALAPACK_PHETRD_TYPE direct_a[4] = {
            SCALAPACK_PHETRD_VALUE(4.0, 0.0),
            SCALAPACK_PHETRD_VALUE(1.0, 1.0),
            SCALAPACK_PHETRD_VALUE(1.0, -1.0),
            SCALAPACK_PHETRD_VALUE(2.0, 0.0),
        };
        SCALAPACK_PHETRD_TYPE wrapper_a[4];
        SCALAPACK_PHETRD_REAL_TYPE direct_d[2] = {7.0, 8.0};
        SCALAPACK_PHETRD_REAL_TYPE wrapper_d[2] = {7.0, 8.0};
        SCALAPACK_PHETRD_REAL_TYPE direct_e[1] = {9.0};
        SCALAPACK_PHETRD_REAL_TYPE wrapper_e[1] = {9.0};
        SCALAPACK_PHETRD_TYPE direct_tau[1] = {SCALAPACK_PHETRD_VALUE(3.0, 4.0)};
        SCALAPACK_PHETRD_TYPE wrapper_tau[1] = {SCALAPACK_PHETRD_VALUE(3.0, 4.0)};
        SCALAPACK_PHETRD_TYPE direct_work[1] = {SCALAPACK_PHETRD_VALUE(0.0, 0.0)};
        SCALAPACK_PHETRD_TYPE wrapper_work[1] = {SCALAPACK_PHETRD_VALUE(0.0, 0.0)};

        phetrd_fill_desc(desca, 300);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        SCALAPACK_PHETRD_DIRECT_FN(&uplo, &n, direct_a, &lda, direct_d, direct_e, direct_tau, direct_work, &lwork,
                                   &info_direct);
        SCALAPACK_PHETRD_FN(&uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_d, wrapper_e, wrapper_tau, wrapper_work,
                            &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHETRD_LABEL " workspace info");
        phetrd_assert_complex_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PHETRD_LABEL " workspace a");
        phetrd_assert_real_array_eq(wrapper_d, direct_d, 2, SCALAPACK_PHETRD_LABEL " workspace d");
        phetrd_assert_real_array_eq(wrapper_e, direct_e, 1, SCALAPACK_PHETRD_LABEL " workspace e");
        phetrd_assert_complex_array_eq(wrapper_tau, direct_tau, 1, SCALAPACK_PHETRD_LABEL " workspace tau");
        phetrd_assert_complex_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PHETRD_LABEL " workspace work");
    }
}

static void test_singleton_matrix_matches_direct(void) {
    TEST_CASE(SCALAPACK_PHETRD_LABEL ": singleton matrix matches direct call");

    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int lwork = 4;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 35;
        int ja = 40;
        int desca[9];
        SCALAPACK_PHETRD_TYPE direct_a[1] = {SCALAPACK_PHETRD_VALUE(4.0, 0.0)};
        SCALAPACK_PHETRD_TYPE wrapper_a[1];
        SCALAPACK_PHETRD_REAL_TYPE direct_d[1] = {0};
        SCALAPACK_PHETRD_REAL_TYPE wrapper_d[1] = {0};
        SCALAPACK_PHETRD_REAL_TYPE direct_e[1] = {0};
        SCALAPACK_PHETRD_REAL_TYPE wrapper_e[1] = {0};
        SCALAPACK_PHETRD_TYPE direct_tau[1] = {SCALAPACK_PHETRD_VALUE(0.0, 0.0)};
        SCALAPACK_PHETRD_TYPE wrapper_tau[1] = {SCALAPACK_PHETRD_VALUE(0.0, 0.0)};
        SCALAPACK_PHETRD_TYPE direct_work[4] = {
            SCALAPACK_PHETRD_VALUE(0.0, 0.0), SCALAPACK_PHETRD_VALUE(0.0, 0.0),
            SCALAPACK_PHETRD_VALUE(0.0, 0.0), SCALAPACK_PHETRD_VALUE(0.0, 0.0),
        };
        SCALAPACK_PHETRD_TYPE wrapper_work[4] = {
            SCALAPACK_PHETRD_VALUE(0.0, 0.0), SCALAPACK_PHETRD_VALUE(0.0, 0.0),
            SCALAPACK_PHETRD_VALUE(0.0, 0.0), SCALAPACK_PHETRD_VALUE(0.0, 0.0),
        };

        phetrd_fill_desc(desca, 400);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        SCALAPACK_PHETRD_DIRECT_FN(&uplo, &n, direct_a, &lda, direct_d, direct_e, direct_tau, direct_work, &lwork,
                                   &info_direct);
        SCALAPACK_PHETRD_FN(&uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_d, wrapper_e, wrapper_tau, wrapper_work,
                            &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHETRD_LABEL " singleton info");
        phetrd_assert_complex_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PHETRD_LABEL " singleton a");
        phetrd_assert_real_array_eq(wrapper_d, direct_d, 1, SCALAPACK_PHETRD_LABEL " singleton d");
        phetrd_assert_real_array_eq(wrapper_e, direct_e, 1, SCALAPACK_PHETRD_LABEL " singleton e");
        phetrd_assert_complex_array_eq(wrapper_tau, direct_tau, 1, SCALAPACK_PHETRD_LABEL " singleton tau");
    }
}

int main(void) {
    reset_test_stats();
    test_lower_path_matches_direct_and_ignore_offsets();
    test_upper_path_matches_direct();
    test_workspace_query_matches_direct();
    test_singleton_matrix_matches_direct();
    print_test_summary(SCALAPACK_PHETRD_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
