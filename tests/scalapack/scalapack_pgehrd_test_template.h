#ifndef SCALAPACK_PGEHRD_FN
#error SCALAPACK_PGEHRD_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEHRD_DIRECT_FN
#error SCALAPACK_PGEHRD_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEHRD_LABEL
#error SCALAPACK_PGEHRD_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEHRD_TYPE
#error SCALAPACK_PGEHRD_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEHRD_VALUE
#error SCALAPACK_PGEHRD_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEHRD_ASSERT_COMPLEX_EQ
#error SCALAPACK_PGEHRD_ASSERT_COMPLEX_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void pgehrd_fill_desc(int *desc, int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index;
    }
}

static void pgehrd_assert_complex_array_eq(const SCALAPACK_PGEHRD_TYPE *actual,
                                           const SCALAPACK_PGEHRD_TYPE *expected,
                                           int count,
                                           const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PGEHRD_ASSERT_COMPLEX_EQ(actual[index], expected[index], label);
    }
}

static void test_full_reduction_matches_direct_and_ignore_offsets(void) {
    TEST_SUITE(SCALAPACK_PGEHRD_LABEL " basic");
    TEST_CASE(SCALAPACK_PGEHRD_LABEL ": full reduction matches direct call while offsets and descriptors are ignored");

    {
        int n = 3;
        int ilo = 1;
        int ihi = 3;
        int lda = 3;
        int lwork = 64;
        int info_direct = -1;
        int info_wrapper = -1;
        int ia = 5;
        int ja = 10;
        int desca[9];
        SCALAPACK_PGEHRD_TYPE direct_a[9] = {
            SCALAPACK_PGEHRD_VALUE(2.0, 0.0), SCALAPACK_PGEHRD_VALUE(1.0, 1.0), SCALAPACK_PGEHRD_VALUE(3.0, 0.0),
            SCALAPACK_PGEHRD_VALUE(4.0, 0.0), SCALAPACK_PGEHRD_VALUE(5.0, 1.0), SCALAPACK_PGEHRD_VALUE(6.0, 0.0),
            SCALAPACK_PGEHRD_VALUE(1.0, 0.0), SCALAPACK_PGEHRD_VALUE(2.0, 0.0), SCALAPACK_PGEHRD_VALUE(3.0, 1.0),
        };
        SCALAPACK_PGEHRD_TYPE wrapper_a[9];
        SCALAPACK_PGEHRD_TYPE direct_tau[2] = {0};
        SCALAPACK_PGEHRD_TYPE wrapper_tau[2] = {0};
        SCALAPACK_PGEHRD_TYPE direct_work[64] = {0};
        SCALAPACK_PGEHRD_TYPE wrapper_work[64] = {0};

        pgehrd_fill_desc(desca, 100);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        SCALAPACK_PGEHRD_DIRECT_FN(&n, &ilo, &ihi, direct_a, &lda, direct_tau, direct_work, &lwork, &info_direct);
        SCALAPACK_PGEHRD_FN(&n, &ilo, &ihi, wrapper_a, &ia, &ja, desca, wrapper_tau, wrapper_work, &lwork,
                            &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGEHRD_LABEL " full info");
        pgehrd_assert_complex_array_eq(wrapper_a, direct_a, 9, SCALAPACK_PGEHRD_LABEL " full a");
        pgehrd_assert_complex_array_eq(wrapper_tau, direct_tau, 2, SCALAPACK_PGEHRD_LABEL " full tau");
    }
}

static void test_subrange_reduction_matches_direct(void) {
    TEST_CASE(SCALAPACK_PGEHRD_LABEL ": ilo and ihi subrange reduction matches direct call");

    {
        int n = 4;
        int ilo = 2;
        int ihi = 4;
        int lda = 4;
        int lwork = 64;
        int info_direct = -1;
        int info_wrapper = -1;
        int ia = 15;
        int ja = 20;
        int desca[9];
        SCALAPACK_PGEHRD_TYPE direct_a[16] = {
            SCALAPACK_PGEHRD_VALUE(1.0, 0.0), SCALAPACK_PGEHRD_VALUE(2.0, -1.0), SCALAPACK_PGEHRD_VALUE(3.0, 0.5), SCALAPACK_PGEHRD_VALUE(4.0, 0.0),
            SCALAPACK_PGEHRD_VALUE(5.0, 1.0), SCALAPACK_PGEHRD_VALUE(6.0, 0.0),  SCALAPACK_PGEHRD_VALUE(7.0, -0.5), SCALAPACK_PGEHRD_VALUE(8.0, 0.0),
            SCALAPACK_PGEHRD_VALUE(2.0, 0.0), SCALAPACK_PGEHRD_VALUE(1.0, 0.5),  SCALAPACK_PGEHRD_VALUE(9.0, 0.0),  SCALAPACK_PGEHRD_VALUE(3.0, -1.0),
            SCALAPACK_PGEHRD_VALUE(4.0, 0.0), SCALAPACK_PGEHRD_VALUE(2.0, 0.0),  SCALAPACK_PGEHRD_VALUE(1.0, 1.0),  SCALAPACK_PGEHRD_VALUE(5.0, 0.0),
        };
        SCALAPACK_PGEHRD_TYPE wrapper_a[16];
        SCALAPACK_PGEHRD_TYPE direct_tau[3] = {0};
        SCALAPACK_PGEHRD_TYPE wrapper_tau[3] = {0};
        SCALAPACK_PGEHRD_TYPE direct_work[64] = {0};
        SCALAPACK_PGEHRD_TYPE wrapper_work[64] = {0};

        pgehrd_fill_desc(desca, 200);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        SCALAPACK_PGEHRD_DIRECT_FN(&n, &ilo, &ihi, direct_a, &lda, direct_tau, direct_work, &lwork, &info_direct);
        SCALAPACK_PGEHRD_FN(&n, &ilo, &ihi, wrapper_a, &ia, &ja, desca, wrapper_tau, wrapper_work, &lwork,
                            &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGEHRD_LABEL " subrange info");
        pgehrd_assert_complex_array_eq(wrapper_a, direct_a, 16, SCALAPACK_PGEHRD_LABEL " subrange a");
        pgehrd_assert_complex_array_eq(wrapper_tau, direct_tau, 3, SCALAPACK_PGEHRD_LABEL " subrange tau");
    }
}

static void test_workspace_query_matches_direct(void) {
    TEST_CASE(SCALAPACK_PGEHRD_LABEL ": workspace query matches direct call");

    {
        int n = 4;
        int ilo = 1;
        int ihi = 4;
        int lda = 4;
        int lwork = -1;
        int info_direct = -1;
        int info_wrapper = -1;
        int ia = 25;
        int ja = 30;
        int desca[9];
        SCALAPACK_PGEHRD_TYPE direct_a[16] = {
            SCALAPACK_PGEHRD_VALUE(1.0, 0.0), SCALAPACK_PGEHRD_VALUE(2.0, -1.0), SCALAPACK_PGEHRD_VALUE(3.0, 0.5), SCALAPACK_PGEHRD_VALUE(4.0, 0.0),
            SCALAPACK_PGEHRD_VALUE(5.0, 1.0), SCALAPACK_PGEHRD_VALUE(6.0, 0.0),  SCALAPACK_PGEHRD_VALUE(7.0, -0.5), SCALAPACK_PGEHRD_VALUE(8.0, 0.0),
            SCALAPACK_PGEHRD_VALUE(2.0, 0.0), SCALAPACK_PGEHRD_VALUE(1.0, 0.5),  SCALAPACK_PGEHRD_VALUE(9.0, 0.0),  SCALAPACK_PGEHRD_VALUE(3.0, -1.0),
            SCALAPACK_PGEHRD_VALUE(4.0, 0.0), SCALAPACK_PGEHRD_VALUE(2.0, 0.0),  SCALAPACK_PGEHRD_VALUE(1.0, 1.0),  SCALAPACK_PGEHRD_VALUE(5.0, 0.0),
        };
        SCALAPACK_PGEHRD_TYPE wrapper_a[16];
        SCALAPACK_PGEHRD_TYPE direct_tau[3] = {
            SCALAPACK_PGEHRD_VALUE(7.0, 1.0),
            SCALAPACK_PGEHRD_VALUE(8.0, 2.0),
            SCALAPACK_PGEHRD_VALUE(9.0, 3.0),
        };
        SCALAPACK_PGEHRD_TYPE wrapper_tau[3];
        SCALAPACK_PGEHRD_TYPE direct_work[1] = {SCALAPACK_PGEHRD_VALUE(0.0, 0.0)};
        SCALAPACK_PGEHRD_TYPE wrapper_work[1] = {SCALAPACK_PGEHRD_VALUE(0.0, 0.0)};

        pgehrd_fill_desc(desca, 300);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_tau, direct_tau, sizeof(direct_tau));

        SCALAPACK_PGEHRD_DIRECT_FN(&n, &ilo, &ihi, direct_a, &lda, direct_tau, direct_work, &lwork, &info_direct);
        SCALAPACK_PGEHRD_FN(&n, &ilo, &ihi, wrapper_a, &ia, &ja, desca, wrapper_tau, wrapper_work, &lwork,
                            &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGEHRD_LABEL " workspace info");
        pgehrd_assert_complex_array_eq(wrapper_a, direct_a, 16, SCALAPACK_PGEHRD_LABEL " workspace a");
        pgehrd_assert_complex_array_eq(wrapper_tau, direct_tau, 3, SCALAPACK_PGEHRD_LABEL " workspace tau");
        pgehrd_assert_complex_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PGEHRD_LABEL " workspace work");
    }
}

static void test_singleton_matrix_matches_direct(void) {
    TEST_CASE(SCALAPACK_PGEHRD_LABEL ": singleton matrix matches direct call");

    {
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int lda = 1;
        int lwork = 1;
        int info_direct = -1;
        int info_wrapper = -1;
        int ia = 35;
        int ja = 40;
        int desca[9];
        SCALAPACK_PGEHRD_TYPE direct_a[1] = {SCALAPACK_PGEHRD_VALUE(3.0, 2.0)};
        SCALAPACK_PGEHRD_TYPE wrapper_a[1];
        SCALAPACK_PGEHRD_TYPE direct_tau[1] = {SCALAPACK_PGEHRD_VALUE(4.0, 5.0)};
        SCALAPACK_PGEHRD_TYPE wrapper_tau[1];
        SCALAPACK_PGEHRD_TYPE direct_work[1] = {SCALAPACK_PGEHRD_VALUE(6.0, 7.0)};
        SCALAPACK_PGEHRD_TYPE wrapper_work[1] = {SCALAPACK_PGEHRD_VALUE(6.0, 7.0)};

        pgehrd_fill_desc(desca, 400);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_tau, direct_tau, sizeof(direct_tau));

        SCALAPACK_PGEHRD_DIRECT_FN(&n, &ilo, &ihi, direct_a, &lda, direct_tau, direct_work, &lwork, &info_direct);
        SCALAPACK_PGEHRD_FN(&n, &ilo, &ihi, wrapper_a, &ia, &ja, desca, wrapper_tau, wrapper_work, &lwork,
                            &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGEHRD_LABEL " singleton info");
        pgehrd_assert_complex_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PGEHRD_LABEL " singleton a");
        pgehrd_assert_complex_array_eq(wrapper_tau, direct_tau, 1, SCALAPACK_PGEHRD_LABEL " singleton tau");
        pgehrd_assert_complex_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PGEHRD_LABEL " singleton work");
    }
}

int main(void) {
    srand(42);
    test_full_reduction_matches_direct_and_ignore_offsets();
    test_subrange_reduction_matches_direct();
    test_workspace_query_matches_direct();
    test_singleton_matrix_matches_direct();
    print_test_summary(SCALAPACK_PGEHRD_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

/* End of scalapack_pgehrd_test_template.h */