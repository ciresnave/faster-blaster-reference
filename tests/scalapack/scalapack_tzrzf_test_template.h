#ifndef SCALAPACK_TZRZF_LABEL
#error SCALAPACK_TZRZF_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_TZRZF_TYPE
#error SCALAPACK_TZRZF_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_TZRZF_VALUE
#error SCALAPACK_TZRZF_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_TZRZF_ASSERT_EQ
#error SCALAPACK_TZRZF_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_TZRZF_CALL
#error SCALAPACK_TZRZF_CALL must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void tzrzf_assert_vector_eq(const SCALAPACK_TZRZF_TYPE *actual,
                                   const SCALAPACK_TZRZF_TYPE *expected,
                                   int length,
                                   const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_TZRZF_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_tzrzf_basic(void) {
    TEST_SUITE(SCALAPACK_TZRZF_LABEL " basic");

    TEST_CASE(SCALAPACK_TZRZF_LABEL ": m=0 quick-return preserves data");
    {
        int m = 0;
        int n = 0;
        int ia = 4;
        int ja = 6;
        int desca[9] = {0};
        int lwork = 1;
        int info = -123;
        SCALAPACK_TZRZF_TYPE a[1] = {SCALAPACK_TZRZF_VALUE(7.0, 0.0)};
        SCALAPACK_TZRZF_TYPE tau[1] = {SCALAPACK_TZRZF_VALUE(8.0, 0.0)};
        SCALAPACK_TZRZF_TYPE work[1] = {SCALAPACK_TZRZF_VALUE(0.0, 0.0)};
        SCALAPACK_TZRZF_TYPE expected_a[1] = {SCALAPACK_TZRZF_VALUE(7.0, 0.0)};
        SCALAPACK_TZRZF_TYPE expected_tau[1] = {SCALAPACK_TZRZF_VALUE(8.0, 0.0)};

        SCALAPACK_TZRZF_CALL(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_TZRZF_LABEL " m=0 info");
        SCALAPACK_TZRZF_ASSERT_EQ(work[0], SCALAPACK_TZRZF_VALUE(1.0, 0.0), SCALAPACK_TZRZF_LABEL " m=0 work");
        tzrzf_assert_vector_eq(a, expected_a, 1, SCALAPACK_TZRZF_LABEL " m=0 a");
        tzrzf_assert_vector_eq(tau, expected_tau, 1, SCALAPACK_TZRZF_LABEL " m=0 tau");
    }

    TEST_CASE(SCALAPACK_TZRZF_LABEL ": workspace query reports the recommended size");
    {
        int m = 1;
        int n = 2;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = -1;
        int info = -123;
        SCALAPACK_TZRZF_TYPE a[2] = {
            SCALAPACK_TZRZF_VALUE(3.0, 0.0),
            SCALAPACK_TZRZF_VALUE(4.0, 0.0)
        };
        SCALAPACK_TZRZF_TYPE tau[1] = {SCALAPACK_TZRZF_VALUE(9.0, 0.0)};
        SCALAPACK_TZRZF_TYPE work[1] = {SCALAPACK_TZRZF_VALUE(0.0, 0.0)};
        SCALAPACK_TZRZF_TYPE expected_a[2] = {
            SCALAPACK_TZRZF_VALUE(3.0, 0.0),
            SCALAPACK_TZRZF_VALUE(4.0, 0.0)
        };
        SCALAPACK_TZRZF_TYPE expected_tau[1] = {SCALAPACK_TZRZF_VALUE(9.0, 0.0)};

        SCALAPACK_TZRZF_CALL(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_TZRZF_LABEL " query info");
        SCALAPACK_TZRZF_ASSERT_EQ(work[0], SCALAPACK_TZRZF_VALUE(1.0, 0.0), SCALAPACK_TZRZF_LABEL " query work");
        tzrzf_assert_vector_eq(a, expected_a, 2, SCALAPACK_TZRZF_LABEL " query a");
        tzrzf_assert_vector_eq(tau, expected_tau, 1, SCALAPACK_TZRZF_LABEL " query tau");
    }

    TEST_CASE(SCALAPACK_TZRZF_LABEL ": negative row count is rejected");
    {
        int m = -1;
        int n = 0;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = 0;
        SCALAPACK_TZRZF_TYPE a[1] = {SCALAPACK_TZRZF_VALUE(1.0, 0.0)};
        SCALAPACK_TZRZF_TYPE tau[1] = {SCALAPACK_TZRZF_VALUE(2.0, 0.0)};
        SCALAPACK_TZRZF_TYPE work[1] = {SCALAPACK_TZRZF_VALUE(0.0, 0.0)};

        SCALAPACK_TZRZF_CALL(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

        ASSERT_EQ_INT(-1, info, SCALAPACK_TZRZF_LABEL " negative m info");
    }

    TEST_CASE(SCALAPACK_TZRZF_LABEL ": n < m is rejected");
    {
        int m = 2;
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 2;
        int info = 0;
        SCALAPACK_TZRZF_TYPE a[4] = {
            SCALAPACK_TZRZF_VALUE(1.0, 0.0),
            SCALAPACK_TZRZF_VALUE(0.0, 0.0),
            SCALAPACK_TZRZF_VALUE(2.0, 0.0),
            SCALAPACK_TZRZF_VALUE(3.0, 0.0)
        };
        SCALAPACK_TZRZF_TYPE tau[2] = {
            SCALAPACK_TZRZF_VALUE(4.0, 0.0),
            SCALAPACK_TZRZF_VALUE(5.0, 0.0)
        };
        SCALAPACK_TZRZF_TYPE work[2] = {
            SCALAPACK_TZRZF_VALUE(0.0, 0.0),
            SCALAPACK_TZRZF_VALUE(0.0, 0.0)
        };

        SCALAPACK_TZRZF_CALL(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

        ASSERT_EQ_INT(-2, info, SCALAPACK_TZRZF_LABEL " n<m info");
    }

    TEST_CASE(SCALAPACK_TZRZF_LABEL ": too-small workspace is rejected");
    {
        int m = 1;
        int n = 2;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 0;
        int info = 0;
        SCALAPACK_TZRZF_TYPE a[2] = {
            SCALAPACK_TZRZF_VALUE(3.0, 0.0),
            SCALAPACK_TZRZF_VALUE(4.0, 0.0)
        };
        SCALAPACK_TZRZF_TYPE tau[1] = {SCALAPACK_TZRZF_VALUE(0.0, 0.0)};
        SCALAPACK_TZRZF_TYPE work[1] = {SCALAPACK_TZRZF_VALUE(0.0, 0.0)};

        SCALAPACK_TZRZF_CALL(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

        ASSERT_EQ_INT(-7, info, SCALAPACK_TZRZF_LABEL " lwork info");
    }

    TEST_CASE(SCALAPACK_TZRZF_LABEL ": square input is left unchanged with zero tau");
    {
        int m = 1;
        int n = 1;
        int ia = 2;
        int ja = 3;
        int desca[9] = {0};
        int lwork = 1;
        int info = -123;
        SCALAPACK_TZRZF_TYPE a[1] = {SCALAPACK_TZRZF_VALUE(3.0, 0.0)};
        SCALAPACK_TZRZF_TYPE tau[1] = {SCALAPACK_TZRZF_VALUE(-1.0, 0.0)};
        SCALAPACK_TZRZF_TYPE work[1] = {SCALAPACK_TZRZF_VALUE(0.0, 0.0)};

        SCALAPACK_TZRZF_CALL(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_TZRZF_LABEL " square info");
        SCALAPACK_TZRZF_ASSERT_EQ(a[0], SCALAPACK_TZRZF_VALUE(3.0, 0.0), SCALAPACK_TZRZF_LABEL " square a");
        SCALAPACK_TZRZF_ASSERT_EQ(tau[0], SCALAPACK_TZRZF_VALUE(0.0, 0.0), SCALAPACK_TZRZF_LABEL " square tau");
    }

    TEST_CASE(SCALAPACK_TZRZF_LABEL ": descriptor offsets preserve exact 1x2 reduction");
    {
        int m = 1;
        int n = 2;
        int ia = 5;
        int ja = 7;
        int desca[9] = {9, 8, 7, 6, 5, 4, 3, 2, 1};
        int lwork = 2;
        int info = -123;
        SCALAPACK_TZRZF_TYPE a[2] = {
            SCALAPACK_TZRZF_VALUE(3.0, 0.0),
            SCALAPACK_TZRZF_VALUE(4.0, 0.0)
        };
        SCALAPACK_TZRZF_TYPE tau[1] = {SCALAPACK_TZRZF_VALUE(0.0, 0.0)};
        SCALAPACK_TZRZF_TYPE work[2] = {
            SCALAPACK_TZRZF_VALUE(0.0, 0.0),
            SCALAPACK_TZRZF_VALUE(0.0, 0.0)
        };
        SCALAPACK_TZRZF_TYPE expected_a[2] = {
            SCALAPACK_TZRZF_VALUE(-5.0, 0.0),
            SCALAPACK_TZRZF_VALUE(0.5, 0.0)
        };
        SCALAPACK_TZRZF_TYPE expected_tau[1] = {SCALAPACK_TZRZF_VALUE(1.6, 0.0)};

        SCALAPACK_TZRZF_CALL(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_TZRZF_LABEL " exact info");
        tzrzf_assert_vector_eq(a, expected_a, 2, SCALAPACK_TZRZF_LABEL " exact a");
        tzrzf_assert_vector_eq(tau, expected_tau, 1, SCALAPACK_TZRZF_LABEL " exact tau");
    }
}

int main(void) {
    srand(42);
    test_tzrzf_basic();
    print_test_summary(SCALAPACK_TZRZF_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#undef SCALAPACK_TZRZF_CALL
#undef SCALAPACK_TZRZF_ASSERT_EQ
#undef SCALAPACK_TZRZF_VALUE
#undef SCALAPACK_TZRZF_TYPE
#undef SCALAPACK_TZRZF_LABEL

/* End of shared p?tzrzf test template. */