#ifndef SCALAPACK_PGELQF_LABEL
#error SCALAPACK_PGELQF_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PGELQF_TYPE
#error SCALAPACK_PGELQF_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGELQF_VALUE
#error SCALAPACK_PGELQF_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGELQF_ASSERT_EQ
#error SCALAPACK_PGELQF_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PGELQF_ASSERT_QUERY_WORK
#error SCALAPACK_PGELQF_ASSERT_QUERY_WORK must be defined before including this template.
#endif

#ifndef SCALAPACK_PGELQF_CALL
#error SCALAPACK_PGELQF_CALL must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void pgelqf_assert_vector_eq(const SCALAPACK_PGELQF_TYPE *actual,
                                    const SCALAPACK_PGELQF_TYPE *expected,
                                    int length,
                                    const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PGELQF_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_pgelqf_basic(void) {
    TEST_SUITE(SCALAPACK_PGELQF_LABEL " basic");

    TEST_CASE(SCALAPACK_PGELQF_LABEL ": m=0 quick-return preserves buffers");
    {
        int m = 0;
        int n = 2;
        int ia = 4;
        int ja = 6;
        int desca[9] = {0};
        int lwork = 1;
        int info = -123;
        SCALAPACK_PGELQF_TYPE a[2] = {
            SCALAPACK_PGELQF_VALUE(9.0, 0.0),
            SCALAPACK_PGELQF_VALUE(8.0, 0.0)
        };
        SCALAPACK_PGELQF_TYPE tau[1] = {SCALAPACK_PGELQF_VALUE(7.0, 0.0)};
        SCALAPACK_PGELQF_TYPE work[1] = {SCALAPACK_PGELQF_VALUE(6.0, 0.0)};
        SCALAPACK_PGELQF_TYPE expected_a[2] = {
            SCALAPACK_PGELQF_VALUE(9.0, 0.0),
            SCALAPACK_PGELQF_VALUE(8.0, 0.0)
        };
        SCALAPACK_PGELQF_TYPE expected_tau[1] = {SCALAPACK_PGELQF_VALUE(7.0, 0.0)};
        SCALAPACK_PGELQF_TYPE expected_work[1] = {SCALAPACK_PGELQF_VALUE(6.0, 0.0)};

        SCALAPACK_PGELQF_CALL(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PGELQF_LABEL " m=0 info");
        pgelqf_assert_vector_eq(a, expected_a, 2, SCALAPACK_PGELQF_LABEL " m=0 a");
        pgelqf_assert_vector_eq(tau, expected_tau, 1, SCALAPACK_PGELQF_LABEL " m=0 tau");
        pgelqf_assert_vector_eq(work, expected_work, 1, SCALAPACK_PGELQF_LABEL " m=0 work");
    }

    TEST_CASE(SCALAPACK_PGELQF_LABEL ": negative row count is rejected");
    {
        int m = -1;
        int n = 2;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = 0;
        SCALAPACK_PGELQF_TYPE a[2] = {
            SCALAPACK_PGELQF_VALUE(1.0, 0.0),
            SCALAPACK_PGELQF_VALUE(2.0, 0.0)
        };
        SCALAPACK_PGELQF_TYPE tau[1] = {SCALAPACK_PGELQF_VALUE(3.0, 0.0)};
        SCALAPACK_PGELQF_TYPE work[1] = {SCALAPACK_PGELQF_VALUE(0.0, 0.0)};

        SCALAPACK_PGELQF_CALL(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

        ASSERT_EQ_INT(-1, info, SCALAPACK_PGELQF_LABEL " negative m info");
    }

    TEST_CASE(SCALAPACK_PGELQF_LABEL ": negative column count is rejected");
    {
        int m = 1;
        int n = -2;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = 0;
        SCALAPACK_PGELQF_TYPE a[1] = {SCALAPACK_PGELQF_VALUE(1.0, 0.0)};
        SCALAPACK_PGELQF_TYPE tau[1] = {SCALAPACK_PGELQF_VALUE(2.0, 0.0)};
        SCALAPACK_PGELQF_TYPE work[1] = {SCALAPACK_PGELQF_VALUE(0.0, 0.0)};

        SCALAPACK_PGELQF_CALL(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

        ASSERT_EQ_INT(-2, info, SCALAPACK_PGELQF_LABEL " negative n info");
    }

    TEST_CASE(SCALAPACK_PGELQF_LABEL ": workspace query preserves buffers");
    {
        int m = 1;
        int n = 2;
        int ia = 3;
        int ja = 5;
        int desca[9] = {0};
        int lwork = -1;
        int info = -123;
        SCALAPACK_PGELQF_TYPE a[2] = {
            SCALAPACK_PGELQF_VALUE(3.0, 0.0),
            SCALAPACK_PGELQF_VALUE(4.0, 0.0)
        };
        SCALAPACK_PGELQF_TYPE tau[1] = {SCALAPACK_PGELQF_VALUE(13.0, 1.0)};
        SCALAPACK_PGELQF_TYPE work[1] = {SCALAPACK_PGELQF_VALUE(0.0, 0.0)};
        SCALAPACK_PGELQF_TYPE expected_a[2] = {
            SCALAPACK_PGELQF_VALUE(3.0, 0.0),
            SCALAPACK_PGELQF_VALUE(4.0, 0.0)
        };
        SCALAPACK_PGELQF_TYPE expected_tau[1] = {SCALAPACK_PGELQF_VALUE(13.0, 1.0)};

        SCALAPACK_PGELQF_CALL(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PGELQF_LABEL " query info");
        SCALAPACK_PGELQF_ASSERT_QUERY_WORK(work[0], SCALAPACK_PGELQF_LABEL " query work");
        pgelqf_assert_vector_eq(a, expected_a, 2, SCALAPACK_PGELQF_LABEL " query a");
        pgelqf_assert_vector_eq(tau, expected_tau, 1, SCALAPACK_PGELQF_LABEL " query tau");
    }

    TEST_CASE(SCALAPACK_PGELQF_LABEL ": descriptor offsets preserve exact 1x2 factorization");
    {
        int m = 1;
        int n = 2;
        int ia = 7;
        int ja = 9;
        int desca[9] = {0};
        int lwork = 2;
        int info = -123;
        SCALAPACK_PGELQF_TYPE a[2] = {
            SCALAPACK_PGELQF_VALUE(3.0, 0.0),
            SCALAPACK_PGELQF_VALUE(4.0, 0.0)
        };
        SCALAPACK_PGELQF_TYPE tau[1] = {SCALAPACK_PGELQF_VALUE(-7.0, 2.0)};
        SCALAPACK_PGELQF_TYPE work[2] = {
            SCALAPACK_PGELQF_VALUE(0.0, 0.0),
            SCALAPACK_PGELQF_VALUE(0.0, 0.0)
        };
        SCALAPACK_PGELQF_TYPE expected_a[2] = {
            SCALAPACK_PGELQF_VALUE(-5.0, 0.0),
            SCALAPACK_PGELQF_VALUE(0.5, 0.0)
        };
        SCALAPACK_PGELQF_TYPE expected_tau[1] = {SCALAPACK_PGELQF_VALUE(1.6, 0.0)};

        SCALAPACK_PGELQF_CALL(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PGELQF_LABEL " factorization info");
        pgelqf_assert_vector_eq(a, expected_a, 2, SCALAPACK_PGELQF_LABEL " factorization a");
        pgelqf_assert_vector_eq(tau, expected_tau, 1, SCALAPACK_PGELQF_LABEL " factorization tau");
    }
}

int main(void) {
    srand(42);
    test_pgelqf_basic();
    print_test_summary(SCALAPACK_PGELQF_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
