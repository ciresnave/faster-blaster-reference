#ifndef SCALAPACK_PGERQF_LABEL
#error SCALAPACK_PGERQF_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PGERQF_TYPE
#error SCALAPACK_PGERQF_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGERQF_VALUE
#error SCALAPACK_PGERQF_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGERQF_ASSERT_EQ
#error SCALAPACK_PGERQF_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PGERQF_ASSERT_QUERY_WORK
#error SCALAPACK_PGERQF_ASSERT_QUERY_WORK must be defined before including this template.
#endif

#ifndef SCALAPACK_PGERQF_CALL
#error SCALAPACK_PGERQF_CALL must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void pgerqf_assert_vector_eq(const SCALAPACK_PGERQF_TYPE *actual,
                                    const SCALAPACK_PGERQF_TYPE *expected,
                                    int length,
                                    const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PGERQF_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_pgerqf_basic(void) {
    TEST_SUITE(SCALAPACK_PGERQF_LABEL " basic");

    TEST_CASE(SCALAPACK_PGERQF_LABEL ": m=0 quick-return preserves buffers");
    {
        int m = 0;
        int n = 2;
        int ia = 4;
        int ja = 6;
        int desca[9] = {0};
        int lwork = 1;
        int info = -123;
        SCALAPACK_PGERQF_TYPE a[1] = {SCALAPACK_PGERQF_VALUE(1.0, -2.0)};
        SCALAPACK_PGERQF_TYPE tau[1] = {SCALAPACK_PGERQF_VALUE(-3.0, 4.0)};
        SCALAPACK_PGERQF_TYPE work[1] = {SCALAPACK_PGERQF_VALUE(5.0, -6.0)};
        SCALAPACK_PGERQF_TYPE expected_a[1] = {SCALAPACK_PGERQF_VALUE(1.0, -2.0)};
        SCALAPACK_PGERQF_TYPE expected_tau[1] = {SCALAPACK_PGERQF_VALUE(-3.0, 4.0)};
        SCALAPACK_PGERQF_TYPE expected_work[1] = {SCALAPACK_PGERQF_VALUE(5.0, -6.0)};

        SCALAPACK_PGERQF_CALL(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PGERQF_LABEL " m=0 info");
        pgerqf_assert_vector_eq(a, expected_a, 1, SCALAPACK_PGERQF_LABEL " m=0 a");
        pgerqf_assert_vector_eq(tau, expected_tau, 1, SCALAPACK_PGERQF_LABEL " m=0 tau");
        pgerqf_assert_vector_eq(work, expected_work, 1, SCALAPACK_PGERQF_LABEL " m=0 work");
    }

    TEST_CASE(SCALAPACK_PGERQF_LABEL ": negative row count is rejected");
    {
        int m = -1;
        int n = 2;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = 0;
        SCALAPACK_PGERQF_TYPE a[2] = {
            SCALAPACK_PGERQF_VALUE(0.0, 0.0),
            SCALAPACK_PGERQF_VALUE(0.0, 0.0)
        };
        SCALAPACK_PGERQF_TYPE tau[1] = {SCALAPACK_PGERQF_VALUE(0.0, 0.0)};
        SCALAPACK_PGERQF_TYPE work[1] = {SCALAPACK_PGERQF_VALUE(0.0, 0.0)};

        SCALAPACK_PGERQF_CALL(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

        ASSERT_EQ_INT(-1, info, SCALAPACK_PGERQF_LABEL " negative m info");
    }

    TEST_CASE(SCALAPACK_PGERQF_LABEL ": negative column count is rejected");
    {
        int m = 1;
        int n = -1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = 0;
        SCALAPACK_PGERQF_TYPE a[1] = {SCALAPACK_PGERQF_VALUE(0.0, 0.0)};
        SCALAPACK_PGERQF_TYPE tau[1] = {SCALAPACK_PGERQF_VALUE(0.0, 0.0)};
        SCALAPACK_PGERQF_TYPE work[1] = {SCALAPACK_PGERQF_VALUE(0.0, 0.0)};

        SCALAPACK_PGERQF_CALL(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

        ASSERT_EQ_INT(-2, info, SCALAPACK_PGERQF_LABEL " negative n info");
    }

    TEST_CASE(SCALAPACK_PGERQF_LABEL ": workspace query preserves buffers");
    {
        int m = 1;
        int n = 2;
        int ia = 3;
        int ja = 5;
        int desca[9] = {0};
        int lwork = -1;
        int info = -123;
        SCALAPACK_PGERQF_TYPE a[2] = {
            SCALAPACK_PGERQF_VALUE(0.0, 0.0),
            SCALAPACK_PGERQF_VALUE(0.0, 0.0)
        };
        SCALAPACK_PGERQF_TYPE tau[1] = {SCALAPACK_PGERQF_VALUE(13.0, 1.0)};
        SCALAPACK_PGERQF_TYPE work[1] = {SCALAPACK_PGERQF_VALUE(0.0, 0.0)};
        SCALAPACK_PGERQF_TYPE expected_a[2] = {
            SCALAPACK_PGERQF_VALUE(0.0, 0.0),
            SCALAPACK_PGERQF_VALUE(0.0, 0.0)
        };
        SCALAPACK_PGERQF_TYPE expected_tau[1] = {SCALAPACK_PGERQF_VALUE(13.0, 1.0)};

        SCALAPACK_PGERQF_CALL(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PGERQF_LABEL " query info");
        SCALAPACK_PGERQF_ASSERT_QUERY_WORK(work[0], SCALAPACK_PGERQF_LABEL " query work");
        pgerqf_assert_vector_eq(a, expected_a, 2, SCALAPACK_PGERQF_LABEL " query a");
        pgerqf_assert_vector_eq(tau, expected_tau, 1, SCALAPACK_PGERQF_LABEL " query tau");
    }

    TEST_CASE(SCALAPACK_PGERQF_LABEL ": descriptor offsets preserve exact 1x2 factorization");
    {
        int m = 1;
        int n = 2;
        int ia = 7;
        int ja = 9;
        int desca[9] = {0};
        int lwork = 1;
        int info = -123;
        SCALAPACK_PGERQF_TYPE a[2] = {
            SCALAPACK_PGERQF_VALUE(1.0, 0.0),
            SCALAPACK_PGERQF_VALUE(0.0, 0.0)
        };
        SCALAPACK_PGERQF_TYPE tau[1] = {SCALAPACK_PGERQF_VALUE(0.0, 0.0)};
        SCALAPACK_PGERQF_TYPE work[1] = {SCALAPACK_PGERQF_VALUE(0.0, 0.0)};
        SCALAPACK_PGERQF_TYPE expected_a[2] = {
            SCALAPACK_PGERQF_VALUE(1.0, 0.0),
            SCALAPACK_PGERQF_VALUE(-1.0, 0.0)
        };
        SCALAPACK_PGERQF_TYPE expected_tau[1] = {SCALAPACK_PGERQF_VALUE(1.0, 0.0)};

        SCALAPACK_PGERQF_CALL(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PGERQF_LABEL " factorization info");
        pgerqf_assert_vector_eq(a, expected_a, 2, SCALAPACK_PGERQF_LABEL " factorization a");
        pgerqf_assert_vector_eq(tau, expected_tau, 1, SCALAPACK_PGERQF_LABEL " factorization tau");
    }
}

int main(void) {
    srand(42);
    test_pgerqf_basic();
    print_test_summary(SCALAPACK_PGERQF_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
