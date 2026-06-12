#ifndef SCALAPACK_PGEQLF_LABEL
#error SCALAPACK_PGEQLF_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEQLF_TYPE
#error SCALAPACK_PGEQLF_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEQLF_VALUE
#error SCALAPACK_PGEQLF_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEQLF_ASSERT_EQ
#error SCALAPACK_PGEQLF_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEQLF_ASSERT_QUERY_WORK
#error SCALAPACK_PGEQLF_ASSERT_QUERY_WORK must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEQLF_CALL
#error SCALAPACK_PGEQLF_CALL must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void pgeqlf_assert_vector_eq(const SCALAPACK_PGEQLF_TYPE *actual,
                                    const SCALAPACK_PGEQLF_TYPE *expected,
                                    int length,
                                    const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PGEQLF_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_pgeqlf_basic(void) {
    TEST_SUITE(SCALAPACK_PGEQLF_LABEL " basic");

    TEST_CASE(SCALAPACK_PGEQLF_LABEL ": m=0 quick-return preserves buffers");
    {
        int m = 0;
        int n = 2;
        int ia = 4;
        int ja = 6;
        int desca[9] = {0};
        int lwork = 1;
        int info = -123;
        SCALAPACK_PGEQLF_TYPE a[1] = {SCALAPACK_PGEQLF_VALUE(1.0, -2.0)};
        SCALAPACK_PGEQLF_TYPE tau[1] = {SCALAPACK_PGEQLF_VALUE(-3.0, 4.0)};
        SCALAPACK_PGEQLF_TYPE work[1] = {SCALAPACK_PGEQLF_VALUE(5.0, -6.0)};
        SCALAPACK_PGEQLF_TYPE expected_a[1] = {SCALAPACK_PGEQLF_VALUE(1.0, -2.0)};
        SCALAPACK_PGEQLF_TYPE expected_tau[1] = {SCALAPACK_PGEQLF_VALUE(-3.0, 4.0)};
        SCALAPACK_PGEQLF_TYPE expected_work[1] = {SCALAPACK_PGEQLF_VALUE(5.0, -6.0)};

        SCALAPACK_PGEQLF_CALL(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PGEQLF_LABEL " m=0 info");
        pgeqlf_assert_vector_eq(a, expected_a, 1, SCALAPACK_PGEQLF_LABEL " m=0 a");
        pgeqlf_assert_vector_eq(tau, expected_tau, 1, SCALAPACK_PGEQLF_LABEL " m=0 tau");
        pgeqlf_assert_vector_eq(work, expected_work, 1, SCALAPACK_PGEQLF_LABEL " m=0 work");
    }

    TEST_CASE(SCALAPACK_PGEQLF_LABEL ": negative row count is rejected");
    {
        int m = -1;
        int n = 2;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = 0;
        SCALAPACK_PGEQLF_TYPE a[2] = {
            SCALAPACK_PGEQLF_VALUE(0.0, 0.0),
            SCALAPACK_PGEQLF_VALUE(0.0, 0.0)
        };
        SCALAPACK_PGEQLF_TYPE tau[1] = {SCALAPACK_PGEQLF_VALUE(0.0, 0.0)};
        SCALAPACK_PGEQLF_TYPE work[1] = {SCALAPACK_PGEQLF_VALUE(0.0, 0.0)};

        SCALAPACK_PGEQLF_CALL(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

        ASSERT_EQ_INT(-1, info, SCALAPACK_PGEQLF_LABEL " negative m info");
    }

    TEST_CASE(SCALAPACK_PGEQLF_LABEL ": negative column count is rejected");
    {
        int m = 1;
        int n = -1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = 0;
        SCALAPACK_PGEQLF_TYPE a[1] = {SCALAPACK_PGEQLF_VALUE(0.0, 0.0)};
        SCALAPACK_PGEQLF_TYPE tau[1] = {SCALAPACK_PGEQLF_VALUE(0.0, 0.0)};
        SCALAPACK_PGEQLF_TYPE work[1] = {SCALAPACK_PGEQLF_VALUE(0.0, 0.0)};

        SCALAPACK_PGEQLF_CALL(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

        ASSERT_EQ_INT(-2, info, SCALAPACK_PGEQLF_LABEL " negative n info");
    }

    TEST_CASE(SCALAPACK_PGEQLF_LABEL ": workspace query preserves buffers");
    {
        int m = 2;
        int n = 1;
        int ia = 3;
        int ja = 5;
        int desca[9] = {0};
        int lwork = -1;
        int info = -123;
        SCALAPACK_PGEQLF_TYPE a[2] = {
            SCALAPACK_PGEQLF_VALUE(0.0, 0.0),
            SCALAPACK_PGEQLF_VALUE(0.0, 0.0)
        };
        SCALAPACK_PGEQLF_TYPE tau[1] = {SCALAPACK_PGEQLF_VALUE(13.0, 1.0)};
        SCALAPACK_PGEQLF_TYPE work[1] = {SCALAPACK_PGEQLF_VALUE(0.0, 0.0)};
        SCALAPACK_PGEQLF_TYPE expected_a[2] = {
            SCALAPACK_PGEQLF_VALUE(0.0, 0.0),
            SCALAPACK_PGEQLF_VALUE(0.0, 0.0)
        };
        SCALAPACK_PGEQLF_TYPE expected_tau[1] = {SCALAPACK_PGEQLF_VALUE(13.0, 1.0)};

        SCALAPACK_PGEQLF_CALL(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PGEQLF_LABEL " query info");
        SCALAPACK_PGEQLF_ASSERT_QUERY_WORK(work[0], SCALAPACK_PGEQLF_LABEL " query work");
        pgeqlf_assert_vector_eq(a, expected_a, 2, SCALAPACK_PGEQLF_LABEL " query a");
        pgeqlf_assert_vector_eq(tau, expected_tau, 1, SCALAPACK_PGEQLF_LABEL " query tau");
    }

    TEST_CASE(SCALAPACK_PGEQLF_LABEL ": descriptor offsets preserve exact 2x1 factorization");
    {
        int m = 2;
        int n = 1;
        int ia = 7;
        int ja = 9;
        int desca[9] = {0};
        int lwork = 1;
        int info = -123;
        SCALAPACK_PGEQLF_TYPE a[2] = {
            SCALAPACK_PGEQLF_VALUE(1.0, 0.0),
            SCALAPACK_PGEQLF_VALUE(0.0, 0.0)
        };
        SCALAPACK_PGEQLF_TYPE tau[1] = {SCALAPACK_PGEQLF_VALUE(0.0, 0.0)};
        SCALAPACK_PGEQLF_TYPE work[1] = {SCALAPACK_PGEQLF_VALUE(0.0, 0.0)};
        SCALAPACK_PGEQLF_TYPE expected_a[2] = {
            SCALAPACK_PGEQLF_VALUE(1.0, 0.0),
            SCALAPACK_PGEQLF_VALUE(-1.0, 0.0)
        };
        SCALAPACK_PGEQLF_TYPE expected_tau[1] = {SCALAPACK_PGEQLF_VALUE(1.0, 0.0)};

        SCALAPACK_PGEQLF_CALL(&m, &n, a, &ia, &ja, desca, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PGEQLF_LABEL " factorization info");
        pgeqlf_assert_vector_eq(a, expected_a, 2, SCALAPACK_PGEQLF_LABEL " factorization a");
        pgeqlf_assert_vector_eq(tau, expected_tau, 1, SCALAPACK_PGEQLF_LABEL " factorization tau");
    }
}

int main(void) {
    srand(42);
    test_pgeqlf_basic();
    print_test_summary(SCALAPACK_PGEQLF_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
