#ifndef SCALAPACK_PGETRF_LABEL
#error SCALAPACK_PGETRF_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PGETRF_TYPE
#error SCALAPACK_PGETRF_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGETRF_VALUE
#error SCALAPACK_PGETRF_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGETRF_ASSERT_EQ
#error SCALAPACK_PGETRF_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PGETRF_CALL
#error SCALAPACK_PGETRF_CALL must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void pgetrf_assert_vector_eq(const SCALAPACK_PGETRF_TYPE *actual,
                                    const SCALAPACK_PGETRF_TYPE *expected,
                                    int length,
                                    const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PGETRF_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_pgetrf_basic(void) {
    TEST_SUITE(SCALAPACK_PGETRF_LABEL " basic");

    TEST_CASE(SCALAPACK_PGETRF_LABEL ": m=0 quick-return preserves buffers");
    {
        int m = 0;
        int n = 2;
        int ia = 4;
        int ja = 6;
        int desca[9] = {0};
        int ipiv[1] = {7};
        int info = -123;
        SCALAPACK_PGETRF_TYPE a[1] = {SCALAPACK_PGETRF_VALUE(1.0, -2.0)};
        SCALAPACK_PGETRF_TYPE expected_a[1] = {SCALAPACK_PGETRF_VALUE(1.0, -2.0)};

        SCALAPACK_PGETRF_CALL(&m, &n, a, &ia, &ja, desca, ipiv, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PGETRF_LABEL " m=0 info");
        ASSERT_EQ_INT(7, ipiv[0], SCALAPACK_PGETRF_LABEL " m=0 ipiv");
        pgetrf_assert_vector_eq(a, expected_a, 1, SCALAPACK_PGETRF_LABEL " m=0 a");
    }

    TEST_CASE(SCALAPACK_PGETRF_LABEL ": negative row count is rejected");
    {
        int m = -1;
        int n = 2;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int ipiv[1] = {5};
        int info = 0;
        SCALAPACK_PGETRF_TYPE a[1] = {SCALAPACK_PGETRF_VALUE(3.0, 0.0)};

        SCALAPACK_PGETRF_CALL(&m, &n, a, &ia, &ja, desca, ipiv, &info);

        ASSERT_EQ_INT(-1, info, SCALAPACK_PGETRF_LABEL " negative m info");
        ASSERT_EQ_INT(5, ipiv[0], SCALAPACK_PGETRF_LABEL " negative m ipiv preserved");
    }

    TEST_CASE(SCALAPACK_PGETRF_LABEL ": negative column count is rejected");
    {
        int m = 1;
        int n = -1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int ipiv[1] = {6};
        int info = 0;
        SCALAPACK_PGETRF_TYPE a[1] = {SCALAPACK_PGETRF_VALUE(4.0, 0.0)};

        SCALAPACK_PGETRF_CALL(&m, &n, a, &ia, &ja, desca, ipiv, &info);

        ASSERT_EQ_INT(-2, info, SCALAPACK_PGETRF_LABEL " negative n info");
        ASSERT_EQ_INT(6, ipiv[0], SCALAPACK_PGETRF_LABEL " negative n ipiv preserved");
    }

    TEST_CASE(SCALAPACK_PGETRF_LABEL ": descriptor offsets preserve exact 2x2 LU");
    {
        int m = 2;
        int n = 2;
        int ia = 7;
        int ja = 9;
        int desca[9] = {0};
        int ipiv[2] = {0, 0};
        int info = -123;
        SCALAPACK_PGETRF_TYPE a[4] = {
            SCALAPACK_PGETRF_VALUE(1.0, 0.0),
            SCALAPACK_PGETRF_VALUE(3.0, 0.0),
            SCALAPACK_PGETRF_VALUE(2.0, 0.0),
            SCALAPACK_PGETRF_VALUE(4.0, 0.0)
        };
        SCALAPACK_PGETRF_TYPE expected_a[4] = {
            SCALAPACK_PGETRF_VALUE(3.0, 0.0),
            SCALAPACK_PGETRF_VALUE(0.333333333333, 0.0),
            SCALAPACK_PGETRF_VALUE(4.0, 0.0),
            SCALAPACK_PGETRF_VALUE(0.666666666667, 0.0)
        };

        SCALAPACK_PGETRF_CALL(&m, &n, a, &ia, &ja, desca, ipiv, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PGETRF_LABEL " factorization info");
        ASSERT_EQ_INT(2, ipiv[0], SCALAPACK_PGETRF_LABEL " first pivot");
        ASSERT_EQ_INT(2, ipiv[1], SCALAPACK_PGETRF_LABEL " second pivot");
        pgetrf_assert_vector_eq(a, expected_a, 4, SCALAPACK_PGETRF_LABEL " factorization a");
    }

    TEST_CASE(SCALAPACK_PGETRF_LABEL ": singular matrix reports second pivot");
    {
        int m = 2;
        int n = 2;
        int ia = 3;
        int ja = 5;
        int desca[9] = {0};
        int ipiv[2] = {0, 0};
        int info = 0;
        SCALAPACK_PGETRF_TYPE a[4] = {
            SCALAPACK_PGETRF_VALUE(1.0, 0.0),
            SCALAPACK_PGETRF_VALUE(2.0, 0.0),
            SCALAPACK_PGETRF_VALUE(2.0, 0.0),
            SCALAPACK_PGETRF_VALUE(4.0, 0.0)
        };

        SCALAPACK_PGETRF_CALL(&m, &n, a, &ia, &ja, desca, ipiv, &info);

        ASSERT_EQ_INT(2, info, SCALAPACK_PGETRF_LABEL " singular info");
        ASSERT_EQ_INT(2, ipiv[0], SCALAPACK_PGETRF_LABEL " singular first pivot");
    }
}

int main(void) {
    srand(42);
    test_pgetrf_basic();
    print_test_summary(SCALAPACK_PGETRF_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
