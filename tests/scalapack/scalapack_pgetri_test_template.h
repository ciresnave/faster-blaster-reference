#ifndef SCALAPACK_PGETRI_LABEL
#error SCALAPACK_PGETRI_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PGETRI_TYPE
#error SCALAPACK_PGETRI_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGETRI_VALUE
#error SCALAPACK_PGETRI_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGETRI_ASSERT_EQ
#error SCALAPACK_PGETRI_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PGETRI_GETRF_CALL
#error SCALAPACK_PGETRI_GETRF_CALL must be defined before including this template.
#endif

#ifndef SCALAPACK_PGETRI_CALL
#error SCALAPACK_PGETRI_CALL must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void pgetri_assert_vector_eq(const SCALAPACK_PGETRI_TYPE *actual,
                                    const SCALAPACK_PGETRI_TYPE *expected,
                                    int length,
                                    const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PGETRI_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_pgetri_basic(void) {
    TEST_SUITE(SCALAPACK_PGETRI_LABEL " basic");

    TEST_CASE(SCALAPACK_PGETRI_LABEL ": n=0 quick return preserves buffers");
    {
        int n = 0;
        int ia = 4;
        int ja = 6;
        int desca[9] = {0};
        int lwork = 1;
        int liwork = 1;
        int info = -123;
        int ipiv[1] = {7};
        int iwork[1] = {13};
        SCALAPACK_PGETRI_TYPE a[1] = {SCALAPACK_PGETRI_VALUE(5.0, -1.0)};
        SCALAPACK_PGETRI_TYPE expected_a[1] = {SCALAPACK_PGETRI_VALUE(5.0, -1.0)};
        SCALAPACK_PGETRI_TYPE work[1] = {SCALAPACK_PGETRI_VALUE(9.0, 0.0)};

        SCALAPACK_PGETRI_CALL(&n, a, &ia, &ja, desca, ipiv, work, &lwork, iwork, &liwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PGETRI_LABEL " n=0 info");
        SCALAPACK_PGETRI_ASSERT_EQ(work[0], SCALAPACK_PGETRI_VALUE(1.0, 0.0), SCALAPACK_PGETRI_LABEL " n=0 work value");
        ASSERT_EQ_INT(7, ipiv[0], SCALAPACK_PGETRI_LABEL " n=0 pivot preserved");
        pgetri_assert_vector_eq(a, expected_a, 1, SCALAPACK_PGETRI_LABEL " n=0 a");
    }

    TEST_CASE(SCALAPACK_PGETRI_LABEL ": negative n is rejected");
    {
        int n = -1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int liwork = 1;
        int info = 0;
        int ipiv[1] = {1};
        int iwork[1] = {0};
        SCALAPACK_PGETRI_TYPE a[1] = {SCALAPACK_PGETRI_VALUE(1.0, 0.0)};
        SCALAPACK_PGETRI_TYPE work[1] = {SCALAPACK_PGETRI_VALUE(0.0, 0.0)};

        SCALAPACK_PGETRI_CALL(&n, a, &ia, &ja, desca, ipiv, work, &lwork, iwork, &liwork, &info);

        ASSERT_EQ_INT(-1, info, SCALAPACK_PGETRI_LABEL " negative n info");
    }

    TEST_CASE(SCALAPACK_PGETRI_LABEL ": workspace query reports minimum size");
    {
        int n = 2;
        int ia = 7;
        int ja = 9;
        int desca[9] = {0};
        int lwork = -1;
        int liwork = 1;
        int info = -123;
        int ipiv[2] = {1, 2};
        int iwork[1] = {0};
        SCALAPACK_PGETRI_TYPE a[4] = {
            SCALAPACK_PGETRI_VALUE(1.0, 0.0), SCALAPACK_PGETRI_VALUE(0.0, 0.0),
            SCALAPACK_PGETRI_VALUE(0.0, 0.0), SCALAPACK_PGETRI_VALUE(1.0, 0.0)
        };
        SCALAPACK_PGETRI_TYPE work[1] = {SCALAPACK_PGETRI_VALUE(0.0, 0.0)};

        SCALAPACK_PGETRI_CALL(&n, a, &ia, &ja, desca, ipiv, work, &lwork, iwork, &liwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PGETRI_LABEL " workspace query info");
        SCALAPACK_PGETRI_ASSERT_EQ(work[0], SCALAPACK_PGETRI_VALUE(2.0, 0.0), SCALAPACK_PGETRI_LABEL " workspace query size");
    }

    TEST_CASE(SCALAPACK_PGETRI_LABEL ": descriptor offsets preserve exact 2x2 inverse");
    {
        int n = 2;
        int ia = 11;
        int ja = 13;
        int desca[9] = {0};
        int lwork = 2;
        int liwork = 2;
        int info = -123;
        int ipiv[2] = {0, 0};
        int iwork[2] = {0, 0};
        SCALAPACK_PGETRI_TYPE a[4] = {
            SCALAPACK_PGETRI_VALUE(1.0, 0.0), SCALAPACK_PGETRI_VALUE(3.0, 0.0),
            SCALAPACK_PGETRI_VALUE(2.0, 0.0), SCALAPACK_PGETRI_VALUE(4.0, 0.0)
        };
        SCALAPACK_PGETRI_TYPE expected[4] = {
            SCALAPACK_PGETRI_VALUE(-2.0, 0.0), SCALAPACK_PGETRI_VALUE(1.5, 0.0),
            SCALAPACK_PGETRI_VALUE(1.0, 0.0), SCALAPACK_PGETRI_VALUE(-0.5, 0.0)
        };
        SCALAPACK_PGETRI_TYPE work[2] = {
            SCALAPACK_PGETRI_VALUE(0.0, 0.0), SCALAPACK_PGETRI_VALUE(0.0, 0.0)
        };

        SCALAPACK_PGETRI_GETRF_CALL(&n, &n, a, &ia, &ja, desca, ipiv, &info);
        ASSERT_EQ_INT(0, info, SCALAPACK_PGETRI_LABEL " factorization info");

        SCALAPACK_PGETRI_CALL(&n, a, &ia, &ja, desca, ipiv, work, &lwork, iwork, &liwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PGETRI_LABEL " exact inverse info");
        pgetri_assert_vector_eq(a, expected, 4, SCALAPACK_PGETRI_LABEL " exact inverse");
    }

    TEST_CASE(SCALAPACK_PGETRI_LABEL ": singular matrix reports pivot");
    {
        int n = 2;
        int ia = 3;
        int ja = 5;
        int desca[9] = {0};
        int lwork = 2;
        int liwork = 2;
        int info = -123;
        int ipiv[2] = {0, 0};
        int iwork[2] = {0, 0};
        SCALAPACK_PGETRI_TYPE a[4] = {
            SCALAPACK_PGETRI_VALUE(1.0, 0.0), SCALAPACK_PGETRI_VALUE(2.0, 0.0),
            SCALAPACK_PGETRI_VALUE(2.0, 0.0), SCALAPACK_PGETRI_VALUE(4.0, 0.0)
        };
        SCALAPACK_PGETRI_TYPE work[2] = {
            SCALAPACK_PGETRI_VALUE(0.0, 0.0), SCALAPACK_PGETRI_VALUE(0.0, 0.0)
        };

        SCALAPACK_PGETRI_GETRF_CALL(&n, &n, a, &ia, &ja, desca, ipiv, &info);
        ASSERT_EQ_INT(2, info, SCALAPACK_PGETRI_LABEL " singular factorization info");

        info = 0;
        SCALAPACK_PGETRI_CALL(&n, a, &ia, &ja, desca, ipiv, work, &lwork, iwork, &liwork, &info);

        ASSERT_EQ_INT(2, info, SCALAPACK_PGETRI_LABEL " singular inverse info");
    }
}

int main(void) {
    srand(42);
    test_pgetri_basic();
    print_test_summary(SCALAPACK_PGETRI_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
