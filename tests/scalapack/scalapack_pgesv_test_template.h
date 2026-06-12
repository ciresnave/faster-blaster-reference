#ifndef SCALAPACK_PGESV_LABEL
#error SCALAPACK_PGESV_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PGESV_TYPE
#error SCALAPACK_PGESV_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGESV_VALUE
#error SCALAPACK_PGESV_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGESV_ASSERT_EQ
#error SCALAPACK_PGESV_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PGESV_CALL
#error SCALAPACK_PGESV_CALL must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void pgesv_assert_vector_eq(const SCALAPACK_PGESV_TYPE *actual,
                                   const SCALAPACK_PGESV_TYPE *expected,
                                   int length,
                                   const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PGESV_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_pgesv_basic(void) {
    TEST_SUITE(SCALAPACK_PGESV_LABEL " basic");

    TEST_CASE(SCALAPACK_PGESV_LABEL ": n=0 quick return preserves buffers");
    {
        int n = 0;
        int nrhs = 2;
        int ia = 4;
        int ja = 6;
        int ib = 5;
        int jb = 7;
        int desca[9] = {0};
        int descb[9] = {0};
        int ipiv[1] = {7};
        int info = -123;
        SCALAPACK_PGESV_TYPE a[1] = {SCALAPACK_PGESV_VALUE(1.0, -2.0)};
        SCALAPACK_PGESV_TYPE expected_a[1] = {SCALAPACK_PGESV_VALUE(1.0, -2.0)};
        SCALAPACK_PGESV_TYPE b[2] = {
            SCALAPACK_PGESV_VALUE(3.0, 4.0),
            SCALAPACK_PGESV_VALUE(-5.0, 6.0)
        };
        SCALAPACK_PGESV_TYPE expected_b[2] = {
            SCALAPACK_PGESV_VALUE(3.0, 4.0),
            SCALAPACK_PGESV_VALUE(-5.0, 6.0)
        };

        SCALAPACK_PGESV_CALL(&n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PGESV_LABEL " n=0 info");
        ASSERT_EQ_INT(7, ipiv[0], SCALAPACK_PGESV_LABEL " n=0 ipiv preserved");
        pgesv_assert_vector_eq(a, expected_a, 1, SCALAPACK_PGESV_LABEL " n=0 a");
        pgesv_assert_vector_eq(b, expected_b, 2, SCALAPACK_PGESV_LABEL " n=0 b");
    }

    TEST_CASE(SCALAPACK_PGESV_LABEL ": negative n is rejected");
    {
        int n = -1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int ipiv[1] = {5};
        int info = 0;
        SCALAPACK_PGESV_TYPE a[1] = {SCALAPACK_PGESV_VALUE(2.0, 0.0)};
        SCALAPACK_PGESV_TYPE b[1] = {SCALAPACK_PGESV_VALUE(4.0, 0.0)};

        SCALAPACK_PGESV_CALL(&n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(-1, info, SCALAPACK_PGESV_LABEL " negative n info");
        ASSERT_EQ_INT(5, ipiv[0], SCALAPACK_PGESV_LABEL " negative n ipiv preserved");
    }

    TEST_CASE(SCALAPACK_PGESV_LABEL ": negative nrhs is rejected");
    {
        int n = 1;
        int nrhs = -1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int ipiv[1] = {6};
        int info = 0;
        SCALAPACK_PGESV_TYPE a[1] = {SCALAPACK_PGESV_VALUE(3.0, 0.0)};
        SCALAPACK_PGESV_TYPE b[1] = {SCALAPACK_PGESV_VALUE(9.0, 0.0)};

        SCALAPACK_PGESV_CALL(&n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(-2, info, SCALAPACK_PGESV_LABEL " negative nrhs info");
        ASSERT_EQ_INT(6, ipiv[0], SCALAPACK_PGESV_LABEL " negative nrhs ipiv preserved");
    }

    TEST_CASE(SCALAPACK_PGESV_LABEL ": descriptor offsets preserve exact 2x2 solve");
    {
        int n = 2;
        int nrhs = 2;
        int ia = 7;
        int ja = 9;
        int ib = 11;
        int jb = 13;
        int desca[9] = {0};
        int descb[9] = {0};
        int ipiv[2] = {0, 0};
        int info = -123;
        SCALAPACK_PGESV_TYPE a[4] = {
            SCALAPACK_PGESV_VALUE(1.0, 0.0),
            SCALAPACK_PGESV_VALUE(3.0, 0.0),
            SCALAPACK_PGESV_VALUE(2.0, 0.0),
            SCALAPACK_PGESV_VALUE(4.0, 0.0)
        };
        SCALAPACK_PGESV_TYPE expected_a[4] = {
            SCALAPACK_PGESV_VALUE(3.0, 0.0),
            SCALAPACK_PGESV_VALUE(0.333333333333, 0.0),
            SCALAPACK_PGESV_VALUE(4.0, 0.0),
            SCALAPACK_PGESV_VALUE(0.666666666667, 0.0)
        };
        SCALAPACK_PGESV_TYPE b[4] = {
            SCALAPACK_PGESV_VALUE(1.0, 0.0),
            SCALAPACK_PGESV_VALUE(3.0, 0.0),
            SCALAPACK_PGESV_VALUE(0.0, 0.0),
            SCALAPACK_PGESV_VALUE(2.0, 0.0)
        };
        SCALAPACK_PGESV_TYPE expected_b[4] = {
            SCALAPACK_PGESV_VALUE(1.0, 0.0),
            SCALAPACK_PGESV_VALUE(0.0, 0.0),
            SCALAPACK_PGESV_VALUE(2.0, 0.0),
            SCALAPACK_PGESV_VALUE(-1.0, 0.0)
        };

        SCALAPACK_PGESV_CALL(&n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PGESV_LABEL " exact solve info");
        ASSERT_EQ_INT(2, ipiv[0], SCALAPACK_PGESV_LABEL " exact solve pivot 0");
        ASSERT_EQ_INT(2, ipiv[1], SCALAPACK_PGESV_LABEL " exact solve pivot 1");
        pgesv_assert_vector_eq(a, expected_a, 4, SCALAPACK_PGESV_LABEL " exact solve a");
        pgesv_assert_vector_eq(b, expected_b, 4, SCALAPACK_PGESV_LABEL " exact solve b");
    }

    TEST_CASE(SCALAPACK_PGESV_LABEL ": singular matrix reports second pivot");
    {
        int n = 2;
        int nrhs = 1;
        int ia = 3;
        int ja = 5;
        int ib = 7;
        int jb = 9;
        int desca[9] = {0};
        int descb[9] = {0};
        int ipiv[2] = {0, 0};
        int info = 0;
        SCALAPACK_PGESV_TYPE a[4] = {
            SCALAPACK_PGESV_VALUE(1.0, 0.0),
            SCALAPACK_PGESV_VALUE(2.0, 0.0),
            SCALAPACK_PGESV_VALUE(2.0, 0.0),
            SCALAPACK_PGESV_VALUE(4.0, 0.0)
        };
        SCALAPACK_PGESV_TYPE b[2] = {
            SCALAPACK_PGESV_VALUE(1.0, 0.0),
            SCALAPACK_PGESV_VALUE(2.0, 0.0)
        };

        SCALAPACK_PGESV_CALL(&n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(2, info, SCALAPACK_PGESV_LABEL " singular info");
        ASSERT_EQ_INT(2, ipiv[0], SCALAPACK_PGESV_LABEL " singular pivot 0");
    }
}

int main(void) {
    srand(42);
    test_pgesv_basic();
    print_test_summary(SCALAPACK_PGESV_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}