#ifndef GESV_LABEL
#error GESV_LABEL must be defined before including this template.
#endif

#ifndef GESV_TYPE
#error GESV_TYPE must be defined before including this template.
#endif

#ifndef GESV_VALUE
#error GESV_VALUE must be defined before including this template.
#endif

#ifndef GESV_ASSERT_EQ
#error GESV_ASSERT_EQ must be defined before including this template.
#endif

#ifndef GESV_CALL
#error GESV_CALL must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void gesv_assert_vector_eq(const GESV_TYPE *actual,
                                  const GESV_TYPE *expected,
                                  int length,
                                  const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        GESV_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_gesv_basic(void) {
    TEST_SUITE(GESV_LABEL " basic");

    TEST_CASE(GESV_LABEL ": negative n is rejected");
    {
        int n = -1;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int ipiv[1] = {9};
        int info = 0;
        GESV_TYPE a[1] = {GESV_VALUE(3.0, 0.0)};
        GESV_TYPE b[1] = {GESV_VALUE(4.0, 0.0)};

        GESV_CALL(&n, &nrhs, a, &lda, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(-1, info, GESV_LABEL " negative n info");
        ASSERT_EQ_INT(9, ipiv[0], GESV_LABEL " negative n ipiv preserved");
    }

    TEST_CASE(GESV_LABEL ": negative nrhs is rejected");
    {
        int n = 1;
        int nrhs = -1;
        int lda = 1;
        int ldb = 1;
        int ipiv[1] = {8};
        int info = 0;
        GESV_TYPE a[1] = {GESV_VALUE(5.0, 0.0)};
        GESV_TYPE b[1] = {GESV_VALUE(6.0, 0.0)};

        GESV_CALL(&n, &nrhs, a, &lda, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(-2, info, GESV_LABEL " negative nrhs info");
        ASSERT_EQ_INT(8, ipiv[0], GESV_LABEL " negative nrhs ipiv preserved");
    }

    TEST_CASE(GESV_LABEL ": invalid lda is rejected");
    {
        int n = 2;
        int nrhs = 1;
        int lda = 1;
        int ldb = 2;
        int ipiv[2] = {7, 7};
        int info = 0;
        GESV_TYPE a[2] = {
            GESV_VALUE(1.0, 0.0),
            GESV_VALUE(2.0, 0.0)
        };
        GESV_TYPE b[2] = {
            GESV_VALUE(3.0, 0.0),
            GESV_VALUE(4.0, 0.0)
        };

        GESV_CALL(&n, &nrhs, a, &lda, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(-4, info, GESV_LABEL " invalid lda info");
        ASSERT_EQ_INT(7, ipiv[0], GESV_LABEL " invalid lda ipiv[0] preserved");
        ASSERT_EQ_INT(7, ipiv[1], GESV_LABEL " invalid lda ipiv[1] preserved");
    }

    TEST_CASE(GESV_LABEL ": invalid ldb is rejected");
    {
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 1;
        int ipiv[2] = {6, 6};
        int info = 0;
        GESV_TYPE a[4] = {
            GESV_VALUE(1.0, 0.0),
            GESV_VALUE(3.0, 0.0),
            GESV_VALUE(2.0, 0.0),
            GESV_VALUE(4.0, 0.0)
        };
        GESV_TYPE b[2] = {
            GESV_VALUE(5.0, 0.0),
            GESV_VALUE(11.0, 0.0)
        };

        GESV_CALL(&n, &nrhs, a, &lda, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(-7, info, GESV_LABEL " invalid ldb info");
        ASSERT_EQ_INT(6, ipiv[0], GESV_LABEL " invalid ldb ipiv[0] preserved");
        ASSERT_EQ_INT(6, ipiv[1], GESV_LABEL " invalid ldb ipiv[1] preserved");
    }

    TEST_CASE(GESV_LABEL ": n=0 quick return preserves buffers");
    {
        int n = 0;
        int nrhs = 2;
        int lda = 1;
        int ldb = 1;
        int ipiv[1] = {5};
        int info = -123;
        GESV_TYPE a[1] = {GESV_VALUE(7.0, -2.0)};
        GESV_TYPE expected_a[1] = {GESV_VALUE(7.0, -2.0)};
        GESV_TYPE b[2] = {
            GESV_VALUE(8.0, 1.0),
            GESV_VALUE(-3.0, 4.0)
        };
        GESV_TYPE expected_b[2] = {
            GESV_VALUE(8.0, 1.0),
            GESV_VALUE(-3.0, 4.0)
        };

        GESV_CALL(&n, &nrhs, a, &lda, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, GESV_LABEL " n=0 info");
        ASSERT_EQ_INT(5, ipiv[0], GESV_LABEL " n=0 ipiv preserved");
        gesv_assert_vector_eq(a, expected_a, 1, GESV_LABEL " n=0 a");
        gesv_assert_vector_eq(b, expected_b, 2, GESV_LABEL " n=0 b");
    }

    TEST_CASE(GESV_LABEL ": solves exact 2x2 system with two right-hand sides");
    {
        int n = 2;
        int nrhs = 2;
        int lda = 2;
        int ldb = 2;
        int ipiv[2] = {0, 0};
        int info = -123;
        GESV_TYPE a[4] = {
            GESV_VALUE(1.0, 0.0),
            GESV_VALUE(3.0, 0.0),
            GESV_VALUE(2.0, 0.0),
            GESV_VALUE(4.0, 0.0)
        };
        GESV_TYPE expected_a[4] = {
            GESV_VALUE(3.0, 0.0),
            GESV_VALUE(0.333333333333, 0.0),
            GESV_VALUE(4.0, 0.0),
            GESV_VALUE(0.666666666667, 0.0)
        };
        GESV_TYPE b[4] = {
            GESV_VALUE(1.0, 0.0),
            GESV_VALUE(3.0, 0.0),
            GESV_VALUE(0.0, 0.0),
            GESV_VALUE(2.0, 0.0)
        };
        GESV_TYPE expected_b[4] = {
            GESV_VALUE(1.0, 0.0),
            GESV_VALUE(0.0, 0.0),
            GESV_VALUE(2.0, 0.0),
            GESV_VALUE(-1.0, 0.0)
        };

        GESV_CALL(&n, &nrhs, a, &lda, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, GESV_LABEL " exact solve info");
        ASSERT_EQ_INT(2, ipiv[0], GESV_LABEL " exact solve pivot 0");
        ASSERT_EQ_INT(2, ipiv[1], GESV_LABEL " exact solve pivot 1");
        gesv_assert_vector_eq(a, expected_a, 4, GESV_LABEL " exact solve a");
        gesv_assert_vector_eq(b, expected_b, 4, GESV_LABEL " exact solve b");
    }

    TEST_CASE(GESV_LABEL ": singular matrix reports second pivot");
    {
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        int ipiv[2] = {0, 0};
        int info = 0;
        GESV_TYPE a[4] = {
            GESV_VALUE(1.0, 0.0),
            GESV_VALUE(2.0, 0.0),
            GESV_VALUE(2.0, 0.0),
            GESV_VALUE(4.0, 0.0)
        };
        GESV_TYPE b[2] = {
            GESV_VALUE(1.0, 0.0),
            GESV_VALUE(2.0, 0.0)
        };

        GESV_CALL(&n, &nrhs, a, &lda, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(2, info, GESV_LABEL " singular info");
        ASSERT_EQ_INT(2, ipiv[0], GESV_LABEL " singular pivot 0");
        ASSERT_EQ_INT(2, ipiv[1], GESV_LABEL " singular pivot 1");
    }
}

int main(void) {
    srand(42);
    test_gesv_basic();
    print_test_summary(GESV_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}