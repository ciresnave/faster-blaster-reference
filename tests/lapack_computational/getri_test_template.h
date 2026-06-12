#ifndef GETRI_LABEL
#error GETRI_LABEL must be defined before including this template.
#endif

#ifndef GETRI_TYPE
#error GETRI_TYPE must be defined before including this template.
#endif

#ifndef GETRI_VALUE
#error GETRI_VALUE must be defined before including this template.
#endif

#ifndef GETRI_ASSERT_EQ
#error GETRI_ASSERT_EQ must be defined before including this template.
#endif

#ifndef GETRI_GETRF_CALL
#error GETRI_GETRF_CALL must be defined before including this template.
#endif

#ifndef GETRI_GETRI_CALL
#error GETRI_GETRI_CALL must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void getri_assert_vector_eq(const GETRI_TYPE *actual,
                                   const GETRI_TYPE *expected,
                                   int length,
                                   const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        GETRI_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_getri_basic(void) {
    TEST_SUITE(GETRI_LABEL " basic");

    TEST_CASE(GETRI_LABEL ": n=0 quick return preserves buffers");
    {
        int n = 0;
        int lda = 1;
        int lwork = 1;
        int info = -123;
        int ipiv[1] = {7};
        GETRI_TYPE a[1] = {GETRI_VALUE(5.0, -1.0)};
        GETRI_TYPE expected_a[1] = {GETRI_VALUE(5.0, -1.0)};
        GETRI_TYPE work[1] = {GETRI_VALUE(9.0, 0.0)};

        GETRI_GETRI_CALL(&n, a, &lda, ipiv, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, GETRI_LABEL " n=0 info");
        GETRI_ASSERT_EQ(work[0], GETRI_VALUE(1.0, 0.0), GETRI_LABEL " n=0 work query value");
        ASSERT_EQ_INT(7, ipiv[0], GETRI_LABEL " n=0 pivot preserved");
        getri_assert_vector_eq(a, expected_a, 1, GETRI_LABEL " n=0 a");
    }

    TEST_CASE(GETRI_LABEL ": negative n is rejected");
    {
        int n = -1;
        int lda = 1;
        int lwork = 1;
        int info = 0;
        int ipiv[1] = {1};
        GETRI_TYPE a[1] = {GETRI_VALUE(1.0, 0.0)};
        GETRI_TYPE work[1] = {GETRI_VALUE(0.0, 0.0)};

        GETRI_GETRI_CALL(&n, a, &lda, ipiv, work, &lwork, &info);

        ASSERT_EQ_INT(-1, info, GETRI_LABEL " negative n info");
    }

    TEST_CASE(GETRI_LABEL ": short lda is rejected");
    {
        int n = 2;
        int lda = 1;
        int lwork = 2;
        int info = 0;
        int ipiv[2] = {1, 2};
        GETRI_TYPE a[4] = {
            GETRI_VALUE(1.0, 0.0), GETRI_VALUE(0.0, 0.0),
            GETRI_VALUE(0.0, 0.0), GETRI_VALUE(1.0, 0.0)
        };
        GETRI_TYPE work[2] = {GETRI_VALUE(0.0, 0.0), GETRI_VALUE(0.0, 0.0)};

        GETRI_GETRI_CALL(&n, a, &lda, ipiv, work, &lwork, &info);

        ASSERT_EQ_INT(-3, info, GETRI_LABEL " short lda info");
    }

    TEST_CASE(GETRI_LABEL ": short work is rejected");
    {
        int n = 2;
        int lda = 2;
        int lwork = 1;
        int info = 0;
        int ipiv[2] = {1, 2};
        GETRI_TYPE a[4] = {
            GETRI_VALUE(1.0, 0.0), GETRI_VALUE(0.0, 0.0),
            GETRI_VALUE(0.0, 0.0), GETRI_VALUE(1.0, 0.0)
        };
        GETRI_TYPE work[1] = {GETRI_VALUE(0.0, 0.0)};

        GETRI_GETRI_CALL(&n, a, &lda, ipiv, work, &lwork, &info);

        ASSERT_EQ_INT(-6, info, GETRI_LABEL " short work info");
    }

    TEST_CASE(GETRI_LABEL ": workspace query reports minimum size");
    {
        int n = 2;
        int lda = 2;
        int lwork = -1;
        int info = -123;
        int ipiv[2] = {1, 2};
        GETRI_TYPE a[4] = {
            GETRI_VALUE(1.0, 0.0), GETRI_VALUE(0.0, 0.0),
            GETRI_VALUE(0.0, 0.0), GETRI_VALUE(1.0, 0.0)
        };
        GETRI_TYPE work[1] = {GETRI_VALUE(0.0, 0.0)};

        GETRI_GETRI_CALL(&n, a, &lda, ipiv, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, GETRI_LABEL " workspace query info");
        GETRI_ASSERT_EQ(work[0], GETRI_VALUE(2.0, 0.0), GETRI_LABEL " workspace query size");
    }

    TEST_CASE(GETRI_LABEL ": exact inverse for pivoted 2x2 factorization");
    {
        int n = 2;
        int lda = 2;
        int lwork = 2;
        int info = -123;
        int ipiv[2] = {0, 0};
        GETRI_TYPE a[4] = {
            GETRI_VALUE(1.0, 0.0), GETRI_VALUE(3.0, 0.0),
            GETRI_VALUE(2.0, 0.0), GETRI_VALUE(4.0, 0.0)
        };
        GETRI_TYPE expected[4] = {
            GETRI_VALUE(-2.0, 0.0), GETRI_VALUE(1.5, 0.0),
            GETRI_VALUE(1.0, 0.0), GETRI_VALUE(-0.5, 0.0)
        };
        GETRI_TYPE work[2] = {GETRI_VALUE(0.0, 0.0), GETRI_VALUE(0.0, 0.0)};

        GETRI_GETRF_CALL(&n, &n, a, &lda, ipiv, &info);
        ASSERT_EQ_INT(0, info, GETRI_LABEL " factorization info");

        GETRI_GETRI_CALL(&n, a, &lda, ipiv, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, GETRI_LABEL " exact inverse info");
        getri_assert_vector_eq(a, expected, 4, GETRI_LABEL " exact inverse");
    }

    TEST_CASE(GETRI_LABEL ": singular factorization reports pivot");
    {
        int n = 2;
        int lda = 2;
        int lwork = 2;
        int info = -123;
        int ipiv[2] = {0, 0};
        GETRI_TYPE a[4] = {
            GETRI_VALUE(1.0, 0.0), GETRI_VALUE(2.0, 0.0),
            GETRI_VALUE(2.0, 0.0), GETRI_VALUE(4.0, 0.0)
        };
        GETRI_TYPE work[2] = {GETRI_VALUE(0.0, 0.0), GETRI_VALUE(0.0, 0.0)};

        GETRI_GETRF_CALL(&n, &n, a, &lda, ipiv, &info);
        ASSERT_EQ_INT(2, info, GETRI_LABEL " singular factorization info");

        info = 0;
        GETRI_GETRI_CALL(&n, a, &lda, ipiv, work, &lwork, &info);

        ASSERT_EQ_INT(2, info, GETRI_LABEL " singular inverse info");
    }
}

int main(void) {
    srand(42);
    test_getri_basic();
    print_test_summary(GETRI_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
