#ifndef GELS_LABEL
#error GELS_LABEL must be defined before including this template.
#endif

#ifndef GELS_TYPE
#error GELS_TYPE must be defined before including this template.
#endif

#ifndef GELS_VALUE
#error GELS_VALUE must be defined before including this template.
#endif

#ifndef GELS_ASSERT_EQ
#error GELS_ASSERT_EQ must be defined before including this template.
#endif

#ifndef GELS_CALL
#error GELS_CALL must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void gels_assert_vector_eq(const GELS_TYPE *actual,
                                  const GELS_TYPE *expected,
                                  int length,
                                  const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        GELS_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_gels_basic(void) {
    TEST_SUITE(GELS_LABEL " basic");

    TEST_CASE(GELS_LABEL ": invalid trans is rejected");
    {
        char trans = 'X';
        int m = 1;
        int n = 1;
        int nrhs = 0;
        int lda = 1;
        int ldb = 1;
        int lwork = 1;
        int info = 0;
        GELS_TYPE a[1] = {GELS_VALUE(1.0, 0.0)};
        GELS_TYPE b[1] = {GELS_VALUE(0.0, 0.0)};
        GELS_TYPE work[1] = {GELS_VALUE(0.0, 0.0)};

        GELS_CALL(&trans, &m, &n, &nrhs, a, &lda, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(info, -1, GELS_LABEL " invalid trans info");
    }

    TEST_CASE(GELS_LABEL ": negative m is rejected");
    {
        char trans = 'N';
        int m = -1;
        int n = 0;
        int nrhs = 0;
        int lda = 1;
        int ldb = 1;
        int lwork = 1;
        int info = 0;
        GELS_TYPE a[1] = {GELS_VALUE(1.0, 0.0)};
        GELS_TYPE b[1] = {GELS_VALUE(0.0, 0.0)};
        GELS_TYPE work[1] = {GELS_VALUE(0.0, 0.0)};

        GELS_CALL(&trans, &m, &n, &nrhs, a, &lda, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(info, -2, GELS_LABEL " negative m info");
    }

    TEST_CASE(GELS_LABEL ": short lda is rejected");
    {
        char trans = 'N';
        int m = 2;
        int n = 2;
        int nrhs = 1;
        int lda = 1;
        int ldb = 2;
        int lwork = 4;
        int info = 0;
        GELS_TYPE a[4] = {
            GELS_VALUE(1.0, 0.0), GELS_VALUE(0.0, 0.0),
            GELS_VALUE(0.0, 0.0), GELS_VALUE(1.0, 0.0)
        };
        GELS_TYPE b[2] = {GELS_VALUE(1.0, 0.0), GELS_VALUE(1.0, 0.0)};
        GELS_TYPE work[4] = {
            GELS_VALUE(0.0, 0.0), GELS_VALUE(0.0, 0.0),
            GELS_VALUE(0.0, 0.0), GELS_VALUE(0.0, 0.0)
        };

        GELS_CALL(&trans, &m, &n, &nrhs, a, &lda, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(info, -6, GELS_LABEL " short lda info");
    }

    TEST_CASE(GELS_LABEL ": short ldb is rejected");
    {
        char trans = 'N';
        int m = 2;
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 1;
        int lwork = 4;
        int info = 0;
        GELS_TYPE a[4] = {
            GELS_VALUE(1.0, 0.0), GELS_VALUE(0.0, 0.0),
            GELS_VALUE(0.0, 0.0), GELS_VALUE(1.0, 0.0)
        };
        GELS_TYPE b[2] = {GELS_VALUE(1.0, 0.0), GELS_VALUE(1.0, 0.0)};
        GELS_TYPE work[4] = {
            GELS_VALUE(0.0, 0.0), GELS_VALUE(0.0, 0.0),
            GELS_VALUE(0.0, 0.0), GELS_VALUE(0.0, 0.0)
        };

        GELS_CALL(&trans, &m, &n, &nrhs, a, &lda, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(info, -8, GELS_LABEL " short ldb info");
    }

    TEST_CASE(GELS_LABEL ": workspace query reports minimum size");
    {
        char trans = 'N';
        int m = 2;
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        int lwork = -1;
        int info = -123;
        GELS_TYPE a[4] = {
            GELS_VALUE(1.0, 0.0), GELS_VALUE(0.0, 0.0),
            GELS_VALUE(0.0, 0.0), GELS_VALUE(1.0, 0.0)
        };
        GELS_TYPE b[2] = {GELS_VALUE(1.0, 0.0), GELS_VALUE(1.0, 0.0)};
        GELS_TYPE work[1] = {GELS_VALUE(0.0, 0.0)};

        GELS_CALL(&trans, &m, &n, &nrhs, a, &lda, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, GELS_LABEL " workspace query info");
        GELS_ASSERT_EQ(work[0], GELS_VALUE(4.0, 0.0), GELS_LABEL " workspace query size");
    }

    TEST_CASE(GELS_LABEL ": exact 2x2 solve stores solution in B");
    {
        char trans = 'N';
        int m = 2;
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        int lwork = 4;
        int info = -123;
        GELS_TYPE a[4] = {
            GELS_VALUE(2.0, 0.0), GELS_VALUE(0.0, 0.0),
            GELS_VALUE(0.0, 0.0), GELS_VALUE(3.0, 0.0)
        };
        GELS_TYPE b[2] = {
            GELS_VALUE(2.0, 0.0), GELS_VALUE(1.5, 0.0)
        };
        GELS_TYPE expected[2] = {
            GELS_VALUE(1.0, 0.0), GELS_VALUE(0.5, 0.0)
        };
        GELS_TYPE work[4] = {
            GELS_VALUE(0.0, 0.0), GELS_VALUE(0.0, 0.0),
            GELS_VALUE(0.0, 0.0), GELS_VALUE(0.0, 0.0)
        };

        GELS_CALL(&trans, &m, &n, &nrhs, a, &lda, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, GELS_LABEL " exact solve info");
        gels_assert_vector_eq(b, expected, 2, GELS_LABEL " exact solve");
    }
}

int main(void) {
    srand(42);
    test_gels_basic();
    print_test_summary(GELS_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}