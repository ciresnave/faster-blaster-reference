#ifndef SCALAPACK_PGELS_LABEL
#error SCALAPACK_PGELS_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PGELS_TYPE
#error SCALAPACK_PGELS_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGELS_VALUE
#error SCALAPACK_PGELS_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGELS_ASSERT_EQ
#error SCALAPACK_PGELS_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PGELS_CALL
#error SCALAPACK_PGELS_CALL must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void pgels_assert_vector_eq(const SCALAPACK_PGELS_TYPE *actual,
                                   const SCALAPACK_PGELS_TYPE *expected,
                                   int length,
                                   const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PGELS_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_pgels_basic(void) {
    TEST_SUITE(SCALAPACK_PGELS_LABEL " basic");

    TEST_CASE(SCALAPACK_PGELS_LABEL ": negative m is rejected");
    {
        char trans = 'N';
        int m = -1;
        int n = 0;
        int nrhs = 0;
        int ia = 3;
        int ja = 5;
        int ib = 7;
        int jb = 9;
        int desca[9] = {0};
        int descb[9] = {0};
        int lwork = 1;
        int info = 0;
        SCALAPACK_PGELS_TYPE a[1] = {SCALAPACK_PGELS_VALUE(1.0, 0.0)};
        SCALAPACK_PGELS_TYPE b[1] = {SCALAPACK_PGELS_VALUE(0.0, 0.0)};
        SCALAPACK_PGELS_TYPE work[1] = {SCALAPACK_PGELS_VALUE(0.0, 0.0)};

        SCALAPACK_PGELS_CALL(&trans, &m, &n, &nrhs,
                             a, &ia, &ja, desca,
                             b, &ib, &jb, descb,
                             work, &lwork, &info);

        ASSERT_EQ_INT(info, -2, SCALAPACK_PGELS_LABEL " negative m info");
    }

    TEST_CASE(SCALAPACK_PGELS_LABEL ": zero-size workspace query reports minimum size");
    {
        char trans = 'N';
        int m = 0;
        int n = 0;
        int nrhs = 0;
        int ia = 11;
        int ja = 13;
        int ib = 17;
        int jb = 19;
        int desca[9] = {0};
        int descb[9] = {0};
        int lwork = -1;
        int info = -123;
        SCALAPACK_PGELS_TYPE a[1] = {SCALAPACK_PGELS_VALUE(5.0, 0.0)};
        SCALAPACK_PGELS_TYPE expected_a[1] = {SCALAPACK_PGELS_VALUE(5.0, 0.0)};
        SCALAPACK_PGELS_TYPE b[1] = {SCALAPACK_PGELS_VALUE(7.0, 0.0)};
        SCALAPACK_PGELS_TYPE expected_b[1] = {SCALAPACK_PGELS_VALUE(7.0, 0.0)};
        SCALAPACK_PGELS_TYPE work[1] = {SCALAPACK_PGELS_VALUE(0.0, 0.0)};

        SCALAPACK_PGELS_CALL(&trans, &m, &n, &nrhs,
                             a, &ia, &ja, desca,
                             b, &ib, &jb, descb,
                             work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, SCALAPACK_PGELS_LABEL " workspace query info");
        SCALAPACK_PGELS_ASSERT_EQ(work[0], SCALAPACK_PGELS_VALUE(1.0, 0.0), SCALAPACK_PGELS_LABEL " workspace query size");
        pgels_assert_vector_eq(a, expected_a, 1, SCALAPACK_PGELS_LABEL " workspace query a");
        pgels_assert_vector_eq(b, expected_b, 1, SCALAPACK_PGELS_LABEL " workspace query b");
    }

    TEST_CASE(SCALAPACK_PGELS_LABEL ": descriptor offsets preserve exact 2x2 solve");
    {
        char trans = 'N';
        int m = 2;
        int n = 2;
        int nrhs = 1;
        int ia = 23;
        int ja = 29;
        int ib = 31;
        int jb = 37;
        int desca[9] = {0};
        int descb[9] = {0};
        int lwork = 4;
        int info = -123;
        SCALAPACK_PGELS_TYPE a[4] = {
            SCALAPACK_PGELS_VALUE(2.0, 0.0), SCALAPACK_PGELS_VALUE(0.0, 0.0),
            SCALAPACK_PGELS_VALUE(0.0, 0.0), SCALAPACK_PGELS_VALUE(3.0, 0.0)
        };
        SCALAPACK_PGELS_TYPE b[2] = {
            SCALAPACK_PGELS_VALUE(2.0, 0.0), SCALAPACK_PGELS_VALUE(1.5, 0.0)
        };
        SCALAPACK_PGELS_TYPE expected[2] = {
            SCALAPACK_PGELS_VALUE(1.0, 0.0), SCALAPACK_PGELS_VALUE(0.5, 0.0)
        };
        SCALAPACK_PGELS_TYPE work[4] = {
            SCALAPACK_PGELS_VALUE(0.0, 0.0), SCALAPACK_PGELS_VALUE(0.0, 0.0),
            SCALAPACK_PGELS_VALUE(0.0, 0.0), SCALAPACK_PGELS_VALUE(0.0, 0.0)
        };

        SCALAPACK_PGELS_CALL(&trans, &m, &n, &nrhs,
                             a, &ia, &ja, desca,
                             b, &ib, &jb, descb,
                             work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, SCALAPACK_PGELS_LABEL " exact solve info");
        pgels_assert_vector_eq(b, expected, 2, SCALAPACK_PGELS_LABEL " exact solve");
    }
}

int main(void) {
    srand(42);
    test_pgels_basic();
    print_test_summary(SCALAPACK_PGELS_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}