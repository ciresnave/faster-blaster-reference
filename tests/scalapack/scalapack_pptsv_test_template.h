#ifndef SCALAPACK_PTSV_LABEL
#error SCALAPACK_PTSV_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PTSV_REAL_TYPE
#error SCALAPACK_PTSV_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PTSV_TYPE
#error SCALAPACK_PTSV_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PTSV_VALUE
#error SCALAPACK_PTSV_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PTSV_REAL_VALUE
#error SCALAPACK_PTSV_REAL_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PTSV_ASSERT_EQ
#error SCALAPACK_PTSV_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PTSV_CALL
#error SCALAPACK_PTSV_CALL must be defined before including this template.
#endif

#ifndef SCALAPACK_PTSV_SOLVE_D
#error SCALAPACK_PTSV_SOLVE_D must be defined before including this template.
#endif

#ifndef SCALAPACK_PTSV_SOLVE_E
#error SCALAPACK_PTSV_SOLVE_E must be defined before including this template.
#endif

#ifndef SCALAPACK_PTSV_SOLVE_B
#error SCALAPACK_PTSV_SOLVE_B must be defined before including this template.
#endif

#ifndef SCALAPACK_PTSV_SOLVE_EXPECTED_B
#error SCALAPACK_PTSV_SOLVE_EXPECTED_B must be defined before including this template.
#endif

#ifndef SCALAPACK_PTSV_MULTI_B
#error SCALAPACK_PTSV_MULTI_B must be defined before including this template.
#endif

#ifndef SCALAPACK_PTSV_MULTI_EXPECTED_B
#error SCALAPACK_PTSV_MULTI_EXPECTED_B must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void ptsv_assert_array_close(const SCALAPACK_PTSV_TYPE *actual, const SCALAPACK_PTSV_TYPE *expected,
                                    int length, const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PTSV_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_ptsv_basic(void) {
    TEST_SUITE(SCALAPACK_PTSV_LABEL " basic");

    TEST_CASE(SCALAPACK_PTSV_LABEL ": n=0 quick-return preserves guards");
    {
        int n = 0;
        int nrhs = 2;
        int je = 5;
        int ib = 7;
        int jb = 9;
        int lwork = 0;
        int descb[9] = {81, 82, 83, 84, 85, 86, 87, 88, 89};
        int info = -123;
        SCALAPACK_PTSV_REAL_TYPE d[1] = {SCALAPACK_PTSV_REAL_VALUE(4.0)};
        SCALAPACK_PTSV_TYPE e[1] = {SCALAPACK_PTSV_VALUE(2.0, -1.0)};
        SCALAPACK_PTSV_TYPE b[1] = {SCALAPACK_PTSV_VALUE(9.0, 3.0)};
        SCALAPACK_PTSV_REAL_TYPE expected_d[1] = {SCALAPACK_PTSV_REAL_VALUE(4.0)};
        SCALAPACK_PTSV_TYPE expected_e[1] = {SCALAPACK_PTSV_VALUE(2.0, -1.0)};
        SCALAPACK_PTSV_TYPE expected_b[1] = {SCALAPACK_PTSV_VALUE(9.0, 3.0)};
        SCALAPACK_PTSV_TYPE work[1] = {SCALAPACK_PTSV_VALUE(0.0, 0.0)};

        SCALAPACK_PTSV_CALL(&n, &nrhs, d, e, &je, b, &ib, &jb, descb, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PTSV_LABEL " n=0 info");
        ASSERT_EQ_DBL((double)d[0], (double)expected_d[0], 0.0, SCALAPACK_PTSV_LABEL " n=0 d[0]");
        ptsv_assert_array_close(e, expected_e, 1, SCALAPACK_PTSV_LABEL " n=0 e");
        ptsv_assert_array_close(b, expected_b, 1, SCALAPACK_PTSV_LABEL " n=0 b");
    }

    TEST_CASE(SCALAPACK_PTSV_LABEL ": negative order reports argument error");
    {
        int n = -1;
        int nrhs = 1;
        int je = 1;
        int ib = 1;
        int jb = 1;
        int lwork = 0;
        int descb[9] = {0};
        int info = 0;
        SCALAPACK_PTSV_REAL_TYPE d[1] = {SCALAPACK_PTSV_REAL_VALUE(4.0)};
        SCALAPACK_PTSV_TYPE e[1] = {SCALAPACK_PTSV_VALUE(1.0, 0.0)};
        SCALAPACK_PTSV_TYPE b[1] = {SCALAPACK_PTSV_VALUE(8.0, 0.0)};
        SCALAPACK_PTSV_TYPE expected_b[1] = {SCALAPACK_PTSV_VALUE(8.0, 0.0)};
        SCALAPACK_PTSV_TYPE work[1] = {SCALAPACK_PTSV_VALUE(0.0, 0.0)};

        SCALAPACK_PTSV_CALL(&n, &nrhs, d, e, &je, b, &ib, &jb, descb, work, &lwork, &info);

        ASSERT_EQ_INT(-1, info, SCALAPACK_PTSV_LABEL " negative n info");
        ptsv_assert_array_close(b, expected_b, 1, SCALAPACK_PTSV_LABEL " negative n b");
    }

    TEST_CASE(SCALAPACK_PTSV_LABEL ": negative nrhs reports argument error");
    {
        int n = 1;
        int nrhs = -1;
        int je = 1;
        int ib = 1;
        int jb = 1;
        int lwork = 0;
        int descb[9] = {0};
        int info = 0;
        SCALAPACK_PTSV_REAL_TYPE d[1] = {SCALAPACK_PTSV_REAL_VALUE(4.0)};
        SCALAPACK_PTSV_TYPE e[1] = {SCALAPACK_PTSV_VALUE(1.0, 0.0)};
        SCALAPACK_PTSV_TYPE b[1] = {SCALAPACK_PTSV_VALUE(8.0, 0.0)};
        SCALAPACK_PTSV_TYPE expected_b[1] = {SCALAPACK_PTSV_VALUE(8.0, 0.0)};
        SCALAPACK_PTSV_TYPE work[1] = {SCALAPACK_PTSV_VALUE(0.0, 0.0)};

        SCALAPACK_PTSV_CALL(&n, &nrhs, d, e, &je, b, &ib, &jb, descb, work, &lwork, &info);

        ASSERT_EQ_INT(-2, info, SCALAPACK_PTSV_LABEL " negative nrhs info");
        ptsv_assert_array_close(b, expected_b, 1, SCALAPACK_PTSV_LABEL " negative nrhs b");
    }

    TEST_CASE(SCALAPACK_PTSV_LABEL ": descriptor offsets are ignored for 2x2 solve");
    {
        int n = 2;
        int nrhs = 1;
        int je = 21;
        int ib = 23;
        int jb = 25;
        int lwork = 0;
        int descb[9] = {61, 62, 63, 64, 65, 66, 67, 68, 69};
        int info = -1;
        SCALAPACK_PTSV_REAL_TYPE d[2] = {SCALAPACK_PTSV_SOLVE_D};
        SCALAPACK_PTSV_TYPE e[1] = {SCALAPACK_PTSV_SOLVE_E};
        SCALAPACK_PTSV_TYPE b[2] = {SCALAPACK_PTSV_SOLVE_B};
        SCALAPACK_PTSV_TYPE expected_b[2] = {SCALAPACK_PTSV_SOLVE_EXPECTED_B};
        SCALAPACK_PTSV_TYPE work[1] = {SCALAPACK_PTSV_VALUE(0.0, 0.0)};

        SCALAPACK_PTSV_CALL(&n, &nrhs, d, e, &je, b, &ib, &jb, descb, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PTSV_LABEL " descriptor-offset info");
        ptsv_assert_array_close(b, expected_b, 2, SCALAPACK_PTSV_LABEL " descriptor-offset solution");
    }

    TEST_CASE(SCALAPACK_PTSV_LABEL ": non-positive pivot reports failure and preserves RHS");
    {
        int n = 2;
        int nrhs = 1;
        int je = 1;
        int ib = 1;
        int jb = 1;
        int lwork = 0;
        int descb[9] = {0};
        int info = -1;
        SCALAPACK_PTSV_REAL_TYPE d[2] = {
            SCALAPACK_PTSV_REAL_VALUE(1.0),
            SCALAPACK_PTSV_REAL_VALUE(1.0),
        };
        SCALAPACK_PTSV_TYPE e[1] = {SCALAPACK_PTSV_VALUE(2.0, 0.0)};
        SCALAPACK_PTSV_TYPE b[2] = {
            SCALAPACK_PTSV_VALUE(7.0, -2.0),
            SCALAPACK_PTSV_VALUE(3.0, 1.0),
        };
        SCALAPACK_PTSV_TYPE expected_b[2] = {
            SCALAPACK_PTSV_VALUE(7.0, -2.0),
            SCALAPACK_PTSV_VALUE(3.0, 1.0),
        };
        SCALAPACK_PTSV_TYPE work[1] = {SCALAPACK_PTSV_VALUE(0.0, 0.0)};

        SCALAPACK_PTSV_CALL(&n, &nrhs, d, e, &je, b, &ib, &jb, descb, work, &lwork, &info);

        ASSERT_EQ_INT(2, info, SCALAPACK_PTSV_LABEL " failure info");
        ptsv_assert_array_close(b, expected_b, 2, SCALAPACK_PTSV_LABEL " failure rhs");
    }

    TEST_CASE(SCALAPACK_PTSV_LABEL ": multiple right-hand sides solve exact system");
    {
        int n = 2;
        int nrhs = 2;
        int je = 1;
        int ib = 1;
        int jb = 1;
        int lwork = 0;
        int descb[9] = {0};
        int info = -1;
        SCALAPACK_PTSV_REAL_TYPE d[2] = {SCALAPACK_PTSV_SOLVE_D};
        SCALAPACK_PTSV_TYPE e[1] = {SCALAPACK_PTSV_SOLVE_E};
        SCALAPACK_PTSV_TYPE b[4] = {SCALAPACK_PTSV_MULTI_B};
        SCALAPACK_PTSV_TYPE expected_b[4] = {SCALAPACK_PTSV_MULTI_EXPECTED_B};
        SCALAPACK_PTSV_TYPE work[1] = {SCALAPACK_PTSV_VALUE(0.0, 0.0)};

        SCALAPACK_PTSV_CALL(&n, &nrhs, d, e, &je, b, &ib, &jb, descb, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PTSV_LABEL " multi-rhs info");
        ptsv_assert_array_close(b, expected_b, 4, SCALAPACK_PTSV_LABEL " multi-rhs solution");
    }
}

int main(void) {
    srand(42);
    test_ptsv_basic();
    print_test_summary(SCALAPACK_PTSV_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
