#ifndef SCALAPACK_PPSV_LABEL
#error SCALAPACK_PPSV_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PPSV_TYPE
#error SCALAPACK_PPSV_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPSV_VALUE
#error SCALAPACK_PPSV_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPSV_ASSERT_EQ
#error SCALAPACK_PPSV_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PPSV_CALL
#error SCALAPACK_PPSV_CALL must be defined before including this template.
#endif

#ifndef SCALAPACK_PPSV_SOLVE_AP
#error SCALAPACK_PPSV_SOLVE_AP must be defined before including this template.
#endif

#ifndef SCALAPACK_PPSV_SOLVE_B
#error SCALAPACK_PPSV_SOLVE_B must be defined before including this template.
#endif

#ifndef SCALAPACK_PPSV_SOLVE_EXPECTED_B
#error SCALAPACK_PPSV_SOLVE_EXPECTED_B must be defined before including this template.
#endif

#ifndef SCALAPACK_PPSV_MULTI_B
#error SCALAPACK_PPSV_MULTI_B must be defined before including this template.
#endif

#ifndef SCALAPACK_PPSV_MULTI_EXPECTED_B
#error SCALAPACK_PPSV_MULTI_EXPECTED_B must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void pppsv_assert_array_close(const SCALAPACK_PPSV_TYPE *actual, const SCALAPACK_PPSV_TYPE *expected,
                                     int length, const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PPSV_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_pppsv_basic(void) {
    TEST_SUITE(SCALAPACK_PPSV_LABEL " basic");

    TEST_CASE(SCALAPACK_PPSV_LABEL ": n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 2;
        int iap = 7;
        int jap = 9;
        int ib = 11;
        int jb = 13;
        int descap[9] = {91, 92, 93, 94, 95, 96, 97, 98, 99};
        int descb[9] = {81, 82, 83, 84, 85, 86, 87, 88, 89};
        int info = -123;
        SCALAPACK_PPSV_TYPE ap[1] = {SCALAPACK_PPSV_VALUE(4.0, -2.0)};
        SCALAPACK_PPSV_TYPE b[1] = {SCALAPACK_PPSV_VALUE(9.0, 3.0)};
        SCALAPACK_PPSV_TYPE expected_ap[1] = {SCALAPACK_PPSV_VALUE(4.0, -2.0)};
        SCALAPACK_PPSV_TYPE expected_b[1] = {SCALAPACK_PPSV_VALUE(9.0, 3.0)};

        SCALAPACK_PPSV_CALL(&uplo, &n, &nrhs, ap, &iap, &jap, descap, b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PPSV_LABEL " n=0 info");
        pppsv_assert_array_close(ap, expected_ap, 1, SCALAPACK_PPSV_LABEL " n=0 ap");
        pppsv_assert_array_close(b, expected_b, 1, SCALAPACK_PPSV_LABEL " n=0 b");
    }

    TEST_CASE(SCALAPACK_PPSV_LABEL ": invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        int iap = 1;
        int jap = 1;
        int ib = 1;
        int jb = 1;
        int descap[9] = {0};
        int descb[9] = {0};
        int info = 0;
        SCALAPACK_PPSV_TYPE ap[1] = {SCALAPACK_PPSV_VALUE(4.0, 0.0)};
        SCALAPACK_PPSV_TYPE b[1] = {SCALAPACK_PPSV_VALUE(8.0, 0.0)};
        SCALAPACK_PPSV_TYPE expected_b[1] = {SCALAPACK_PPSV_VALUE(8.0, 0.0)};

        SCALAPACK_PPSV_CALL(&uplo, &n, &nrhs, ap, &iap, &jap, descap, b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(-1, info, SCALAPACK_PPSV_LABEL " invalid uplo info");
        pppsv_assert_array_close(b, expected_b, 1, SCALAPACK_PPSV_LABEL " invalid uplo b");
    }

    TEST_CASE(SCALAPACK_PPSV_LABEL ": negative order reports argument error");
    {
        char uplo = 'U';
        int n = -1;
        int nrhs = 1;
        int iap = 1;
        int jap = 1;
        int ib = 1;
        int jb = 1;
        int descap[9] = {0};
        int descb[9] = {0};
        int info = 0;
        SCALAPACK_PPSV_TYPE ap[1] = {SCALAPACK_PPSV_VALUE(4.0, 0.0)};
        SCALAPACK_PPSV_TYPE b[1] = {SCALAPACK_PPSV_VALUE(8.0, 0.0)};

        SCALAPACK_PPSV_CALL(&uplo, &n, &nrhs, ap, &iap, &jap, descap, b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(-2, info, SCALAPACK_PPSV_LABEL " negative n info");
    }

    TEST_CASE(SCALAPACK_PPSV_LABEL ": negative nrhs reports argument error");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = -1;
        int iap = 1;
        int jap = 1;
        int ib = 1;
        int jb = 1;
        int descap[9] = {0};
        int descb[9] = {0};
        int info = 0;
        SCALAPACK_PPSV_TYPE ap[1] = {SCALAPACK_PPSV_VALUE(4.0, 0.0)};
        SCALAPACK_PPSV_TYPE b[1] = {SCALAPACK_PPSV_VALUE(8.0, 0.0)};

        SCALAPACK_PPSV_CALL(&uplo, &n, &nrhs, ap, &iap, &jap, descap, b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(-3, info, SCALAPACK_PPSV_LABEL " negative nrhs info");
    }

    TEST_CASE(SCALAPACK_PPSV_LABEL ": descriptor offsets are ignored for packed 2x2 solve");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int iap = 21;
        int jap = 23;
        int ib = 25;
        int jb = 27;
        int descap[9] = {61, 62, 63, 64, 65, 66, 67, 68, 69};
        int descb[9] = {71, 72, 73, 74, 75, 76, 77, 78, 79};
        int info = -1;
        SCALAPACK_PPSV_TYPE ap[3] = {SCALAPACK_PPSV_SOLVE_AP};
        SCALAPACK_PPSV_TYPE b[2] = {SCALAPACK_PPSV_SOLVE_B};
        SCALAPACK_PPSV_TYPE expected_b[2] = {SCALAPACK_PPSV_SOLVE_EXPECTED_B};

        SCALAPACK_PPSV_CALL(&uplo, &n, &nrhs, ap, &iap, &jap, descap, b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PPSV_LABEL " descriptor-offset info");
        pppsv_assert_array_close(b, expected_b, 2, SCALAPACK_PPSV_LABEL " descriptor-offset solution");
    }

    TEST_CASE(SCALAPACK_PPSV_LABEL ": non-positive pivot reports failure and preserves RHS");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int iap = 1;
        int jap = 1;
        int ib = 1;
        int jb = 1;
        int descap[9] = {0};
        int descb[9] = {0};
        int info = -1;
        SCALAPACK_PPSV_TYPE ap[3] = {
            SCALAPACK_PPSV_VALUE(1.0, 0.0),
            SCALAPACK_PPSV_VALUE(2.0, 0.0),
            SCALAPACK_PPSV_VALUE(1.0, 0.0),
        };
        SCALAPACK_PPSV_TYPE b[2] = {
            SCALAPACK_PPSV_VALUE(7.0, -2.0),
            SCALAPACK_PPSV_VALUE(3.0, 1.0),
        };
        SCALAPACK_PPSV_TYPE expected_b[2] = {
            SCALAPACK_PPSV_VALUE(7.0, -2.0),
            SCALAPACK_PPSV_VALUE(3.0, 1.0),
        };

        SCALAPACK_PPSV_CALL(&uplo, &n, &nrhs, ap, &iap, &jap, descap, b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(2, info, SCALAPACK_PPSV_LABEL " non-positive pivot info");
        pppsv_assert_array_close(b, expected_b, 2, SCALAPACK_PPSV_LABEL " non-positive pivot rhs");
    }

    TEST_CASE(SCALAPACK_PPSV_LABEL ": multiple right-hand sides solve exact packed system");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 2;
        int iap = 1;
        int jap = 1;
        int ib = 1;
        int jb = 1;
        int descap[9] = {0};
        int descb[9] = {0};
        int info = -1;
        SCALAPACK_PPSV_TYPE ap[3] = {SCALAPACK_PPSV_SOLVE_AP};
        SCALAPACK_PPSV_TYPE b[4] = {SCALAPACK_PPSV_MULTI_B};
        SCALAPACK_PPSV_TYPE expected_b[4] = {SCALAPACK_PPSV_MULTI_EXPECTED_B};

        SCALAPACK_PPSV_CALL(&uplo, &n, &nrhs, ap, &iap, &jap, descap, b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PPSV_LABEL " multi-rhs info");
        pppsv_assert_array_close(b, expected_b, 4, SCALAPACK_PPSV_LABEL " multi-rhs solution");
    }
}

int main(void) {
    srand(42);
    test_pppsv_basic();
    print_test_summary(SCALAPACK_PPSV_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
