#ifndef SCALAPACK_PHESV_FN
#error SCALAPACK_PHESV_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PHESV_LABEL
#error SCALAPACK_PHESV_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PHESV_TYPE
#error SCALAPACK_PHESV_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHESV_VALUE
#error SCALAPACK_PHESV_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHESV_ASSERT_EQ
#error SCALAPACK_PHESV_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void phesv_assert_array_close(const SCALAPACK_PHESV_TYPE *actual,
                                     const SCALAPACK_PHESV_TYPE *expected,
                                     int length,
                                     const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PHESV_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_phesv_basic(void) {
    TEST_SUITE(SCALAPACK_PHESV_LABEL " basic");

    TEST_CASE(SCALAPACK_PHESV_LABEL ": n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 1;
        int ia = 7;
        int ja = 9;
        int desca[9] = {91, 92, 93, 94, 95, 96, 97, 98, 99};
        int ib = 11;
        int jb = 13;
        int descb[9] = {81, 82, 83, 84, 85, 86, 87, 88, 89};
        int lwork = 1;
        int info = -123;
        int ipiv[1] = {77};
        SCALAPACK_PHESV_TYPE a[1] = {SCALAPACK_PHESV_VALUE(4.0, -2.0)};
        SCALAPACK_PHESV_TYPE b[1] = {SCALAPACK_PHESV_VALUE(3.0, 4.0)};
        SCALAPACK_PHESV_TYPE work[1] = {SCALAPACK_PHESV_VALUE(-7.0, 1.0)};
        SCALAPACK_PHESV_TYPE expected_a[1] = {SCALAPACK_PHESV_VALUE(4.0, -2.0)};
        SCALAPACK_PHESV_TYPE expected_b[1] = {SCALAPACK_PHESV_VALUE(3.0, 4.0)};

        SCALAPACK_PHESV_FN(&uplo, &n, &nrhs, a, &ia, &ja, desca, ipiv,
                           b, &ib, &jb, descb, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PHESV_LABEL " n=0 info");
        phesv_assert_array_close(a, expected_a, 1, SCALAPACK_PHESV_LABEL " n=0 a");
        phesv_assert_array_close(b, expected_b, 1, SCALAPACK_PHESV_LABEL " n=0 b");
    }

    TEST_CASE(SCALAPACK_PHESV_LABEL ": invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int ib = 1;
        int jb = 1;
        int descb[9] = {0};
        int lwork = 1;
        int info = 0;
        int ipiv[1] = {0};
        SCALAPACK_PHESV_TYPE a[1] = {SCALAPACK_PHESV_VALUE(4.0, 0.0)};
        SCALAPACK_PHESV_TYPE b[1] = {SCALAPACK_PHESV_VALUE(8.0, 4.0)};
        SCALAPACK_PHESV_TYPE work[1] = {SCALAPACK_PHESV_VALUE(0.0, 0.0)};

        SCALAPACK_PHESV_FN(&uplo, &n, &nrhs, a, &ia, &ja, desca, ipiv,
                           b, &ib, &jb, descb, work, &lwork, &info);

        ASSERT_EQ_INT(-1, info, SCALAPACK_PHESV_LABEL " invalid uplo info");
    }

    TEST_CASE(SCALAPACK_PHESV_LABEL ": negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int ib = 1;
        int jb = 1;
        int descb[9] = {0};
        int lwork = 1;
        int info = 0;
        int ipiv[1] = {0};
        SCALAPACK_PHESV_TYPE a[1] = {SCALAPACK_PHESV_VALUE(4.0, 0.0)};
        SCALAPACK_PHESV_TYPE b[1] = {SCALAPACK_PHESV_VALUE(8.0, 4.0)};
        SCALAPACK_PHESV_TYPE work[1] = {SCALAPACK_PHESV_VALUE(0.0, 0.0)};

        SCALAPACK_PHESV_FN(&uplo, &n, &nrhs, a, &ia, &ja, desca, ipiv,
                           b, &ib, &jb, descb, work, &lwork, &info);

        ASSERT_EQ_INT(-2, info, SCALAPACK_PHESV_LABEL " negative n info");
    }

    TEST_CASE(SCALAPACK_PHESV_LABEL ": negative nrhs reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = -1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int ib = 1;
        int jb = 1;
        int descb[9] = {0};
        int lwork = 1;
        int info = 0;
        int ipiv[1] = {0};
        SCALAPACK_PHESV_TYPE a[1] = {SCALAPACK_PHESV_VALUE(4.0, 0.0)};
        SCALAPACK_PHESV_TYPE b[1] = {SCALAPACK_PHESV_VALUE(8.0, 4.0)};
        SCALAPACK_PHESV_TYPE work[1] = {SCALAPACK_PHESV_VALUE(0.0, 0.0)};

        SCALAPACK_PHESV_FN(&uplo, &n, &nrhs, a, &ia, &ja, desca, ipiv,
                           b, &ib, &jb, descb, work, &lwork, &info);

        ASSERT_EQ_INT(-3, info, SCALAPACK_PHESV_LABEL " negative nrhs info");
    }

    TEST_CASE(SCALAPACK_PHESV_LABEL ": workspace query returns recommended size");
    {
        char uplo = 'L';
        int n = 3;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int ib = 1;
        int jb = 1;
        int descb[9] = {0};
        int lwork = -1;
        int info = 0;
        int ipiv[3] = {0, 0, 0};
        SCALAPACK_PHESV_TYPE a[9] = {
            SCALAPACK_PHESV_VALUE(4.0, 0.0), SCALAPACK_PHESV_VALUE(0.0, 0.0), SCALAPACK_PHESV_VALUE(0.0, 0.0),
            SCALAPACK_PHESV_VALUE(0.0, 0.0), SCALAPACK_PHESV_VALUE(5.0, 0.0), SCALAPACK_PHESV_VALUE(0.0, 0.0),
            SCALAPACK_PHESV_VALUE(0.0, 0.0), SCALAPACK_PHESV_VALUE(0.0, 0.0), SCALAPACK_PHESV_VALUE(6.0, 0.0),
        };
        SCALAPACK_PHESV_TYPE b[3] = {
            SCALAPACK_PHESV_VALUE(1.0, 0.0),
            SCALAPACK_PHESV_VALUE(2.0, 0.0),
            SCALAPACK_PHESV_VALUE(3.0, 0.0),
        };
        SCALAPACK_PHESV_TYPE work[1] = {SCALAPACK_PHESV_VALUE(0.0, 0.0)};
        SCALAPACK_PHESV_TYPE expected[1] = {SCALAPACK_PHESV_VALUE(3.0, 0.0)};

        SCALAPACK_PHESV_FN(&uplo, &n, &nrhs, a, &ia, &ja, desca, ipiv,
                           b, &ib, &jb, descb, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PHESV_LABEL " query info");
        phesv_assert_array_close(work, expected, 1, SCALAPACK_PHESV_LABEL " query work");
    }

    TEST_CASE(SCALAPACK_PHESV_LABEL ": descriptor offsets are ignored for 1x1 solve");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        int ia = 42;
        int ja = 24;
        int desca[9] = {71, 72, 73, 74, 75, 76, 77, 78, 79};
        int ib = 17;
        int jb = 19;
        int descb[9] = {61, 62, 63, 64, 65, 66, 67, 68, 69};
        int lwork = 1;
        int info = -1;
        int ipiv[1] = {0};
        SCALAPACK_PHESV_TYPE a[1] = {SCALAPACK_PHESV_VALUE(4.0, 0.0)};
        SCALAPACK_PHESV_TYPE b[1] = {SCALAPACK_PHESV_VALUE(8.0, 4.0)};
        SCALAPACK_PHESV_TYPE work[1] = {SCALAPACK_PHESV_VALUE(0.0, 0.0)};
        SCALAPACK_PHESV_TYPE expected_b[1] = {SCALAPACK_PHESV_VALUE(2.0, 1.0)};

        SCALAPACK_PHESV_FN(&uplo, &n, &nrhs, a, &ia, &ja, desca, ipiv,
                           b, &ib, &jb, descb, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PHESV_LABEL " solve info");
        ASSERT_EQ_INT(1, ipiv[0], SCALAPACK_PHESV_LABEL " pivot index");
        phesv_assert_array_close(b, expected_b, 1, SCALAPACK_PHESV_LABEL " solve");
    }

    TEST_CASE(SCALAPACK_PHESV_LABEL ": zero diagonal reports failure");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int ib = 1;
        int jb = 1;
        int descb[9] = {0};
        int lwork = 1;
        int info = 0;
        int ipiv[1] = {0};
        SCALAPACK_PHESV_TYPE a[1] = {SCALAPACK_PHESV_VALUE(0.0, 0.0)};
        SCALAPACK_PHESV_TYPE b[1] = {SCALAPACK_PHESV_VALUE(7.0, -2.0)};
        SCALAPACK_PHESV_TYPE work[1] = {SCALAPACK_PHESV_VALUE(0.0, 0.0)};
        SCALAPACK_PHESV_TYPE expected_b[1] = {SCALAPACK_PHESV_VALUE(7.0, -2.0)};

        SCALAPACK_PHESV_FN(&uplo, &n, &nrhs, a, &ia, &ja, desca, ipiv,
                           b, &ib, &jb, descb, work, &lwork, &info);

        ASSERT_EQ_INT(1, info, SCALAPACK_PHESV_LABEL " singular info");
        phesv_assert_array_close(b, expected_b, 1, SCALAPACK_PHESV_LABEL " failure rhs");
    }
}

int main(void) {
    srand(42);
    test_phesv_basic();
    print_test_summary(SCALAPACK_PHESV_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}