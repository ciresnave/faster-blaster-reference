#ifndef SCALAPACK_PSYTRS_FN
#error SCALAPACK_PSYTRS_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYTRS_LABEL
#error SCALAPACK_PSYTRS_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYTRS_TYPE
#error SCALAPACK_PSYTRS_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYTRS_VALUE
#error SCALAPACK_PSYTRS_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYTRS_ASSERT_EQ
#error SCALAPACK_PSYTRS_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void psytrs_assert_array_close(const SCALAPACK_PSYTRS_TYPE *actual,
                                      const SCALAPACK_PSYTRS_TYPE *expected,
                                      int length,
                                      const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PSYTRS_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_psytrs_basic(void) {
    TEST_SUITE(SCALAPACK_PSYTRS_LABEL " basic");

    TEST_CASE(SCALAPACK_PSYTRS_LABEL ": n=0 quick-return preserves guards");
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
        int info = -123;
        int ipiv[1] = {1};
        SCALAPACK_PSYTRS_TYPE a[1] = {SCALAPACK_PSYTRS_VALUE(4.0, -2.0)};
        SCALAPACK_PSYTRS_TYPE b[1] = {SCALAPACK_PSYTRS_VALUE(3.0, 4.0)};
        SCALAPACK_PSYTRS_TYPE expected_a[1] = {SCALAPACK_PSYTRS_VALUE(4.0, -2.0)};
        SCALAPACK_PSYTRS_TYPE expected_b[1] = {SCALAPACK_PSYTRS_VALUE(3.0, 4.0)};

        SCALAPACK_PSYTRS_FN(&uplo, &n, &nrhs, a, &ia, &ja, desca, ipiv,
                            b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(info, 0, SCALAPACK_PSYTRS_LABEL " n=0 info");
        psytrs_assert_array_close(a, expected_a, 1, SCALAPACK_PSYTRS_LABEL " n=0 a");
        psytrs_assert_array_close(b, expected_b, 1, SCALAPACK_PSYTRS_LABEL " n=0 b");
    }

    TEST_CASE(SCALAPACK_PSYTRS_LABEL ": invalid uplo reports argument error");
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
        int info = 0;
        int ipiv[1] = {1};
        SCALAPACK_PSYTRS_TYPE a[1] = {SCALAPACK_PSYTRS_VALUE(4.0, 0.0)};
        SCALAPACK_PSYTRS_TYPE b[1] = {SCALAPACK_PSYTRS_VALUE(8.0, 4.0)};

        SCALAPACK_PSYTRS_FN(&uplo, &n, &nrhs, a, &ia, &ja, desca, ipiv,
                            b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(info, -1, SCALAPACK_PSYTRS_LABEL " invalid uplo info");
    }

    TEST_CASE(SCALAPACK_PSYTRS_LABEL ": negative order reports argument error");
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
        int info = 0;
        int ipiv[1] = {1};
        SCALAPACK_PSYTRS_TYPE a[1] = {SCALAPACK_PSYTRS_VALUE(4.0, 0.0)};
        SCALAPACK_PSYTRS_TYPE b[1] = {SCALAPACK_PSYTRS_VALUE(8.0, 4.0)};

        SCALAPACK_PSYTRS_FN(&uplo, &n, &nrhs, a, &ia, &ja, desca, ipiv,
                            b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(info, -2, SCALAPACK_PSYTRS_LABEL " negative n info");
    }

    TEST_CASE(SCALAPACK_PSYTRS_LABEL ": negative nrhs reports argument error");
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
        int info = 0;
        int ipiv[1] = {1};
        SCALAPACK_PSYTRS_TYPE a[1] = {SCALAPACK_PSYTRS_VALUE(4.0, 0.0)};
        SCALAPACK_PSYTRS_TYPE b[1] = {SCALAPACK_PSYTRS_VALUE(8.0, 4.0)};

        SCALAPACK_PSYTRS_FN(&uplo, &n, &nrhs, a, &ia, &ja, desca, ipiv,
                            b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(info, -3, SCALAPACK_PSYTRS_LABEL " negative nrhs info");
    }

    TEST_CASE(SCALAPACK_PSYTRS_LABEL ": descriptor offsets are ignored for 1x1 solve");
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
        int info = -1;
        int ipiv[1] = {1};
        SCALAPACK_PSYTRS_TYPE a[1] = {SCALAPACK_PSYTRS_VALUE(4.0, 0.0)};
        SCALAPACK_PSYTRS_TYPE b[1] = {SCALAPACK_PSYTRS_VALUE(8.0, 4.0)};
        SCALAPACK_PSYTRS_TYPE expected_b[1] = {SCALAPACK_PSYTRS_VALUE(2.0, 1.0)};

        SCALAPACK_PSYTRS_FN(&uplo, &n, &nrhs, a, &ia, &ja, desca, ipiv,
                            b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(info, 0, SCALAPACK_PSYTRS_LABEL " solve info");
        psytrs_assert_array_close(b, expected_b, 1, SCALAPACK_PSYTRS_LABEL " solve");
    }

    TEST_CASE(SCALAPACK_PSYTRS_LABEL ": zero diagonal reports failure");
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
        int info = 0;
        int ipiv[1] = {1};
        SCALAPACK_PSYTRS_TYPE a[1] = {SCALAPACK_PSYTRS_VALUE(0.0, 0.0)};
        SCALAPACK_PSYTRS_TYPE b[1] = {SCALAPACK_PSYTRS_VALUE(7.0, -2.0)};
        SCALAPACK_PSYTRS_TYPE expected_b[1] = {SCALAPACK_PSYTRS_VALUE(7.0, -2.0)};

        SCALAPACK_PSYTRS_FN(&uplo, &n, &nrhs, a, &ia, &ja, desca, ipiv,
                            b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(info, 1, SCALAPACK_PSYTRS_LABEL " singular info");
        psytrs_assert_array_close(b, expected_b, 1, SCALAPACK_PSYTRS_LABEL " failure rhs");
    }
}

int main(void) {
    srand(42);
    test_psytrs_basic();
    print_test_summary(SCALAPACK_PSYTRS_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}