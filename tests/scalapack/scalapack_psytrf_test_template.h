#ifndef SCALAPACK_PSYTRF_FN
#error SCALAPACK_PSYTRF_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYTRF_LABEL
#error SCALAPACK_PSYTRF_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYTRF_TYPE
#error SCALAPACK_PSYTRF_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYTRF_VALUE
#error SCALAPACK_PSYTRF_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYTRF_ASSERT_EQ
#error SCALAPACK_PSYTRF_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void psytrf_assert_array_close(const SCALAPACK_PSYTRF_TYPE *actual,
                                      const SCALAPACK_PSYTRF_TYPE *expected,
                                      int length,
                                      const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PSYTRF_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_psytrf_basic(void) {
    TEST_SUITE(SCALAPACK_PSYTRF_LABEL " basic");

    TEST_CASE(SCALAPACK_PSYTRF_LABEL ": n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int ia = 7;
        int ja = 9;
        int desca[9] = {91, 92, 93, 94, 95, 96, 97, 98, 99};
        int lwork = 1;
        int info = -123;
        int ipiv[1] = {77};
        SCALAPACK_PSYTRF_TYPE a[1] = {SCALAPACK_PSYTRF_VALUE(4.0, -2.0)};
        SCALAPACK_PSYTRF_TYPE work[1] = {SCALAPACK_PSYTRF_VALUE(-7.0, 1.0)};
        SCALAPACK_PSYTRF_TYPE expected[1] = {SCALAPACK_PSYTRF_VALUE(4.0, -2.0)};

        SCALAPACK_PSYTRF_FN(&uplo, &n, a, &ia, &ja, desca, ipiv, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, SCALAPACK_PSYTRF_LABEL " n=0 info");
        psytrf_assert_array_close(a, expected, 1, SCALAPACK_PSYTRF_LABEL " n=0 a");
    }

    TEST_CASE(SCALAPACK_PSYTRF_LABEL ": invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = 0;
        int ipiv[1] = {0};
        SCALAPACK_PSYTRF_TYPE a[1] = {SCALAPACK_PSYTRF_VALUE(4.0, 0.0)};
        SCALAPACK_PSYTRF_TYPE work[1] = {SCALAPACK_PSYTRF_VALUE(0.0, 0.0)};

        SCALAPACK_PSYTRF_FN(&uplo, &n, a, &ia, &ja, desca, ipiv, work, &lwork, &info);

        ASSERT_EQ_INT(info, -1, SCALAPACK_PSYTRF_LABEL " invalid uplo info");
    }

    TEST_CASE(SCALAPACK_PSYTRF_LABEL ": negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = 0;
        int ipiv[1] = {0};
        SCALAPACK_PSYTRF_TYPE a[1] = {SCALAPACK_PSYTRF_VALUE(4.0, 0.0)};
        SCALAPACK_PSYTRF_TYPE work[1] = {SCALAPACK_PSYTRF_VALUE(0.0, 0.0)};

        SCALAPACK_PSYTRF_FN(&uplo, &n, a, &ia, &ja, desca, ipiv, work, &lwork, &info);

        ASSERT_EQ_INT(info, -2, SCALAPACK_PSYTRF_LABEL " negative n info");
    }

    TEST_CASE(SCALAPACK_PSYTRF_LABEL ": workspace query returns recommended size");
    {
        char uplo = 'L';
        int n = 3;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = -1;
        int info = 0;
        int ipiv[3] = {0, 0, 0};
        SCALAPACK_PSYTRF_TYPE a[9] = {
            SCALAPACK_PSYTRF_VALUE(4.0, 0.0), SCALAPACK_PSYTRF_VALUE(0.0, 0.0), SCALAPACK_PSYTRF_VALUE(0.0, 0.0),
            SCALAPACK_PSYTRF_VALUE(0.0, 0.0), SCALAPACK_PSYTRF_VALUE(5.0, 0.0), SCALAPACK_PSYTRF_VALUE(0.0, 0.0),
            SCALAPACK_PSYTRF_VALUE(0.0, 0.0), SCALAPACK_PSYTRF_VALUE(0.0, 0.0), SCALAPACK_PSYTRF_VALUE(6.0, 0.0)
        };
        SCALAPACK_PSYTRF_TYPE work[1] = {SCALAPACK_PSYTRF_VALUE(0.0, 0.0)};
        SCALAPACK_PSYTRF_TYPE expected[1] = {SCALAPACK_PSYTRF_VALUE(3.0, 0.0)};

        SCALAPACK_PSYTRF_FN(&uplo, &n, a, &ia, &ja, desca, ipiv, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, SCALAPACK_PSYTRF_LABEL " query info");
        psytrf_assert_array_close(work, expected, 1, SCALAPACK_PSYTRF_LABEL " query work");
    }

    TEST_CASE(SCALAPACK_PSYTRF_LABEL ": descriptor offsets are ignored for 1x1 factorization");
    {
        char uplo = 'L';
        int n = 1;
        int ia = 42;
        int ja = 24;
        int desca[9] = {71, 72, 73, 74, 75, 76, 77, 78, 79};
        int lwork = 1;
        int info = -1;
        int ipiv[1] = {0};
        SCALAPACK_PSYTRF_TYPE a[1] = {SCALAPACK_PSYTRF_VALUE(4.0, 0.0)};
        SCALAPACK_PSYTRF_TYPE work[1] = {SCALAPACK_PSYTRF_VALUE(0.0, 0.0)};
        SCALAPACK_PSYTRF_TYPE expected[1] = {SCALAPACK_PSYTRF_VALUE(4.0, 0.0)};

        SCALAPACK_PSYTRF_FN(&uplo, &n, a, &ia, &ja, desca, ipiv, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, SCALAPACK_PSYTRF_LABEL " factor info");
        ASSERT_EQ_INT(ipiv[0], 1, SCALAPACK_PSYTRF_LABEL " pivot index");
        psytrf_assert_array_close(a, expected, 1, SCALAPACK_PSYTRF_LABEL " factor");
    }

    TEST_CASE(SCALAPACK_PSYTRF_LABEL ": zero diagonal reports failure");
    {
        char uplo = 'L';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int info = 0;
        int ipiv[1] = {0};
        SCALAPACK_PSYTRF_TYPE a[1] = {SCALAPACK_PSYTRF_VALUE(0.0, 0.0)};
        SCALAPACK_PSYTRF_TYPE work[1] = {SCALAPACK_PSYTRF_VALUE(0.0, 0.0)};

        SCALAPACK_PSYTRF_FN(&uplo, &n, a, &ia, &ja, desca, ipiv, work, &lwork, &info);

        ASSERT_EQ_INT(info, 1, SCALAPACK_PSYTRF_LABEL " singular info");
    }
}

int main(void) {
    srand(42);
    test_psytrf_basic();
    print_test_summary(SCALAPACK_PSYTRF_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}