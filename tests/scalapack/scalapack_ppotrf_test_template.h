#ifndef SCALAPACK_PPOTRF_FN
#error SCALAPACK_PPOTRF_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOTRF_LABEL
#error SCALAPACK_PPOTRF_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOTRF_TYPE
#error SCALAPACK_PPOTRF_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOTRF_VALUE
#error SCALAPACK_PPOTRF_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOTRF_ASSERT_EQ
#error SCALAPACK_PPOTRF_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void ppotrf_assert_array_close(const SCALAPACK_PPOTRF_TYPE *actual, const SCALAPACK_PPOTRF_TYPE *expected,
                                      int length, const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PPOTRF_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_ppotrf_basic(void) {
    TEST_SUITE(SCALAPACK_PPOTRF_LABEL " basic");

    TEST_CASE(SCALAPACK_PPOTRF_LABEL ": n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int ia = 7;
        int ja = 9;
        int desca[9] = {91, 92, 93, 94, 95, 96, 97, 98, 99};
        int info = -123;
        SCALAPACK_PPOTRF_TYPE a[1] = {SCALAPACK_PPOTRF_VALUE(4.0, -2.0)};
        SCALAPACK_PPOTRF_TYPE expected[1] = {SCALAPACK_PPOTRF_VALUE(4.0, -2.0)};

        SCALAPACK_PPOTRF_FN(&uplo, &n, a, &ia, &ja, desca, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PPOTRF_LABEL " n=0 info");
        ppotrf_assert_array_close(a, expected, 1, SCALAPACK_PPOTRF_LABEL " n=0 a");
    }

    TEST_CASE(SCALAPACK_PPOTRF_LABEL ": invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = 0;
        SCALAPACK_PPOTRF_TYPE a[1] = {SCALAPACK_PPOTRF_VALUE(4.0, 0.0)};

        SCALAPACK_PPOTRF_FN(&uplo, &n, a, &ia, &ja, desca, &info);

        ASSERT_EQ_INT(-1, info, SCALAPACK_PPOTRF_LABEL " invalid uplo info");
    }

    TEST_CASE(SCALAPACK_PPOTRF_LABEL ": negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = 0;
        SCALAPACK_PPOTRF_TYPE a[1] = {SCALAPACK_PPOTRF_VALUE(4.0, 0.0)};

        SCALAPACK_PPOTRF_FN(&uplo, &n, a, &ia, &ja, desca, &info);

        ASSERT_EQ_INT(-2, info, SCALAPACK_PPOTRF_LABEL " negative n info");
    }

    TEST_CASE(SCALAPACK_PPOTRF_LABEL ": descriptor offsets are ignored for 1x1 factorization");
    {
        char uplo = 'L';
        int n = 1;
        int ia = 42;
        int ja = 24;
        int desca[9] = {71, 72, 73, 74, 75, 76, 77, 78, 79};
        int info = -1;
        SCALAPACK_PPOTRF_TYPE a[1] = {SCALAPACK_PPOTRF_VALUE(4.0, 0.0)};
        SCALAPACK_PPOTRF_TYPE expected[1] = {SCALAPACK_PPOTRF_VALUE(2.0, 0.0)};

        SCALAPACK_PPOTRF_FN(&uplo, &n, a, &ia, &ja, desca, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PPOTRF_LABEL " factor info");
        ppotrf_assert_array_close(a, expected, 1, SCALAPACK_PPOTRF_LABEL " factor");
    }

    TEST_CASE(SCALAPACK_PPOTRF_LABEL ": non positive definite diagonal reports failure");
    {
        char uplo = 'L';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = 0;
        SCALAPACK_PPOTRF_TYPE a[1] = {SCALAPACK_PPOTRF_VALUE(0.0, 0.0)};

        SCALAPACK_PPOTRF_FN(&uplo, &n, a, &ia, &ja, desca, &info);

        ASSERT_EQ_INT(1, info, SCALAPACK_PPOTRF_LABEL " non positive definite info");
    }
}

int main(void) {
    srand(42);
    test_ppotrf_basic();
    print_test_summary(SCALAPACK_PPOTRF_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}