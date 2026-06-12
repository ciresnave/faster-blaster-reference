#ifndef SCALAPACK_PPOTRI_LABEL
#error SCALAPACK_PPOTRI_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOTRI_TYPE
#error SCALAPACK_PPOTRI_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOTRI_VALUE
#error SCALAPACK_PPOTRI_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOTRI_ASSERT_EQ
#error SCALAPACK_PPOTRI_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOTRI_CALL
#error SCALAPACK_PPOTRI_CALL must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void ppotri_assert_array_close(const SCALAPACK_PPOTRI_TYPE *actual, const SCALAPACK_PPOTRI_TYPE *expected,
                                      int length, const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PPOTRI_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_ppotri_basic(void) {
    TEST_SUITE(SCALAPACK_PPOTRI_LABEL " basic");

    TEST_CASE(SCALAPACK_PPOTRI_LABEL ": n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int ia = 7;
        int ja = 9;
        int desca[9] = {91, 92, 93, 94, 95, 96, 97, 98, 99};
        int info = -123;
        SCALAPACK_PPOTRI_TYPE a[1] = {SCALAPACK_PPOTRI_VALUE(4.0, -2.0)};
        SCALAPACK_PPOTRI_TYPE expected_a[1] = {SCALAPACK_PPOTRI_VALUE(4.0, -2.0)};

        SCALAPACK_PPOTRI_CALL(&uplo, &n, a, &ia, &ja, desca, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PPOTRI_LABEL " n=0 info");
        ppotri_assert_array_close(a, expected_a, 1, SCALAPACK_PPOTRI_LABEL " n=0 a");
    }

    TEST_CASE(SCALAPACK_PPOTRI_LABEL ": invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = 0;
        SCALAPACK_PPOTRI_TYPE a[1] = {SCALAPACK_PPOTRI_VALUE(2.0, 0.0)};

        SCALAPACK_PPOTRI_CALL(&uplo, &n, a, &ia, &ja, desca, &info);

        ASSERT_EQ_INT(-1, info, SCALAPACK_PPOTRI_LABEL " invalid uplo info");
    }

    TEST_CASE(SCALAPACK_PPOTRI_LABEL ": negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = 0;
        SCALAPACK_PPOTRI_TYPE a[1] = {SCALAPACK_PPOTRI_VALUE(2.0, 0.0)};

        SCALAPACK_PPOTRI_CALL(&uplo, &n, a, &ia, &ja, desca, &info);

        ASSERT_EQ_INT(-2, info, SCALAPACK_PPOTRI_LABEL " negative n info");
    }

    TEST_CASE(SCALAPACK_PPOTRI_LABEL ": descriptor offsets are ignored for 1x1 inverse");
    {
        char uplo = 'U';
        int n = 1;
        int ia = 42;
        int ja = 24;
        int desca[9] = {71, 72, 73, 74, 75, 76, 77, 78, 79};
        int info = -1;
        SCALAPACK_PPOTRI_TYPE a[1] = {SCALAPACK_PPOTRI_VALUE(2.0, 0.0)};
        SCALAPACK_PPOTRI_TYPE expected_a[1] = {SCALAPACK_PPOTRI_VALUE(0.25, 0.0)};

        SCALAPACK_PPOTRI_CALL(&uplo, &n, a, &ia, &ja, desca, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PPOTRI_LABEL " descriptor-offset info");
        ppotri_assert_array_close(a, expected_a, 1, SCALAPACK_PPOTRI_LABEL " descriptor-offset inverse");
    }

    TEST_CASE(SCALAPACK_PPOTRI_LABEL ": singular factor reports first zero diagonal");
    {
        char uplo = 'L';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = 0;
        SCALAPACK_PPOTRI_TYPE a[1] = {SCALAPACK_PPOTRI_VALUE(0.0, 0.0)};
        SCALAPACK_PPOTRI_TYPE expected_a[1] = {SCALAPACK_PPOTRI_VALUE(0.0, 0.0)};

        SCALAPACK_PPOTRI_CALL(&uplo, &n, a, &ia, &ja, desca, &info);

        ASSERT_EQ_INT(1, info, SCALAPACK_PPOTRI_LABEL " singular info");
        ppotri_assert_array_close(a, expected_a, 1, SCALAPACK_PPOTRI_LABEL " singular factor");
    }

    TEST_CASE(SCALAPACK_PPOTRI_LABEL ": 1x1 inverse returns expected result");
    {
        char uplo = 'L';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = -1;
        SCALAPACK_PPOTRI_TYPE a[1] = {SCALAPACK_PPOTRI_VALUE(2.0, 0.0)};
        SCALAPACK_PPOTRI_TYPE expected_a[1] = {SCALAPACK_PPOTRI_VALUE(0.25, 0.0)};

        SCALAPACK_PPOTRI_CALL(&uplo, &n, a, &ia, &ja, desca, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PPOTRI_LABEL " inverse info");
        ppotri_assert_array_close(a, expected_a, 1, SCALAPACK_PPOTRI_LABEL " inverse value");
    }
}

int main(void) {
    srand(42);
    test_ppotri_basic();
    print_test_summary(SCALAPACK_PPOTRI_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
