#ifndef SCALAPACK_PPBTRF_FN
#error SCALAPACK_PPBTRF_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PPBTRF_LABEL
#error SCALAPACK_PPBTRF_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PPBTRF_TYPE
#error SCALAPACK_PPBTRF_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPBTRF_VALUE
#error SCALAPACK_PPBTRF_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPBTRF_ASSERT_EQ
#error SCALAPACK_PPBTRF_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void ppbtrf_assert_array_close(const SCALAPACK_PPBTRF_TYPE *actual, const SCALAPACK_PPBTRF_TYPE *expected,
                                      int length, const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PPBTRF_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_ppbtrf_basic(void) {
    TEST_SUITE(SCALAPACK_PPBTRF_LABEL " basic");

    TEST_CASE(SCALAPACK_PPBTRF_LABEL ": n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int kd = 0;
        int iab = 7;
        int jab = 9;
        int descab[9] = {91, 92, 93, 94, 95, 96, 97, 98, 99};
        int info = -123;
        SCALAPACK_PPBTRF_TYPE ab[1] = {SCALAPACK_PPBTRF_VALUE(4.0, 0.0)};
        SCALAPACK_PPBTRF_TYPE expected[1] = {SCALAPACK_PPBTRF_VALUE(4.0, 0.0)};

        SCALAPACK_PPBTRF_FN(&uplo, &n, &kd, ab, &iab, &jab, descab, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PPBTRF_LABEL " n=0 info");
        ppbtrf_assert_array_close(ab, expected, 1, SCALAPACK_PPBTRF_LABEL " n=0 ab");
    }

    TEST_CASE(SCALAPACK_PPBTRF_LABEL ": invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int kd = 0;
        int iab = 1;
        int jab = 1;
        int descab[9] = {0};
        int info = 0;
        SCALAPACK_PPBTRF_TYPE ab[1] = {SCALAPACK_PPBTRF_VALUE(4.0, 0.0)};

        SCALAPACK_PPBTRF_FN(&uplo, &n, &kd, ab, &iab, &jab, descab, &info);

        ASSERT_EQ_INT(-1, info, SCALAPACK_PPBTRF_LABEL " invalid uplo info");
    }

    TEST_CASE(SCALAPACK_PPBTRF_LABEL ": negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        int kd = 0;
        int iab = 1;
        int jab = 1;
        int descab[9] = {0};
        int info = 0;
        SCALAPACK_PPBTRF_TYPE ab[1] = {SCALAPACK_PPBTRF_VALUE(4.0, 0.0)};

        SCALAPACK_PPBTRF_FN(&uplo, &n, &kd, ab, &iab, &jab, descab, &info);

        ASSERT_EQ_INT(-2, info, SCALAPACK_PPBTRF_LABEL " negative n info");
    }

    TEST_CASE(SCALAPACK_PPBTRF_LABEL ": negative kd reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int kd = -1;
        int iab = 1;
        int jab = 1;
        int descab[9] = {0};
        int info = 0;
        SCALAPACK_PPBTRF_TYPE ab[1] = {SCALAPACK_PPBTRF_VALUE(4.0, 0.0)};

        SCALAPACK_PPBTRF_FN(&uplo, &n, &kd, ab, &iab, &jab, descab, &info);

        ASSERT_EQ_INT(-3, info, SCALAPACK_PPBTRF_LABEL " negative kd info");
    }

    TEST_CASE(SCALAPACK_PPBTRF_LABEL ": descriptor offsets are ignored for 1x1 factorization");
    {
        char uplo = 'L';
        int n = 1;
        int kd = 0;
        int iab = 42;
        int jab = 24;
        int descab[9] = {71, 72, 73, 74, 75, 76, 77, 78, 79};
        int info = -1;
        SCALAPACK_PPBTRF_TYPE ab[1] = {SCALAPACK_PPBTRF_VALUE(4.0, 0.0)};
        SCALAPACK_PPBTRF_TYPE expected[1] = {SCALAPACK_PPBTRF_VALUE(2.0, 0.0)};

        SCALAPACK_PPBTRF_FN(&uplo, &n, &kd, ab, &iab, &jab, descab, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PPBTRF_LABEL " factor info");
        ppbtrf_assert_array_close(ab, expected, 1, SCALAPACK_PPBTRF_LABEL " factor");
    }

    TEST_CASE(SCALAPACK_PPBTRF_LABEL ": non positive definite diagonal reports failure");
    {
        char uplo = 'L';
        int n = 1;
        int kd = 0;
        int iab = 1;
        int jab = 1;
        int descab[9] = {0};
        int info = 0;
        SCALAPACK_PPBTRF_TYPE ab[1] = {SCALAPACK_PPBTRF_VALUE(0.0, 0.0)};

        SCALAPACK_PPBTRF_FN(&uplo, &n, &kd, ab, &iab, &jab, descab, &info);

        ASSERT_EQ_INT(1, info, SCALAPACK_PPBTRF_LABEL " non positive definite info");
    }
}

int main(void) {
    srand(42);
    test_ppbtrf_basic();
    print_test_summary(SCALAPACK_PPBTRF_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}