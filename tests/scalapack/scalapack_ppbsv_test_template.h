#ifndef SCALAPACK_PPBSV_FN
#error SCALAPACK_PPBSV_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PPBSV_LABEL
#error SCALAPACK_PPBSV_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PPBSV_TYPE
#error SCALAPACK_PPBSV_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPBSV_VALUE
#error SCALAPACK_PPBSV_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPBSV_ASSERT_EQ
#error SCALAPACK_PPBSV_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void ppbsv_assert_array_close(const SCALAPACK_PPBSV_TYPE *actual, const SCALAPACK_PPBSV_TYPE *expected,
                                     int length, const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PPBSV_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_ppbsv_basic(void) {
    TEST_SUITE(SCALAPACK_PPBSV_LABEL " basic");

    TEST_CASE(SCALAPACK_PPBSV_LABEL ": n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int kd = 0;
        int nrhs = 1;
        int iab = 7;
        int jab = 9;
        int descab[9] = {91, 92, 93, 94, 95, 96, 97, 98, 99};
        int ib = 11;
        int jb = 13;
        int descb[9] = {81, 82, 83, 84, 85, 86, 87, 88, 89};
        int info = -123;
        SCALAPACK_PPBSV_TYPE ab[1] = {SCALAPACK_PPBSV_VALUE(1.0, -2.0)};
        SCALAPACK_PPBSV_TYPE b[1] = {SCALAPACK_PPBSV_VALUE(3.0, 4.0)};
        SCALAPACK_PPBSV_TYPE expected_ab[1] = {SCALAPACK_PPBSV_VALUE(1.0, -2.0)};
        SCALAPACK_PPBSV_TYPE expected_b[1] = {SCALAPACK_PPBSV_VALUE(3.0, 4.0)};

        SCALAPACK_PPBSV_FN(&uplo, &n, &kd, &nrhs, ab, &iab, &jab, descab, b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PPBSV_LABEL " n=0 info");
        ppbsv_assert_array_close(ab, expected_ab, 1, SCALAPACK_PPBSV_LABEL " n=0 ab");
        ppbsv_assert_array_close(b, expected_b, 1, SCALAPACK_PPBSV_LABEL " n=0 b");
    }

    TEST_CASE(SCALAPACK_PPBSV_LABEL ": invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int kd = 0;
        int nrhs = 1;
        int iab = 1;
        int jab = 1;
        int descab[9] = {0};
        int ib = 1;
        int jb = 1;
        int descb[9] = {0};
        int info = 0;
        SCALAPACK_PPBSV_TYPE ab[1] = {SCALAPACK_PPBSV_VALUE(4.0, 0.0)};
        SCALAPACK_PPBSV_TYPE b[1] = {SCALAPACK_PPBSV_VALUE(8.0, 4.0)};

        SCALAPACK_PPBSV_FN(&uplo, &n, &kd, &nrhs, ab, &iab, &jab, descab, b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(-1, info, SCALAPACK_PPBSV_LABEL " invalid uplo info");
    }

    TEST_CASE(SCALAPACK_PPBSV_LABEL ": negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        int kd = 0;
        int nrhs = 1;
        int iab = 1;
        int jab = 1;
        int descab[9] = {0};
        int ib = 1;
        int jb = 1;
        int descb[9] = {0};
        int info = 0;
        SCALAPACK_PPBSV_TYPE ab[1] = {SCALAPACK_PPBSV_VALUE(4.0, 0.0)};
        SCALAPACK_PPBSV_TYPE b[1] = {SCALAPACK_PPBSV_VALUE(8.0, 4.0)};

        SCALAPACK_PPBSV_FN(&uplo, &n, &kd, &nrhs, ab, &iab, &jab, descab, b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(-2, info, SCALAPACK_PPBSV_LABEL " negative n info");
    }

    TEST_CASE(SCALAPACK_PPBSV_LABEL ": negative kd reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int kd = -1;
        int nrhs = 1;
        int iab = 1;
        int jab = 1;
        int descab[9] = {0};
        int ib = 1;
        int jb = 1;
        int descb[9] = {0};
        int info = 0;
        SCALAPACK_PPBSV_TYPE ab[1] = {SCALAPACK_PPBSV_VALUE(4.0, 0.0)};
        SCALAPACK_PPBSV_TYPE b[1] = {SCALAPACK_PPBSV_VALUE(8.0, 4.0)};

        SCALAPACK_PPBSV_FN(&uplo, &n, &kd, &nrhs, ab, &iab, &jab, descab, b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(-3, info, SCALAPACK_PPBSV_LABEL " negative kd info");
    }

    TEST_CASE(SCALAPACK_PPBSV_LABEL ": negative nrhs reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int kd = 0;
        int nrhs = -1;
        int iab = 1;
        int jab = 1;
        int descab[9] = {0};
        int ib = 1;
        int jb = 1;
        int descb[9] = {0};
        int info = 0;
        SCALAPACK_PPBSV_TYPE ab[1] = {SCALAPACK_PPBSV_VALUE(4.0, 0.0)};
        SCALAPACK_PPBSV_TYPE b[1] = {SCALAPACK_PPBSV_VALUE(8.0, 4.0)};

        SCALAPACK_PPBSV_FN(&uplo, &n, &kd, &nrhs, ab, &iab, &jab, descab, b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(-4, info, SCALAPACK_PPBSV_LABEL " negative nrhs info");
    }

    TEST_CASE(SCALAPACK_PPBSV_LABEL ": descriptor offsets are ignored for 1x1 solve");
    {
        char uplo = 'L';
        int n = 1;
        int kd = 0;
        int nrhs = 1;
        int iab = 42;
        int jab = 24;
        int descab[9] = {71, 72, 73, 74, 75, 76, 77, 78, 79};
        int ib = 17;
        int jb = 19;
        int descb[9] = {61, 62, 63, 64, 65, 66, 67, 68, 69};
        int info = -1;
        SCALAPACK_PPBSV_TYPE ab[1] = {SCALAPACK_PPBSV_VALUE(4.0, 0.0)};
        SCALAPACK_PPBSV_TYPE b[1] = {SCALAPACK_PPBSV_VALUE(8.0, 4.0)};
        SCALAPACK_PPBSV_TYPE expected_ab[1] = {SCALAPACK_PPBSV_VALUE(2.0, 0.0)};
        SCALAPACK_PPBSV_TYPE expected_b[1] = {SCALAPACK_PPBSV_VALUE(2.0, 1.0)};

        SCALAPACK_PPBSV_FN(&uplo, &n, &kd, &nrhs, ab, &iab, &jab, descab, b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PPBSV_LABEL " solve info");
        ppbsv_assert_array_close(ab, expected_ab, 1, SCALAPACK_PPBSV_LABEL " factor");
        ppbsv_assert_array_close(b, expected_b, 1, SCALAPACK_PPBSV_LABEL " solve");
    }

    TEST_CASE(SCALAPACK_PPBSV_LABEL ": non positive definite diagonal reports failure");
    {
        char uplo = 'L';
        int n = 1;
        int kd = 0;
        int nrhs = 1;
        int iab = 1;
        int jab = 1;
        int descab[9] = {0};
        int ib = 1;
        int jb = 1;
        int descb[9] = {0};
        int info = 0;
        SCALAPACK_PPBSV_TYPE ab[1] = {SCALAPACK_PPBSV_VALUE(0.0, 0.0)};
        SCALAPACK_PPBSV_TYPE b[1] = {SCALAPACK_PPBSV_VALUE(8.0, 4.0)};
        SCALAPACK_PPBSV_TYPE expected_b[1] = {SCALAPACK_PPBSV_VALUE(8.0, 4.0)};

        SCALAPACK_PPBSV_FN(&uplo, &n, &kd, &nrhs, ab, &iab, &jab, descab, b, &ib, &jb, descb, &info);

        ASSERT_EQ_INT(1, info, SCALAPACK_PPBSV_LABEL " non positive definite info");
        ppbsv_assert_array_close(b, expected_b, 1, SCALAPACK_PPBSV_LABEL " failure rhs");
    }
}

int main(void) {
    srand(42);
    test_ppbsv_basic();
    print_test_summary(SCALAPACK_PPBSV_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}