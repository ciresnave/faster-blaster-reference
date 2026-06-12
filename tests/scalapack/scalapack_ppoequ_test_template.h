#ifndef SCALAPACK_PPOEQU_FN
#error SCALAPACK_PPOEQU_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOEQU_LABEL
#error SCALAPACK_PPOEQU_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOEQU_TYPE
#error SCALAPACK_PPOEQU_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOEQU_REAL_TYPE
#error SCALAPACK_PPOEQU_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOEQU_VALUE
#error SCALAPACK_PPOEQU_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOEQU_REAL_VALUE
#error SCALAPACK_PPOEQU_REAL_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOEQU_ASSERT_EQ
#error SCALAPACK_PPOEQU_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOEQU_ASSERT_REAL_EQ
#error SCALAPACK_PPOEQU_ASSERT_REAL_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void ppoequ_assert_array_close(const SCALAPACK_PPOEQU_TYPE *actual, const SCALAPACK_PPOEQU_TYPE *expected,
                                      int length, const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PPOEQU_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void ppoequ_assert_real_array_close(const SCALAPACK_PPOEQU_REAL_TYPE *actual,
                                           const SCALAPACK_PPOEQU_REAL_TYPE *expected,
                                           int length, const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PPOEQU_ASSERT_REAL_EQ(actual[index], expected[index], label);
    }
}

static void test_ppoequ_basic(void) {
    TEST_SUITE(SCALAPACK_PPOEQU_LABEL " basic");

    TEST_CASE(SCALAPACK_PPOEQU_LABEL ": n=0 quick-return preserves guards");
    {
        int n = 0;
        int ia = 7;
        int ja = 9;
        int desca[9] = {91, 92, 93, 94, 95, 96, 97, 98, 99};
        int info = -1;
        SCALAPACK_PPOEQU_TYPE a[1] = {SCALAPACK_PPOEQU_VALUE(4.0, -2.0)};
        SCALAPACK_PPOEQU_TYPE expected_a[1] = {SCALAPACK_PPOEQU_VALUE(4.0, -2.0)};
        SCALAPACK_PPOEQU_REAL_TYPE s[1] = {SCALAPACK_PPOEQU_REAL_VALUE(-1.0)};
        SCALAPACK_PPOEQU_REAL_TYPE scond = SCALAPACK_PPOEQU_REAL_VALUE(-1.0);
        SCALAPACK_PPOEQU_REAL_TYPE amax = SCALAPACK_PPOEQU_REAL_VALUE(-1.0);

        SCALAPACK_PPOEQU_FN(&n, a, &ia, &ja, desca, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PPOEQU_LABEL " n=0 info");
        SCALAPACK_PPOEQU_ASSERT_REAL_EQ(scond, SCALAPACK_PPOEQU_REAL_VALUE(1.0), SCALAPACK_PPOEQU_LABEL " n=0 scond");
        SCALAPACK_PPOEQU_ASSERT_REAL_EQ(amax, SCALAPACK_PPOEQU_REAL_VALUE(0.0), SCALAPACK_PPOEQU_LABEL " n=0 amax");
        ppoequ_assert_array_close(a, expected_a, 1, SCALAPACK_PPOEQU_LABEL " n=0 a");
    }

    TEST_CASE(SCALAPACK_PPOEQU_LABEL ": negative order reports argument error");
    {
        int n = -2;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = 0;
        SCALAPACK_PPOEQU_TYPE a[1] = {SCALAPACK_PPOEQU_VALUE(0.0, 0.0)};
        SCALAPACK_PPOEQU_REAL_TYPE s[1] = {SCALAPACK_PPOEQU_REAL_VALUE(0.0)};
        SCALAPACK_PPOEQU_REAL_TYPE scond = SCALAPACK_PPOEQU_REAL_VALUE(0.0);
        SCALAPACK_PPOEQU_REAL_TYPE amax = SCALAPACK_PPOEQU_REAL_VALUE(0.0);

        SCALAPACK_PPOEQU_FN(&n, a, &ia, &ja, desca, s, &scond, &amax, &info);

        ASSERT_EQ_INT(-1, info, SCALAPACK_PPOEQU_LABEL " negative n info");
    }

    TEST_CASE(SCALAPACK_PPOEQU_LABEL ": descriptor offsets are ignored for 2x2 scaling factors");
    {
        int n = 2;
        int ia = 42;
        int ja = 24;
        int desca[9] = {71, 72, 73, 74, 75, 76, 77, 78, 79};
        int info = -1;
        SCALAPACK_PPOEQU_TYPE a[4] = {
            SCALAPACK_PPOEQU_VALUE(4.0, 0.0),
            SCALAPACK_PPOEQU_VALUE(1.0, 0.0),
            SCALAPACK_PPOEQU_VALUE(1.0, 0.0),
            SCALAPACK_PPOEQU_VALUE(16.0, 0.0),
        };
        SCALAPACK_PPOEQU_REAL_TYPE s[2] = {SCALAPACK_PPOEQU_REAL_VALUE(0.0), SCALAPACK_PPOEQU_REAL_VALUE(0.0)};
        SCALAPACK_PPOEQU_REAL_TYPE expected_s[2] = {
            SCALAPACK_PPOEQU_REAL_VALUE(0.5),
            SCALAPACK_PPOEQU_REAL_VALUE(0.25),
        };
        SCALAPACK_PPOEQU_REAL_TYPE scond = SCALAPACK_PPOEQU_REAL_VALUE(0.0);
        SCALAPACK_PPOEQU_REAL_TYPE amax = SCALAPACK_PPOEQU_REAL_VALUE(0.0);

        SCALAPACK_PPOEQU_FN(&n, a, &ia, &ja, desca, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PPOEQU_LABEL " scaling info");
        ppoequ_assert_real_array_close(s, expected_s, 2, SCALAPACK_PPOEQU_LABEL " s");
        SCALAPACK_PPOEQU_ASSERT_REAL_EQ(scond, SCALAPACK_PPOEQU_REAL_VALUE(0.5), SCALAPACK_PPOEQU_LABEL " scond");
        SCALAPACK_PPOEQU_ASSERT_REAL_EQ(amax, SCALAPACK_PPOEQU_REAL_VALUE(16.0), SCALAPACK_PPOEQU_LABEL " amax");
    }

    TEST_CASE(SCALAPACK_PPOEQU_LABEL ": zero diagonal reports first bad index");
    {
        int n = 2;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = 0;
        SCALAPACK_PPOEQU_TYPE a[4] = {
            SCALAPACK_PPOEQU_VALUE(4.0, 0.0),
            SCALAPACK_PPOEQU_VALUE(0.0, 0.0),
            SCALAPACK_PPOEQU_VALUE(0.0, 0.0),
            SCALAPACK_PPOEQU_VALUE(0.0, 0.0),
        };
        SCALAPACK_PPOEQU_REAL_TYPE s[2] = {SCALAPACK_PPOEQU_REAL_VALUE(0.0), SCALAPACK_PPOEQU_REAL_VALUE(0.0)};
        SCALAPACK_PPOEQU_REAL_TYPE scond = SCALAPACK_PPOEQU_REAL_VALUE(0.0);
        SCALAPACK_PPOEQU_REAL_TYPE amax = SCALAPACK_PPOEQU_REAL_VALUE(-1.0);

        SCALAPACK_PPOEQU_FN(&n, a, &ia, &ja, desca, s, &scond, &amax, &info);

        ASSERT_EQ_INT(2, info, SCALAPACK_PPOEQU_LABEL " zero diagonal info");
        SCALAPACK_PPOEQU_ASSERT_REAL_EQ(amax, SCALAPACK_PPOEQU_REAL_VALUE(4.0), SCALAPACK_PPOEQU_LABEL " zero diagonal amax");
    }
}

int main(void) {
    srand(42);
    test_ppoequ_basic();
    print_test_summary(SCALAPACK_PPOEQU_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
