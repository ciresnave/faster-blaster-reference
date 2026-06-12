#ifndef SCALAPACK_PHEEQUB_FN
#error SCALAPACK_PHEEQUB_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEEQUB_LABEL
#error SCALAPACK_PHEEQUB_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEEQUB_TYPE
#error SCALAPACK_PHEEQUB_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEEQUB_REAL_TYPE
#error SCALAPACK_PHEEQUB_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEEQUB_VALUE
#error SCALAPACK_PHEEQUB_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEEQUB_REAL_VALUE
#error SCALAPACK_PHEEQUB_REAL_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEEQUB_ASSERT_EQ
#error SCALAPACK_PHEEQUB_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEEQUB_ASSERT_REAL_EQ
#error SCALAPACK_PHEEQUB_ASSERT_REAL_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void pheequb_assert_array_close(const SCALAPACK_PHEEQUB_TYPE *actual,
                                       const SCALAPACK_PHEEQUB_TYPE *expected,
                                       int length,
                                       const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PHEEQUB_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void pheequb_assert_real_array_close(const SCALAPACK_PHEEQUB_REAL_TYPE *actual,
                                            const SCALAPACK_PHEEQUB_REAL_TYPE *expected,
                                            int length,
                                            const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PHEEQUB_ASSERT_REAL_EQ(actual[index], expected[index], label);
    }
}

static void test_pheequb_basic(void) {
    TEST_SUITE(SCALAPACK_PHEEQUB_LABEL " basic");

    TEST_CASE(SCALAPACK_PHEEQUB_LABEL ": n=0 quick-return preserves guards");
    {
        char uplo = 'U';
        int n = 0;
        int ia = 7;
        int ja = 9;
        int desca[9] = {91, 92, 93, 94, 95, 96, 97, 98, 99};
        int info = -1;
        SCALAPACK_PHEEQUB_TYPE a[1] = {SCALAPACK_PHEEQUB_VALUE(4.0, -2.0)};
        SCALAPACK_PHEEQUB_TYPE expected_a[1] = {SCALAPACK_PHEEQUB_VALUE(4.0, -2.0)};
        SCALAPACK_PHEEQUB_REAL_TYPE s[1] = {SCALAPACK_PHEEQUB_REAL_VALUE(-1.0)};
        SCALAPACK_PHEEQUB_REAL_TYPE scond = SCALAPACK_PHEEQUB_REAL_VALUE(-1.0);
        SCALAPACK_PHEEQUB_REAL_TYPE amax = SCALAPACK_PHEEQUB_REAL_VALUE(-1.0);
        SCALAPACK_PHEEQUB_TYPE work[1] = {SCALAPACK_PHEEQUB_VALUE(7.0, 3.0)};

        SCALAPACK_PHEEQUB_FN(&uplo, &n, a, &ia, &ja, desca, s, &scond, &amax, work, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PHEEQUB_LABEL " n=0 info");
        SCALAPACK_PHEEQUB_ASSERT_REAL_EQ(scond, SCALAPACK_PHEEQUB_REAL_VALUE(1.0),
                                         SCALAPACK_PHEEQUB_LABEL " n=0 scond");
        SCALAPACK_PHEEQUB_ASSERT_REAL_EQ(amax, SCALAPACK_PHEEQUB_REAL_VALUE(0.0),
                                         SCALAPACK_PHEEQUB_LABEL " n=0 amax");
        pheequb_assert_array_close(a, expected_a, 1, SCALAPACK_PHEEQUB_LABEL " n=0 a");
    }

    TEST_CASE(SCALAPACK_PHEEQUB_LABEL ": invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = 0;
        SCALAPACK_PHEEQUB_TYPE a[1] = {SCALAPACK_PHEEQUB_VALUE(4.0, 0.0)};
        SCALAPACK_PHEEQUB_REAL_TYPE s[1] = {SCALAPACK_PHEEQUB_REAL_VALUE(0.0)};
        SCALAPACK_PHEEQUB_REAL_TYPE scond = SCALAPACK_PHEEQUB_REAL_VALUE(0.0);
        SCALAPACK_PHEEQUB_REAL_TYPE amax = SCALAPACK_PHEEQUB_REAL_VALUE(0.0);
        SCALAPACK_PHEEQUB_TYPE work[2] = {
            SCALAPACK_PHEEQUB_VALUE(0.0, 0.0),
            SCALAPACK_PHEEQUB_VALUE(0.0, 0.0),
        };

        SCALAPACK_PHEEQUB_FN(&uplo, &n, a, &ia, &ja, desca, s, &scond, &amax, work, &info);

        ASSERT_EQ_INT(-1, info, SCALAPACK_PHEEQUB_LABEL " invalid uplo info");
    }

    TEST_CASE(SCALAPACK_PHEEQUB_LABEL ": negative order reports argument error");
    {
        char uplo = 'U';
        int n = -2;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = 0;
        SCALAPACK_PHEEQUB_TYPE a[1] = {SCALAPACK_PHEEQUB_VALUE(0.0, 0.0)};
        SCALAPACK_PHEEQUB_REAL_TYPE s[1] = {SCALAPACK_PHEEQUB_REAL_VALUE(0.0)};
        SCALAPACK_PHEEQUB_REAL_TYPE scond = SCALAPACK_PHEEQUB_REAL_VALUE(0.0);
        SCALAPACK_PHEEQUB_REAL_TYPE amax = SCALAPACK_PHEEQUB_REAL_VALUE(0.0);
        SCALAPACK_PHEEQUB_TYPE work[1] = {SCALAPACK_PHEEQUB_VALUE(0.0, 0.0)};

        SCALAPACK_PHEEQUB_FN(&uplo, &n, a, &ia, &ja, desca, s, &scond, &amax, work, &info);

        ASSERT_EQ_INT(-2, info, SCALAPACK_PHEEQUB_LABEL " negative n info");
    }

    TEST_CASE(SCALAPACK_PHEEQUB_LABEL ": descriptor offsets are ignored for 2x2 diagonal scaling");
    {
        char uplo = 'U';
        int n = 2;
        int ia = 42;
        int ja = 24;
        int desca[9] = {71, 72, 73, 74, 75, 76, 77, 78, 79};
        int info = -1;
        SCALAPACK_PHEEQUB_TYPE a[4] = {
            SCALAPACK_PHEEQUB_VALUE(4.0, 0.0),
            SCALAPACK_PHEEQUB_VALUE(0.0, 0.0),
            SCALAPACK_PHEEQUB_VALUE(0.0, 0.0),
            SCALAPACK_PHEEQUB_VALUE(16.0, 0.0),
        };
        SCALAPACK_PHEEQUB_REAL_TYPE s[2] = {
            SCALAPACK_PHEEQUB_REAL_VALUE(0.0),
            SCALAPACK_PHEEQUB_REAL_VALUE(0.0),
        };
        SCALAPACK_PHEEQUB_REAL_TYPE expected_s[2] = {
            SCALAPACK_PHEEQUB_REAL_VALUE(0.5),
            SCALAPACK_PHEEQUB_REAL_VALUE(0.25),
        };
        SCALAPACK_PHEEQUB_REAL_TYPE scond = SCALAPACK_PHEEQUB_REAL_VALUE(0.0);
        SCALAPACK_PHEEQUB_REAL_TYPE amax = SCALAPACK_PHEEQUB_REAL_VALUE(0.0);
        SCALAPACK_PHEEQUB_TYPE work[4] = {
            SCALAPACK_PHEEQUB_VALUE(0.0, 0.0),
            SCALAPACK_PHEEQUB_VALUE(0.0, 0.0),
            SCALAPACK_PHEEQUB_VALUE(0.0, 0.0),
            SCALAPACK_PHEEQUB_VALUE(0.0, 0.0),
        };

        SCALAPACK_PHEEQUB_FN(&uplo, &n, a, &ia, &ja, desca, s, &scond, &amax, work, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PHEEQUB_LABEL " scaling info");
        pheequb_assert_real_array_close(s, expected_s, 2, SCALAPACK_PHEEQUB_LABEL " s");
        SCALAPACK_PHEEQUB_ASSERT_REAL_EQ(scond, SCALAPACK_PHEEQUB_REAL_VALUE(0.5),
                                         SCALAPACK_PHEEQUB_LABEL " scond");
        SCALAPACK_PHEEQUB_ASSERT_REAL_EQ(amax, SCALAPACK_PHEEQUB_REAL_VALUE(16.0),
                                         SCALAPACK_PHEEQUB_LABEL " amax");
    }

    TEST_CASE(SCALAPACK_PHEEQUB_LABEL ": zero diagonal reports first bad index");
    {
        char uplo = 'U';
        int n = 2;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = 0;
        SCALAPACK_PHEEQUB_TYPE a[4] = {
            SCALAPACK_PHEEQUB_VALUE(4.0, 0.0),
            SCALAPACK_PHEEQUB_VALUE(0.0, 0.0),
            SCALAPACK_PHEEQUB_VALUE(0.0, 0.0),
            SCALAPACK_PHEEQUB_VALUE(0.0, 0.0),
        };
        SCALAPACK_PHEEQUB_REAL_TYPE s[2] = {
            SCALAPACK_PHEEQUB_REAL_VALUE(0.0),
            SCALAPACK_PHEEQUB_REAL_VALUE(0.0),
        };
        SCALAPACK_PHEEQUB_REAL_TYPE scond = SCALAPACK_PHEEQUB_REAL_VALUE(0.0);
        SCALAPACK_PHEEQUB_REAL_TYPE amax = SCALAPACK_PHEEQUB_REAL_VALUE(-1.0);
        SCALAPACK_PHEEQUB_TYPE work[4] = {
            SCALAPACK_PHEEQUB_VALUE(0.0, 0.0),
            SCALAPACK_PHEEQUB_VALUE(0.0, 0.0),
            SCALAPACK_PHEEQUB_VALUE(0.0, 0.0),
            SCALAPACK_PHEEQUB_VALUE(0.0, 0.0),
        };

        SCALAPACK_PHEEQUB_FN(&uplo, &n, a, &ia, &ja, desca, s, &scond, &amax, work, &info);

        ASSERT_EQ_INT(2, info, SCALAPACK_PHEEQUB_LABEL " zero diagonal info");
        SCALAPACK_PHEEQUB_ASSERT_REAL_EQ(amax, SCALAPACK_PHEEQUB_REAL_VALUE(4.0),
                                         SCALAPACK_PHEEQUB_LABEL " zero diagonal amax");
    }
}

int main(void) {
    srand(42);
    test_pheequb_basic();
    print_test_summary(SCALAPACK_PHEEQUB_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}