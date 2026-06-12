#ifndef SCALAPACK_PGEEQU_LABEL
#error SCALAPACK_PGEEQU_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEEQU_TYPE
#error SCALAPACK_PGEEQU_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEEQU_REAL_TYPE
#error SCALAPACK_PGEEQU_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEEQU_VALUE
#error SCALAPACK_PGEEQU_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEEQU_REAL_VALUE
#error SCALAPACK_PGEEQU_REAL_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEEQU_ASSERT_EQ
#error SCALAPACK_PGEEQU_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEEQU_ASSERT_REAL_EQ
#error SCALAPACK_PGEEQU_ASSERT_REAL_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEEQU_CALL
#error SCALAPACK_PGEEQU_CALL must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>

static void pgeequ_assert_matrix_close(const SCALAPACK_PGEEQU_TYPE *actual,
                                       const SCALAPACK_PGEEQU_TYPE *expected,
                                       int count,
                                       const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PGEEQU_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void pgeequ_assert_real_array_close(const SCALAPACK_PGEEQU_REAL_TYPE *actual,
                                           const SCALAPACK_PGEEQU_REAL_TYPE *expected,
                                           int count,
                                           const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PGEEQU_ASSERT_REAL_EQ(actual[index], expected[index], label);
    }
}

static void test_pgeequ_basic(void) {
    TEST_SUITE(SCALAPACK_PGEEQU_LABEL " basic");

    TEST_CASE(SCALAPACK_PGEEQU_LABEL ": m=0 quick-return preserves guards");
    {
        int m = 0;
        int n = 2;
        int ia = 7;
        int ja = 9;
        int desca[9] = {91, 92, 93, 94, 95, 96, 97, 98, 99};
        int info = -123;
        SCALAPACK_PGEEQU_TYPE a[1] = {SCALAPACK_PGEEQU_VALUE(4.0, -2.0)};
        SCALAPACK_PGEEQU_TYPE expected_a[1] = {SCALAPACK_PGEEQU_VALUE(4.0, -2.0)};
        SCALAPACK_PGEEQU_REAL_TYPE r[1] = {SCALAPACK_PGEEQU_REAL_VALUE(-1.0)};
        SCALAPACK_PGEEQU_REAL_TYPE c[2] = {
            SCALAPACK_PGEEQU_REAL_VALUE(-2.0),
            SCALAPACK_PGEEQU_REAL_VALUE(-3.0)
        };
        SCALAPACK_PGEEQU_REAL_TYPE rowcnd = SCALAPACK_PGEEQU_REAL_VALUE(-4.0);
        SCALAPACK_PGEEQU_REAL_TYPE colcnd = SCALAPACK_PGEEQU_REAL_VALUE(-5.0);
        SCALAPACK_PGEEQU_REAL_TYPE amax = SCALAPACK_PGEEQU_REAL_VALUE(-6.0);

        SCALAPACK_PGEEQU_CALL(&m, &n, a, &ia, &ja, desca, r, c, &rowcnd, &colcnd, &amax, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PGEEQU_LABEL " m=0 info");
        SCALAPACK_PGEEQU_ASSERT_REAL_EQ(rowcnd, SCALAPACK_PGEEQU_REAL_VALUE(1.0), SCALAPACK_PGEEQU_LABEL " m=0 rowcnd");
        SCALAPACK_PGEEQU_ASSERT_REAL_EQ(colcnd, SCALAPACK_PGEEQU_REAL_VALUE(1.0), SCALAPACK_PGEEQU_LABEL " m=0 colcnd");
        SCALAPACK_PGEEQU_ASSERT_REAL_EQ(amax, SCALAPACK_PGEEQU_REAL_VALUE(0.0), SCALAPACK_PGEEQU_LABEL " m=0 amax");
        pgeequ_assert_matrix_close(a, expected_a, 1, SCALAPACK_PGEEQU_LABEL " m=0 a");
    }

    TEST_CASE(SCALAPACK_PGEEQU_LABEL ": negative rows report argument error");
    {
        int m = -1;
        int n = 2;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = 0;
        SCALAPACK_PGEEQU_TYPE a[1] = {SCALAPACK_PGEEQU_VALUE(0.0, 0.0)};
        SCALAPACK_PGEEQU_REAL_TYPE r[1] = {0};
        SCALAPACK_PGEEQU_REAL_TYPE c[2] = {0, 0};
        SCALAPACK_PGEEQU_REAL_TYPE rowcnd = 0;
        SCALAPACK_PGEEQU_REAL_TYPE colcnd = 0;
        SCALAPACK_PGEEQU_REAL_TYPE amax = 0;

        SCALAPACK_PGEEQU_CALL(&m, &n, a, &ia, &ja, desca, r, c, &rowcnd, &colcnd, &amax, &info);

        ASSERT_EQ_INT(-1, info, SCALAPACK_PGEEQU_LABEL " negative m info");
    }

    TEST_CASE(SCALAPACK_PGEEQU_LABEL ": negative columns report argument error");
    {
        int m = 2;
        int n = -1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = 0;
        SCALAPACK_PGEEQU_TYPE a[1] = {SCALAPACK_PGEEQU_VALUE(0.0, 0.0)};
        SCALAPACK_PGEEQU_REAL_TYPE r[2] = {0, 0};
        SCALAPACK_PGEEQU_REAL_TYPE c[1] = {0};
        SCALAPACK_PGEEQU_REAL_TYPE rowcnd = 0;
        SCALAPACK_PGEEQU_REAL_TYPE colcnd = 0;
        SCALAPACK_PGEEQU_REAL_TYPE amax = 0;

        SCALAPACK_PGEEQU_CALL(&m, &n, a, &ia, &ja, desca, r, c, &rowcnd, &colcnd, &amax, &info);

        ASSERT_EQ_INT(-2, info, SCALAPACK_PGEEQU_LABEL " negative n info");
    }

    TEST_CASE(SCALAPACK_PGEEQU_LABEL ": zero row reports first zero row");
    {
        int m = 2;
        int n = 2;
        int ia = 3;
        int ja = 5;
        int desca[9] = {11, 12, 13, 14, 15, 16, 17, 18, 19};
        int info = -9;
        SCALAPACK_PGEEQU_TYPE a[4] = {
            SCALAPACK_PGEEQU_VALUE(0.0, 0.0),
            SCALAPACK_PGEEQU_VALUE(2.0, 0.0),
            SCALAPACK_PGEEQU_VALUE(0.0, 0.0),
            SCALAPACK_PGEEQU_VALUE(3.0, 0.0)
        };
        SCALAPACK_PGEEQU_REAL_TYPE r[2] = {0, 0};
        SCALAPACK_PGEEQU_REAL_TYPE c[2] = {0, 0};
        SCALAPACK_PGEEQU_REAL_TYPE rowcnd = 0;
        SCALAPACK_PGEEQU_REAL_TYPE colcnd = 0;
        SCALAPACK_PGEEQU_REAL_TYPE amax = 0;

        SCALAPACK_PGEEQU_CALL(&m, &n, a, &ia, &ja, desca, r, c, &rowcnd, &colcnd, &amax, &info);

        ASSERT_EQ_INT(1, info, SCALAPACK_PGEEQU_LABEL " zero row info");
    }

    TEST_CASE(SCALAPACK_PGEEQU_LABEL ": zero column reports first zero column");
    {
        int m = 2;
        int n = 2;
        int ia = 3;
        int ja = 5;
        int desca[9] = {21, 22, 23, 24, 25, 26, 27, 28, 29};
        int info = -9;
        SCALAPACK_PGEEQU_TYPE a[4] = {
            SCALAPACK_PGEEQU_VALUE(1.0, 0.0),
            SCALAPACK_PGEEQU_VALUE(2.0, 0.0),
            SCALAPACK_PGEEQU_VALUE(0.0, 0.0),
            SCALAPACK_PGEEQU_VALUE(0.0, 0.0)
        };
        SCALAPACK_PGEEQU_REAL_TYPE r[2] = {0, 0};
        SCALAPACK_PGEEQU_REAL_TYPE c[2] = {0, 0};
        SCALAPACK_PGEEQU_REAL_TYPE rowcnd = 0;
        SCALAPACK_PGEEQU_REAL_TYPE colcnd = 0;
        SCALAPACK_PGEEQU_REAL_TYPE amax = 0;

        SCALAPACK_PGEEQU_CALL(&m, &n, a, &ia, &ja, desca, r, c, &rowcnd, &colcnd, &amax, &info);

        ASSERT_EQ_INT(4, info, SCALAPACK_PGEEQU_LABEL " zero column info");
    }

    TEST_CASE(SCALAPACK_PGEEQU_LABEL ": descriptor offsets preserve scaling factors");
    {
        int m = 2;
        int n = 2;
        int ia = 42;
        int ja = 24;
        int desca[9] = {71, 72, 73, 74, 75, 76, 77, 78, 79};
        int info = -9;
        SCALAPACK_PGEEQU_TYPE a[4] = {
            SCALAPACK_PGEEQU_VALUE(1.0, 0.0),
            SCALAPACK_PGEEQU_VALUE(2.0, 0.0),
            SCALAPACK_PGEEQU_VALUE(4.0, 0.0),
            SCALAPACK_PGEEQU_VALUE(8.0, 0.0)
        };
        SCALAPACK_PGEEQU_TYPE expected_a[4] = {
            SCALAPACK_PGEEQU_VALUE(1.0, 0.0),
            SCALAPACK_PGEEQU_VALUE(2.0, 0.0),
            SCALAPACK_PGEEQU_VALUE(4.0, 0.0),
            SCALAPACK_PGEEQU_VALUE(8.0, 0.0)
        };
        SCALAPACK_PGEEQU_REAL_TYPE r[2] = {0, 0};
        SCALAPACK_PGEEQU_REAL_TYPE c[2] = {0, 0};
        SCALAPACK_PGEEQU_REAL_TYPE expected_r[2] = {
            SCALAPACK_PGEEQU_REAL_VALUE(0.25),
            SCALAPACK_PGEEQU_REAL_VALUE(0.125)
        };
        SCALAPACK_PGEEQU_REAL_TYPE expected_c[2] = {
            SCALAPACK_PGEEQU_REAL_VALUE(4.0),
            SCALAPACK_PGEEQU_REAL_VALUE(1.0)
        };
        SCALAPACK_PGEEQU_REAL_TYPE rowcnd = 0;
        SCALAPACK_PGEEQU_REAL_TYPE colcnd = 0;
        SCALAPACK_PGEEQU_REAL_TYPE amax = 0;

        SCALAPACK_PGEEQU_CALL(&m, &n, a, &ia, &ja, desca, r, c, &rowcnd, &colcnd, &amax, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PGEEQU_LABEL " scaling info");
        pgeequ_assert_matrix_close(a, expected_a, 4, SCALAPACK_PGEEQU_LABEL " scaling a");
        pgeequ_assert_real_array_close(r, expected_r, 2, SCALAPACK_PGEEQU_LABEL " scaling r");
        pgeequ_assert_real_array_close(c, expected_c, 2, SCALAPACK_PGEEQU_LABEL " scaling c");
        SCALAPACK_PGEEQU_ASSERT_REAL_EQ(rowcnd, SCALAPACK_PGEEQU_REAL_VALUE(0.5), SCALAPACK_PGEEQU_LABEL " scaling rowcnd");
        SCALAPACK_PGEEQU_ASSERT_REAL_EQ(colcnd, SCALAPACK_PGEEQU_REAL_VALUE(0.25), SCALAPACK_PGEEQU_LABEL " scaling colcnd");
        SCALAPACK_PGEEQU_ASSERT_REAL_EQ(amax, SCALAPACK_PGEEQU_REAL_VALUE(8.0), SCALAPACK_PGEEQU_LABEL " scaling amax");
    }
}

int main(void) {
    srand(42);
    test_pgeequ_basic();
    print_test_summary(SCALAPACK_PGEEQU_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
