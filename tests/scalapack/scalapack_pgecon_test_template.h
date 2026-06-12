#ifndef SCALAPACK_PGECON_LABEL
#error SCALAPACK_PGECON_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PGECON_TYPE
#error SCALAPACK_PGECON_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGECON_WORK_TYPE
#error SCALAPACK_PGECON_WORK_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGECON_AUX_TYPE
#error SCALAPACK_PGECON_AUX_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGECON_REAL_TYPE
#error SCALAPACK_PGECON_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGECON_VALUE
#error SCALAPACK_PGECON_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGECON_REAL_VALUE
#error SCALAPACK_PGECON_REAL_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGECON_ASSERT_EQ
#error SCALAPACK_PGECON_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PGECON_ASSERT_REAL_EQ
#error SCALAPACK_PGECON_ASSERT_REAL_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PGECON_CALL
#error SCALAPACK_PGECON_CALL must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void pgecon_assert_array_close(const SCALAPACK_PGECON_TYPE *actual,
                                      const SCALAPACK_PGECON_TYPE *expected,
                                      int length,
                                      const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PGECON_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_pgecon_basic(void) {
    TEST_SUITE(SCALAPACK_PGECON_LABEL " basic");

    TEST_CASE(SCALAPACK_PGECON_LABEL ": n=0 quick-return preserves guards");
    {
        char norm = '1';
        int n = 0;
        int ia = 7;
        int ja = 9;
        int desca[9] = {91, 92, 93, 94, 95, 96, 97, 98, 99};
        int lwork = 4;
        int laux = 4;
        int info = -123;
        SCALAPACK_PGECON_TYPE a[1] = {SCALAPACK_PGECON_VALUE(4.0, -2.0)};
        SCALAPACK_PGECON_TYPE expected_a[1] = {SCALAPACK_PGECON_VALUE(4.0, -2.0)};
        SCALAPACK_PGECON_REAL_TYPE anorm = SCALAPACK_PGECON_REAL_VALUE(5.0);
        SCALAPACK_PGECON_REAL_TYPE rcond = SCALAPACK_PGECON_REAL_VALUE(-1.0);
        SCALAPACK_PGECON_WORK_TYPE work[4] = {
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0)
        };
        SCALAPACK_PGECON_AUX_TYPE aux[4] = {0, 0, 0, 0};

        SCALAPACK_PGECON_CALL(&norm, &n, a, &ia, &ja, desca, &anorm, &rcond, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PGECON_LABEL " n=0 info");
        SCALAPACK_PGECON_ASSERT_REAL_EQ(rcond, SCALAPACK_PGECON_REAL_VALUE(1.0), SCALAPACK_PGECON_LABEL " n=0 rcond");
        pgecon_assert_array_close(a, expected_a, 1, SCALAPACK_PGECON_LABEL " n=0 a");
    }

    TEST_CASE(SCALAPACK_PGECON_LABEL ": invalid norm reports argument error");
    {
        char norm = 'X';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 4;
        int laux = 4;
        int info = 0;
        SCALAPACK_PGECON_TYPE a[1] = {SCALAPACK_PGECON_VALUE(2.0, 0.0)};
        SCALAPACK_PGECON_REAL_TYPE anorm = SCALAPACK_PGECON_REAL_VALUE(8.0);
        SCALAPACK_PGECON_REAL_TYPE rcond = SCALAPACK_PGECON_REAL_VALUE(-1.0);
        SCALAPACK_PGECON_WORK_TYPE work[4] = {
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0)
        };
        SCALAPACK_PGECON_AUX_TYPE aux[4] = {0, 0, 0, 0};

        SCALAPACK_PGECON_CALL(&norm, &n, a, &ia, &ja, desca, &anorm, &rcond, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(-1, info, SCALAPACK_PGECON_LABEL " invalid norm info");
    }

    TEST_CASE(SCALAPACK_PGECON_LABEL ": negative order reports argument error");
    {
        char norm = '1';
        int n = -1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 4;
        int laux = 4;
        int info = 0;
        SCALAPACK_PGECON_TYPE a[1] = {SCALAPACK_PGECON_VALUE(0.0, 0.0)};
        SCALAPACK_PGECON_REAL_TYPE anorm = SCALAPACK_PGECON_REAL_VALUE(8.0);
        SCALAPACK_PGECON_REAL_TYPE rcond = SCALAPACK_PGECON_REAL_VALUE(-1.0);
        SCALAPACK_PGECON_WORK_TYPE work[4] = {
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0)
        };
        SCALAPACK_PGECON_AUX_TYPE aux[4] = {0, 0, 0, 0};

        SCALAPACK_PGECON_CALL(&norm, &n, a, &ia, &ja, desca, &anorm, &rcond, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(-2, info, SCALAPACK_PGECON_LABEL " negative n info");
    }

    TEST_CASE(SCALAPACK_PGECON_LABEL ": negative anorm reports argument error");
    {
        char norm = '1';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 4;
        int laux = 4;
        int info = 0;
        SCALAPACK_PGECON_TYPE a[1] = {SCALAPACK_PGECON_VALUE(2.0, 0.0)};
        SCALAPACK_PGECON_REAL_TYPE anorm = SCALAPACK_PGECON_REAL_VALUE(-1.0);
        SCALAPACK_PGECON_REAL_TYPE rcond = SCALAPACK_PGECON_REAL_VALUE(-1.0);
        SCALAPACK_PGECON_WORK_TYPE work[4] = {
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0)
        };
        SCALAPACK_PGECON_AUX_TYPE aux[4] = {0, 0, 0, 0};

        SCALAPACK_PGECON_CALL(&norm, &n, a, &ia, &ja, desca, &anorm, &rcond, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(-5, info, SCALAPACK_PGECON_LABEL " negative anorm info");
    }

    TEST_CASE(SCALAPACK_PGECON_LABEL ": descriptor offsets preserve infinity-norm estimate");
    {
        char norm = 'I';
        int n = 3;
        int ia = 42;
        int ja = 24;
        int desca[9] = {71, 72, 73, 74, 75, 76, 77, 78, 79};
        int lwork = 4;
        int laux = 4;
        int info = -1;
        SCALAPACK_PGECON_TYPE a[9] = {
            SCALAPACK_PGECON_VALUE(1.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(2.0, 0.0),
            SCALAPACK_PGECON_VALUE(1.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(3.0, 0.0),
            SCALAPACK_PGECON_VALUE(1.0, 0.0)
        };
        SCALAPACK_PGECON_TYPE expected_a[9] = {
            SCALAPACK_PGECON_VALUE(1.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(2.0, 0.0),
            SCALAPACK_PGECON_VALUE(1.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(3.0, 0.0),
            SCALAPACK_PGECON_VALUE(1.0, 0.0)
        };
        SCALAPACK_PGECON_REAL_TYPE anorm = SCALAPACK_PGECON_REAL_VALUE(4.0);
        SCALAPACK_PGECON_REAL_TYPE rcond = SCALAPACK_PGECON_REAL_VALUE(-1.0);
        SCALAPACK_PGECON_WORK_TYPE work[4] = {
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0)
        };
        SCALAPACK_PGECON_AUX_TYPE aux[4] = {0, 0, 0, 0};

        SCALAPACK_PGECON_CALL(&norm, &n, a, &ia, &ja, desca, &anorm, &rcond, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PGECON_LABEL " estimate info");
        SCALAPACK_PGECON_ASSERT_REAL_EQ(rcond, SCALAPACK_PGECON_REAL_VALUE(1.0 / 36.0), SCALAPACK_PGECON_LABEL " estimate rcond");
        pgecon_assert_array_close(a, expected_a, 9, SCALAPACK_PGECON_LABEL " estimate a");
    }

    TEST_CASE(SCALAPACK_PGECON_LABEL ": singular factor yields zero reciprocal condition");
    {
        char norm = '1';
        int n = 2;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 4;
        int laux = 4;
        int info = -1;
        SCALAPACK_PGECON_TYPE a[4] = {
            SCALAPACK_PGECON_VALUE(1.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0)
        };
        SCALAPACK_PGECON_REAL_TYPE anorm = SCALAPACK_PGECON_REAL_VALUE(1.0);
        SCALAPACK_PGECON_REAL_TYPE rcond = SCALAPACK_PGECON_REAL_VALUE(-1.0);
        SCALAPACK_PGECON_WORK_TYPE work[4] = {
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0),
            SCALAPACK_PGECON_VALUE(0.0, 0.0)
        };
        SCALAPACK_PGECON_AUX_TYPE aux[4] = {0, 0, 0, 0};

        SCALAPACK_PGECON_CALL(&norm, &n, a, &ia, &ja, desca, &anorm, &rcond, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PGECON_LABEL " singular info");
        SCALAPACK_PGECON_ASSERT_REAL_EQ(rcond, SCALAPACK_PGECON_REAL_VALUE(0.0), SCALAPACK_PGECON_LABEL " singular rcond");
    }
}

int main(void) {
    srand(42);
    test_pgecon_basic();
    print_test_summary(SCALAPACK_PGECON_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}