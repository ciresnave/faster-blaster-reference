#ifndef SCALAPACK_PPOCON_FN
#error SCALAPACK_PPOCON_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOCON_LABEL
#error SCALAPACK_PPOCON_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOCON_TYPE
#error SCALAPACK_PPOCON_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOCON_WORK_TYPE
#error SCALAPACK_PPOCON_WORK_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOCON_AUX_TYPE
#error SCALAPACK_PPOCON_AUX_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOCON_REAL_TYPE
#error SCALAPACK_PPOCON_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOCON_VALUE
#error SCALAPACK_PPOCON_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOCON_ASSERT_EQ
#error SCALAPACK_PPOCON_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOCON_ASSERT_REAL_EQ
#error SCALAPACK_PPOCON_ASSERT_REAL_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOCON_REAL_VALUE
#error SCALAPACK_PPOCON_REAL_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOCON_CALL
#error SCALAPACK_PPOCON_CALL must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void ppocon_assert_array_close(const SCALAPACK_PPOCON_TYPE *actual, const SCALAPACK_PPOCON_TYPE *expected,
                                      int length, const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PPOCON_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_ppocon_basic(void) {
    TEST_SUITE(SCALAPACK_PPOCON_LABEL " basic");

    TEST_CASE(SCALAPACK_PPOCON_LABEL ": n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int ia = 7;
        int ja = 9;
        int desca[9] = {91, 92, 93, 94, 95, 96, 97, 98, 99};
        int lwork = 4;
        int laux = 4;
        int info = -123;
        SCALAPACK_PPOCON_TYPE a[1] = {SCALAPACK_PPOCON_VALUE(4.0, -2.0)};
        SCALAPACK_PPOCON_TYPE expected_a[1] = {SCALAPACK_PPOCON_VALUE(4.0, -2.0)};
        SCALAPACK_PPOCON_REAL_TYPE anorm = SCALAPACK_PPOCON_REAL_VALUE(5.0);
        SCALAPACK_PPOCON_REAL_TYPE rcond = SCALAPACK_PPOCON_REAL_VALUE(-1.0);
        SCALAPACK_PPOCON_WORK_TYPE work[4] = {
            SCALAPACK_PPOCON_VALUE(0.0, 0.0),
            SCALAPACK_PPOCON_VALUE(0.0, 0.0),
            SCALAPACK_PPOCON_VALUE(0.0, 0.0),
            SCALAPACK_PPOCON_VALUE(0.0, 0.0),
        };
        SCALAPACK_PPOCON_AUX_TYPE aux[4] = {0, 0, 0, 0};

        SCALAPACK_PPOCON_CALL(&uplo, &n, a, &ia, &ja, desca, &anorm, &rcond, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PPOCON_LABEL " n=0 info");
        SCALAPACK_PPOCON_ASSERT_REAL_EQ(rcond, SCALAPACK_PPOCON_REAL_VALUE(1.0), SCALAPACK_PPOCON_LABEL " n=0 rcond");
        ppocon_assert_array_close(a, expected_a, 1, SCALAPACK_PPOCON_LABEL " n=0 a");
    }

    TEST_CASE(SCALAPACK_PPOCON_LABEL ": invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 4;
        int laux = 4;
        int info = 0;
        SCALAPACK_PPOCON_TYPE a[1] = {SCALAPACK_PPOCON_VALUE(2.0, 0.0)};
        SCALAPACK_PPOCON_REAL_TYPE anorm = SCALAPACK_PPOCON_REAL_VALUE(8.0);
        SCALAPACK_PPOCON_REAL_TYPE rcond = SCALAPACK_PPOCON_REAL_VALUE(-1.0);
        SCALAPACK_PPOCON_WORK_TYPE work[4] = {
            SCALAPACK_PPOCON_VALUE(0.0, 0.0),
            SCALAPACK_PPOCON_VALUE(0.0, 0.0),
            SCALAPACK_PPOCON_VALUE(0.0, 0.0),
            SCALAPACK_PPOCON_VALUE(0.0, 0.0),
        };
        SCALAPACK_PPOCON_AUX_TYPE aux[4] = {0, 0, 0, 0};

        SCALAPACK_PPOCON_CALL(&uplo, &n, a, &ia, &ja, desca, &anorm, &rcond, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(-1, info, SCALAPACK_PPOCON_LABEL " invalid uplo info");
    }

    TEST_CASE(SCALAPACK_PPOCON_LABEL ": negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 4;
        int laux = 4;
        int info = 0;
        SCALAPACK_PPOCON_TYPE a[1] = {SCALAPACK_PPOCON_VALUE(0.0, 0.0)};
        SCALAPACK_PPOCON_REAL_TYPE anorm = SCALAPACK_PPOCON_REAL_VALUE(8.0);
        SCALAPACK_PPOCON_REAL_TYPE rcond = SCALAPACK_PPOCON_REAL_VALUE(-1.0);
        SCALAPACK_PPOCON_WORK_TYPE work[4] = {
            SCALAPACK_PPOCON_VALUE(0.0, 0.0),
            SCALAPACK_PPOCON_VALUE(0.0, 0.0),
            SCALAPACK_PPOCON_VALUE(0.0, 0.0),
            SCALAPACK_PPOCON_VALUE(0.0, 0.0),
        };
        SCALAPACK_PPOCON_AUX_TYPE aux[4] = {0, 0, 0, 0};

        SCALAPACK_PPOCON_CALL(&uplo, &n, a, &ia, &ja, desca, &anorm, &rcond, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(-2, info, SCALAPACK_PPOCON_LABEL " negative n info");
    }

    TEST_CASE(SCALAPACK_PPOCON_LABEL ": negative anorm reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 4;
        int laux = 4;
        int info = 0;
        SCALAPACK_PPOCON_TYPE a[1] = {SCALAPACK_PPOCON_VALUE(2.0, 0.0)};
        SCALAPACK_PPOCON_REAL_TYPE anorm = SCALAPACK_PPOCON_REAL_VALUE(-1.0);
        SCALAPACK_PPOCON_REAL_TYPE rcond = SCALAPACK_PPOCON_REAL_VALUE(-1.0);
        SCALAPACK_PPOCON_WORK_TYPE work[4] = {
            SCALAPACK_PPOCON_VALUE(0.0, 0.0),
            SCALAPACK_PPOCON_VALUE(0.0, 0.0),
            SCALAPACK_PPOCON_VALUE(0.0, 0.0),
            SCALAPACK_PPOCON_VALUE(0.0, 0.0),
        };
        SCALAPACK_PPOCON_AUX_TYPE aux[4] = {0, 0, 0, 0};

        SCALAPACK_PPOCON_CALL(&uplo, &n, a, &ia, &ja, desca, &anorm, &rcond, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(-5, info, SCALAPACK_PPOCON_LABEL " negative anorm info");
    }

    TEST_CASE(SCALAPACK_PPOCON_LABEL ": descriptor offsets are ignored for 1x1 estimate");
    {
        char uplo = 'L';
        int n = 1;
        int ia = 42;
        int ja = 24;
        int desca[9] = {71, 72, 73, 74, 75, 76, 77, 78, 79};
        int lwork = 4;
        int laux = 4;
        int info = -1;
        SCALAPACK_PPOCON_TYPE a[1] = {SCALAPACK_PPOCON_VALUE(2.0, 0.0)};
        SCALAPACK_PPOCON_REAL_TYPE anorm = SCALAPACK_PPOCON_REAL_VALUE(8.0);
        SCALAPACK_PPOCON_REAL_TYPE rcond = SCALAPACK_PPOCON_REAL_VALUE(-1.0);
        SCALAPACK_PPOCON_WORK_TYPE work[4] = {
            SCALAPACK_PPOCON_VALUE(0.0, 0.0),
            SCALAPACK_PPOCON_VALUE(0.0, 0.0),
            SCALAPACK_PPOCON_VALUE(0.0, 0.0),
            SCALAPACK_PPOCON_VALUE(0.0, 0.0),
        };
        SCALAPACK_PPOCON_AUX_TYPE aux[4] = {0, 0, 0, 0};

        SCALAPACK_PPOCON_CALL(&uplo, &n, a, &ia, &ja, desca, &anorm, &rcond, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PPOCON_LABEL " estimate info");
        SCALAPACK_PPOCON_ASSERT_REAL_EQ(rcond, SCALAPACK_PPOCON_REAL_VALUE(0.5), SCALAPACK_PPOCON_LABEL " estimate rcond");
    }

    TEST_CASE(SCALAPACK_PPOCON_LABEL ": singular factor yields zero reciprocal condition");
    {
        char uplo = 'L';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 4;
        int laux = 4;
        int info = -1;
        SCALAPACK_PPOCON_TYPE a[1] = {SCALAPACK_PPOCON_VALUE(0.0, 0.0)};
        SCALAPACK_PPOCON_REAL_TYPE anorm = SCALAPACK_PPOCON_REAL_VALUE(8.0);
        SCALAPACK_PPOCON_REAL_TYPE rcond = SCALAPACK_PPOCON_REAL_VALUE(-1.0);
        SCALAPACK_PPOCON_WORK_TYPE work[4] = {
            SCALAPACK_PPOCON_VALUE(0.0, 0.0),
            SCALAPACK_PPOCON_VALUE(0.0, 0.0),
            SCALAPACK_PPOCON_VALUE(0.0, 0.0),
            SCALAPACK_PPOCON_VALUE(0.0, 0.0),
        };
        SCALAPACK_PPOCON_AUX_TYPE aux[4] = {0, 0, 0, 0};

        SCALAPACK_PPOCON_CALL(&uplo, &n, a, &ia, &ja, desca, &anorm, &rcond, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PPOCON_LABEL " singular info");
        SCALAPACK_PPOCON_ASSERT_REAL_EQ(rcond, SCALAPACK_PPOCON_REAL_VALUE(0.0), SCALAPACK_PPOCON_LABEL " singular rcond");
    }
}

int main(void) {
    srand(42);
    test_ppocon_basic();
    print_test_summary(SCALAPACK_PPOCON_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
