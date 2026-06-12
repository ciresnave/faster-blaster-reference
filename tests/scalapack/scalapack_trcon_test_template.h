#ifndef SCALAPACK_TRCON_LABEL
#error SCALAPACK_TRCON_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_TRCON_TYPE
#error SCALAPACK_TRCON_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_TRCON_WORK_TYPE
#error SCALAPACK_TRCON_WORK_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_TRCON_AUX_TYPE
#error SCALAPACK_TRCON_AUX_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_TRCON_RCOND_TYPE
#error SCALAPACK_TRCON_RCOND_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_TRCON_VALUE
#error SCALAPACK_TRCON_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_TRCON_ASSERT_EQ
#error SCALAPACK_TRCON_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_TRCON_ASSERT_RCOND
#error SCALAPACK_TRCON_ASSERT_RCOND must be defined before including this template.
#endif

#ifndef SCALAPACK_TRCON_CALL
#error SCALAPACK_TRCON_CALL must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void trcon_assert_matrix_eq(const SCALAPACK_TRCON_TYPE *actual,
                                   const SCALAPACK_TRCON_TYPE *expected,
                                   int length,
                                   const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_TRCON_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_trcon_basic(void) {
    TEST_SUITE(SCALAPACK_TRCON_LABEL " basic");

    TEST_CASE(SCALAPACK_TRCON_LABEL ": n=0 quick-return sets unit rcond");
    {
        char norm = '1';
        char uplo = 'U';
        char diag = 'N';
        int n = 0;
        int ia = 4;
        int ja = 7;
        int desca[9] = {0};
        int lwork = 1;
        int laux = 1;
        int info = -123;
        SCALAPACK_TRCON_RCOND_TYPE rcond = (SCALAPACK_TRCON_RCOND_TYPE)-1.0;
        SCALAPACK_TRCON_TYPE a[1] = {SCALAPACK_TRCON_VALUE(3.0, -1.0)};
        SCALAPACK_TRCON_TYPE expected[1] = {SCALAPACK_TRCON_VALUE(3.0, -1.0)};
        SCALAPACK_TRCON_WORK_TYPE work[1] = {0};
        SCALAPACK_TRCON_AUX_TYPE aux[1] = {0};

        SCALAPACK_TRCON_CALL(&norm, &uplo, &diag, &n, a, &ia, &ja, desca,
                             &rcond, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_TRCON_LABEL " n=0 info");
        SCALAPACK_TRCON_ASSERT_RCOND(rcond, 1.0, SCALAPACK_TRCON_LABEL " n=0 rcond");
        trcon_assert_matrix_eq(a, expected, 1, SCALAPACK_TRCON_LABEL " n=0 matrix");
    }

    TEST_CASE(SCALAPACK_TRCON_LABEL ": invalid norm is rejected");
    {
        char norm = 'X';
        char uplo = 'U';
        char diag = 'N';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int laux = 1;
        int info = 0;
        SCALAPACK_TRCON_RCOND_TYPE rcond = (SCALAPACK_TRCON_RCOND_TYPE)-1.0;
        SCALAPACK_TRCON_TYPE a[1] = {SCALAPACK_TRCON_VALUE(2.0, 0.0)};
        SCALAPACK_TRCON_TYPE expected[1] = {SCALAPACK_TRCON_VALUE(2.0, 0.0)};
        SCALAPACK_TRCON_WORK_TYPE work[1] = {0};
        SCALAPACK_TRCON_AUX_TYPE aux[1] = {0};

        SCALAPACK_TRCON_CALL(&norm, &uplo, &diag, &n, a, &ia, &ja, desca,
                             &rcond, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(-1, info, SCALAPACK_TRCON_LABEL " invalid norm info");
        SCALAPACK_TRCON_ASSERT_RCOND(rcond, 0.0, SCALAPACK_TRCON_LABEL " invalid norm rcond");
        trcon_assert_matrix_eq(a, expected, 1, SCALAPACK_TRCON_LABEL " invalid norm matrix");
    }

    TEST_CASE(SCALAPACK_TRCON_LABEL ": invalid uplo is rejected");
    {
        char norm = '1';
        char uplo = 'X';
        char diag = 'N';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int laux = 1;
        int info = 0;
        SCALAPACK_TRCON_RCOND_TYPE rcond = (SCALAPACK_TRCON_RCOND_TYPE)-1.0;
        SCALAPACK_TRCON_TYPE a[1] = {SCALAPACK_TRCON_VALUE(2.0, 0.0)};
        SCALAPACK_TRCON_TYPE expected[1] = {SCALAPACK_TRCON_VALUE(2.0, 0.0)};
        SCALAPACK_TRCON_WORK_TYPE work[1] = {0};
        SCALAPACK_TRCON_AUX_TYPE aux[1] = {0};

        SCALAPACK_TRCON_CALL(&norm, &uplo, &diag, &n, a, &ia, &ja, desca,
                             &rcond, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(-2, info, SCALAPACK_TRCON_LABEL " invalid uplo info");
        SCALAPACK_TRCON_ASSERT_RCOND(rcond, 0.0, SCALAPACK_TRCON_LABEL " invalid uplo rcond");
        trcon_assert_matrix_eq(a, expected, 1, SCALAPACK_TRCON_LABEL " invalid uplo matrix");
    }

    TEST_CASE(SCALAPACK_TRCON_LABEL ": invalid diag is rejected");
    {
        char norm = '1';
        char uplo = 'U';
        char diag = 'X';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int laux = 1;
        int info = 0;
        SCALAPACK_TRCON_RCOND_TYPE rcond = (SCALAPACK_TRCON_RCOND_TYPE)-1.0;
        SCALAPACK_TRCON_TYPE a[1] = {SCALAPACK_TRCON_VALUE(2.0, 0.0)};
        SCALAPACK_TRCON_TYPE expected[1] = {SCALAPACK_TRCON_VALUE(2.0, 0.0)};
        SCALAPACK_TRCON_WORK_TYPE work[1] = {0};
        SCALAPACK_TRCON_AUX_TYPE aux[1] = {0};

        SCALAPACK_TRCON_CALL(&norm, &uplo, &diag, &n, a, &ia, &ja, desca,
                             &rcond, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(-3, info, SCALAPACK_TRCON_LABEL " invalid diag info");
        SCALAPACK_TRCON_ASSERT_RCOND(rcond, 0.0, SCALAPACK_TRCON_LABEL " invalid diag rcond");
        trcon_assert_matrix_eq(a, expected, 1, SCALAPACK_TRCON_LABEL " invalid diag matrix");
    }

    TEST_CASE(SCALAPACK_TRCON_LABEL ": negative order is rejected");
    {
        char norm = '1';
        char uplo = 'U';
        char diag = 'N';
        int n = -1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 1;
        int laux = 1;
        int info = 0;
        SCALAPACK_TRCON_RCOND_TYPE rcond = (SCALAPACK_TRCON_RCOND_TYPE)-1.0;
        SCALAPACK_TRCON_TYPE a[1] = {SCALAPACK_TRCON_VALUE(2.0, 0.0)};
        SCALAPACK_TRCON_TYPE expected[1] = {SCALAPACK_TRCON_VALUE(2.0, 0.0)};
        SCALAPACK_TRCON_WORK_TYPE work[1] = {0};
        SCALAPACK_TRCON_AUX_TYPE aux[1] = {0};

        SCALAPACK_TRCON_CALL(&norm, &uplo, &diag, &n, a, &ia, &ja, desca,
                             &rcond, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(-4, info, SCALAPACK_TRCON_LABEL " negative n info");
        SCALAPACK_TRCON_ASSERT_RCOND(rcond, 0.0, SCALAPACK_TRCON_LABEL " negative n rcond");
        trcon_assert_matrix_eq(a, expected, 1, SCALAPACK_TRCON_LABEL " negative n matrix");
    }

    TEST_CASE(SCALAPACK_TRCON_LABEL ": descriptor offsets do not affect exact rcond");
    {
        char norm = '1';
        char uplo = 'U';
        char diag = 'N';
        int n = 2;
        int ia = 5;
        int ja = 8;
        int desca[9] = {9, 8, 7, 6, 5, 4, 3, 2, 1};
        int lwork = 2;
        int laux = 2;
        int info = -123;
        SCALAPACK_TRCON_RCOND_TYPE rcond = (SCALAPACK_TRCON_RCOND_TYPE)-1.0;
        SCALAPACK_TRCON_TYPE a[4] = {
            SCALAPACK_TRCON_VALUE(2.0, 0.0),
            SCALAPACK_TRCON_VALUE(0.0, 0.0),
            SCALAPACK_TRCON_VALUE(0.0, 0.0),
            SCALAPACK_TRCON_VALUE(4.0, 0.0)
        };
        SCALAPACK_TRCON_TYPE expected[4] = {
            SCALAPACK_TRCON_VALUE(2.0, 0.0),
            SCALAPACK_TRCON_VALUE(0.0, 0.0),
            SCALAPACK_TRCON_VALUE(0.0, 0.0),
            SCALAPACK_TRCON_VALUE(4.0, 0.0)
        };
        SCALAPACK_TRCON_WORK_TYPE work[2] = {0};
        SCALAPACK_TRCON_AUX_TYPE aux[2] = {0};

        SCALAPACK_TRCON_CALL(&norm, &uplo, &diag, &n, a, &ia, &ja, desca,
                             &rcond, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_TRCON_LABEL " exact rcond info");
        SCALAPACK_TRCON_ASSERT_RCOND(rcond, 0.5, SCALAPACK_TRCON_LABEL " exact rcond");
        trcon_assert_matrix_eq(a, expected, 4, SCALAPACK_TRCON_LABEL " exact rcond matrix");
    }

    TEST_CASE(SCALAPACK_TRCON_LABEL ": singular matrix returns zero rcond");
    {
        char norm = '1';
        char uplo = 'U';
        char diag = 'N';
        int n = 2;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int lwork = 2;
        int laux = 2;
        int info = -123;
        SCALAPACK_TRCON_RCOND_TYPE rcond = (SCALAPACK_TRCON_RCOND_TYPE)-1.0;
        SCALAPACK_TRCON_TYPE a[4] = {
            SCALAPACK_TRCON_VALUE(2.0, 0.0),
            SCALAPACK_TRCON_VALUE(0.0, 0.0),
            SCALAPACK_TRCON_VALUE(0.0, 0.0),
            SCALAPACK_TRCON_VALUE(0.0, 0.0)
        };
        SCALAPACK_TRCON_TYPE expected[4] = {
            SCALAPACK_TRCON_VALUE(2.0, 0.0),
            SCALAPACK_TRCON_VALUE(0.0, 0.0),
            SCALAPACK_TRCON_VALUE(0.0, 0.0),
            SCALAPACK_TRCON_VALUE(0.0, 0.0)
        };
        SCALAPACK_TRCON_WORK_TYPE work[2] = {0};
        SCALAPACK_TRCON_AUX_TYPE aux[2] = {0};

        SCALAPACK_TRCON_CALL(&norm, &uplo, &diag, &n, a, &ia, &ja, desca,
                             &rcond, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_TRCON_LABEL " singular info");
        SCALAPACK_TRCON_ASSERT_RCOND(rcond, 0.0, SCALAPACK_TRCON_LABEL " singular rcond");
        trcon_assert_matrix_eq(a, expected, 4, SCALAPACK_TRCON_LABEL " singular matrix");
    }
}

int main(void) {
    srand(42);
    test_trcon_basic();
    print_test_summary(SCALAPACK_TRCON_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#undef SCALAPACK_TRCON_CALL
#undef SCALAPACK_TRCON_ASSERT_RCOND
#undef SCALAPACK_TRCON_ASSERT_EQ
#undef SCALAPACK_TRCON_VALUE
#undef SCALAPACK_TRCON_RCOND_TYPE
#undef SCALAPACK_TRCON_AUX_TYPE
#undef SCALAPACK_TRCON_WORK_TYPE
#undef SCALAPACK_TRCON_TYPE
#undef SCALAPACK_TRCON_LABEL
