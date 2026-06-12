#ifndef SCALAPACK_TRTRI_LABEL
#error SCALAPACK_TRTRI_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_TRTRI_TYPE
#error SCALAPACK_TRTRI_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_TRTRI_VALUE
#error SCALAPACK_TRTRI_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_TRTRI_ASSERT_EQ
#error SCALAPACK_TRTRI_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_TRTRI_CALL
#error SCALAPACK_TRTRI_CALL must be defined before including this template.
#endif

#ifndef SCALAPACK_TRTRI_INVERSE_INPUT
#error SCALAPACK_TRTRI_INVERSE_INPUT must be defined before including this template.
#endif

#ifndef SCALAPACK_TRTRI_INVERSE_EXPECTED
#error SCALAPACK_TRTRI_INVERSE_EXPECTED must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void trtri_assert_matrix_eq(const SCALAPACK_TRTRI_TYPE *actual,
                                   const SCALAPACK_TRTRI_TYPE *expected,
                                   int length,
                                   const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_TRTRI_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_trtri_basic(void) {
    TEST_SUITE(SCALAPACK_TRTRI_LABEL " basic");

    TEST_CASE(SCALAPACK_TRTRI_LABEL ": n=0 quick-return preserves guards");
    {
        char uplo = 'U';
        char diag = 'N';
        int n = 0;
        int ia = 4;
        int ja = 7;
        int desca[9] = {0};
        int info = -123;
        SCALAPACK_TRTRI_TYPE a[1] = {SCALAPACK_TRTRI_VALUE(3.0, -1.0)};
        SCALAPACK_TRTRI_TYPE expected[1] = {SCALAPACK_TRTRI_VALUE(3.0, -1.0)};

        SCALAPACK_TRTRI_CALL(&uplo, &diag, &n, a, &ia, &ja, desca, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_TRTRI_LABEL " n=0 info");
        trtri_assert_matrix_eq(a, expected, 1, SCALAPACK_TRTRI_LABEL " n=0 matrix");
    }

    TEST_CASE(SCALAPACK_TRTRI_LABEL ": invalid uplo is rejected");
    {
        char uplo = 'X';
        char diag = 'N';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = 0;
        SCALAPACK_TRTRI_TYPE a[1] = {SCALAPACK_TRTRI_VALUE(2.0, 0.0)};
        SCALAPACK_TRTRI_TYPE expected[1] = {SCALAPACK_TRTRI_VALUE(2.0, 0.0)};

        SCALAPACK_TRTRI_CALL(&uplo, &diag, &n, a, &ia, &ja, desca, &info);

        ASSERT_EQ_INT(-1, info, SCALAPACK_TRTRI_LABEL " invalid uplo info");
        trtri_assert_matrix_eq(a, expected, 1, SCALAPACK_TRTRI_LABEL " invalid uplo matrix");
    }

    TEST_CASE(SCALAPACK_TRTRI_LABEL ": invalid diag is rejected");
    {
        char uplo = 'U';
        char diag = 'X';
        int n = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = 0;
        SCALAPACK_TRTRI_TYPE a[1] = {SCALAPACK_TRTRI_VALUE(2.0, 0.0)};
        SCALAPACK_TRTRI_TYPE expected[1] = {SCALAPACK_TRTRI_VALUE(2.0, 0.0)};

        SCALAPACK_TRTRI_CALL(&uplo, &diag, &n, a, &ia, &ja, desca, &info);

        ASSERT_EQ_INT(-2, info, SCALAPACK_TRTRI_LABEL " invalid diag info");
        trtri_assert_matrix_eq(a, expected, 1, SCALAPACK_TRTRI_LABEL " invalid diag matrix");
    }

    TEST_CASE(SCALAPACK_TRTRI_LABEL ": negative order is rejected");
    {
        char uplo = 'U';
        char diag = 'N';
        int n = -1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = 0;
        SCALAPACK_TRTRI_TYPE a[1] = {SCALAPACK_TRTRI_VALUE(2.0, 0.0)};
        SCALAPACK_TRTRI_TYPE expected[1] = {SCALAPACK_TRTRI_VALUE(2.0, 0.0)};

        SCALAPACK_TRTRI_CALL(&uplo, &diag, &n, a, &ia, &ja, desca, &info);

        ASSERT_EQ_INT(-3, info, SCALAPACK_TRTRI_LABEL " negative n info");
        trtri_assert_matrix_eq(a, expected, 1, SCALAPACK_TRTRI_LABEL " negative n matrix");
    }

    TEST_CASE(SCALAPACK_TRTRI_LABEL ": descriptor offsets do not affect exact inverse");
    {
        char uplo = 'U';
        char diag = 'N';
        int n = 2;
        int ia = 5;
        int ja = 8;
        int desca[9] = {9, 8, 7, 6, 5, 4, 3, 2, 1};
        int info = -123;
        SCALAPACK_TRTRI_TYPE a[4] = {SCALAPACK_TRTRI_INVERSE_INPUT};
        SCALAPACK_TRTRI_TYPE expected[4] = {SCALAPACK_TRTRI_INVERSE_EXPECTED};

        SCALAPACK_TRTRI_CALL(&uplo, &diag, &n, a, &ia, &ja, desca, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_TRTRI_LABEL " exact inverse info");
        trtri_assert_matrix_eq(a, expected, 4, SCALAPACK_TRTRI_LABEL " exact inverse matrix");
    }

    TEST_CASE(SCALAPACK_TRTRI_LABEL ": singular diagonal reports pivot failure");
    {
        char uplo = 'U';
        char diag = 'N';
        int n = 2;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int info = -123;
        SCALAPACK_TRTRI_TYPE a[4] = {
            SCALAPACK_TRTRI_VALUE(2.0, 0.0),
            SCALAPACK_TRTRI_VALUE(0.0, 0.0),
            SCALAPACK_TRTRI_VALUE(1.0, 0.0),
            SCALAPACK_TRTRI_VALUE(0.0, 0.0)
        };
        SCALAPACK_TRTRI_TYPE expected[4] = {
            SCALAPACK_TRTRI_VALUE(2.0, 0.0),
            SCALAPACK_TRTRI_VALUE(0.0, 0.0),
            SCALAPACK_TRTRI_VALUE(1.0, 0.0),
            SCALAPACK_TRTRI_VALUE(0.0, 0.0)
        };

        SCALAPACK_TRTRI_CALL(&uplo, &diag, &n, a, &ia, &ja, desca, &info);

        ASSERT_EQ_INT(2, info, SCALAPACK_TRTRI_LABEL " singular info");
        trtri_assert_matrix_eq(a, expected, 4, SCALAPACK_TRTRI_LABEL " singular matrix");
    }
}

int main(void) {
    srand(42);
    test_trtri_basic();
    print_test_summary(SCALAPACK_TRTRI_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
