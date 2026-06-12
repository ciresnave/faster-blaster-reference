#ifndef SCALAPACK_PTTRS_LABEL
#error SCALAPACK_PTTRS_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRS_REAL_TYPE
#error SCALAPACK_PTTRS_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRS_TYPE
#error SCALAPACK_PTTRS_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRS_VALUE
#error SCALAPACK_PTTRS_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRS_REAL_VALUE
#error SCALAPACK_PTTRS_REAL_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRS_ASSERT_EQ
#error SCALAPACK_PTTRS_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRS_UPLO
#error SCALAPACK_PTTRS_UPLO must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRS_CALL
#error SCALAPACK_PTTRS_CALL must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRS_FACT_D
#error SCALAPACK_PTTRS_FACT_D must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRS_FACT_E
#error SCALAPACK_PTTRS_FACT_E must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRS_SOLVE_B
#error SCALAPACK_PTTRS_SOLVE_B must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRS_SOLVE_EXPECTED_B
#error SCALAPACK_PTTRS_SOLVE_EXPECTED_B must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRS_MULTI_B
#error SCALAPACK_PTTRS_MULTI_B must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRS_MULTI_EXPECTED_B
#error SCALAPACK_PTTRS_MULTI_EXPECTED_B must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRS_NEGATIVE_N_INFO
#error SCALAPACK_PTTRS_NEGATIVE_N_INFO must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRS_NEGATIVE_NRHS_INFO
#error SCALAPACK_PTTRS_NEGATIVE_NRHS_INFO must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void pttrs_assert_array_close(const SCALAPACK_PTTRS_TYPE *actual, const SCALAPACK_PTTRS_TYPE *expected,
                                     int length, const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PTTRS_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_pttrs_basic(void) {
    TEST_SUITE(SCALAPACK_PTTRS_LABEL " basic");

    TEST_CASE(SCALAPACK_PTTRS_LABEL ": n=0 quick-return preserves guards");
    {
        char uplo = SCALAPACK_PTTRS_UPLO;
        (void)uplo;
        int n = 0;
        int nrhs = 2;
        int je = 5;
        int ib = 7;
        int jb = 9;
        int lwork = 0;
        int descb[9] = {81, 82, 83, 84, 85, 86, 87, 88, 89};
        int info = -123;
        SCALAPACK_PTTRS_REAL_TYPE d[1] = {SCALAPACK_PTTRS_REAL_VALUE(4.0)};
        SCALAPACK_PTTRS_TYPE e[1] = {SCALAPACK_PTTRS_VALUE(2.0, -1.0)};
        SCALAPACK_PTTRS_TYPE b[1] = {SCALAPACK_PTTRS_VALUE(9.0, 3.0)};
        SCALAPACK_PTTRS_REAL_TYPE expected_d[1] = {SCALAPACK_PTTRS_REAL_VALUE(4.0)};
        SCALAPACK_PTTRS_TYPE expected_e[1] = {SCALAPACK_PTTRS_VALUE(2.0, -1.0)};
        SCALAPACK_PTTRS_TYPE expected_b[1] = {SCALAPACK_PTTRS_VALUE(9.0, 3.0)};
        SCALAPACK_PTTRS_TYPE work[1] = {SCALAPACK_PTTRS_VALUE(0.0, 0.0)};

        SCALAPACK_PTTRS_CALL(&uplo, &n, &nrhs, d, e, &je, b, &ib, &jb, descb, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PTTRS_LABEL " n=0 info");
        ASSERT_EQ_DBL((double)d[0], (double)expected_d[0], 0.0, SCALAPACK_PTTRS_LABEL " n=0 d[0]");
        pttrs_assert_array_close(e, expected_e, 1, SCALAPACK_PTTRS_LABEL " n=0 e");
        pttrs_assert_array_close(b, expected_b, 1, SCALAPACK_PTTRS_LABEL " n=0 b");
    }

    TEST_CASE(SCALAPACK_PTTRS_LABEL ": negative order reports argument error");
    {
        char uplo = SCALAPACK_PTTRS_UPLO;
        (void)uplo;
        int n = -1;
        int nrhs = 1;
        int je = 1;
        int ib = 1;
        int jb = 1;
        int lwork = 0;
        int descb[9] = {0};
        int info = 0;
        SCALAPACK_PTTRS_REAL_TYPE d[1] = {SCALAPACK_PTTRS_REAL_VALUE(4.0)};
        SCALAPACK_PTTRS_TYPE e[1] = {SCALAPACK_PTTRS_VALUE(1.0, 0.0)};
        SCALAPACK_PTTRS_TYPE b[1] = {SCALAPACK_PTTRS_VALUE(8.0, 0.0)};
        SCALAPACK_PTTRS_TYPE expected_b[1] = {SCALAPACK_PTTRS_VALUE(8.0, 0.0)};
        SCALAPACK_PTTRS_TYPE work[1] = {SCALAPACK_PTTRS_VALUE(0.0, 0.0)};

        SCALAPACK_PTTRS_CALL(&uplo, &n, &nrhs, d, e, &je, b, &ib, &jb, descb, work, &lwork, &info);

        ASSERT_EQ_INT(SCALAPACK_PTTRS_NEGATIVE_N_INFO, info, SCALAPACK_PTTRS_LABEL " negative n info");
        pttrs_assert_array_close(b, expected_b, 1, SCALAPACK_PTTRS_LABEL " negative n b");
    }

    TEST_CASE(SCALAPACK_PTTRS_LABEL ": negative nrhs reports argument error");
    {
        char uplo = SCALAPACK_PTTRS_UPLO;
        (void)uplo;
        int n = 1;
        int nrhs = -1;
        int je = 1;
        int ib = 1;
        int jb = 1;
        int lwork = 0;
        int descb[9] = {0};
        int info = 0;
        SCALAPACK_PTTRS_REAL_TYPE d[1] = {SCALAPACK_PTTRS_REAL_VALUE(4.0)};
        SCALAPACK_PTTRS_TYPE e[1] = {SCALAPACK_PTTRS_VALUE(1.0, 0.0)};
        SCALAPACK_PTTRS_TYPE b[1] = {SCALAPACK_PTTRS_VALUE(8.0, 0.0)};
        SCALAPACK_PTTRS_TYPE expected_b[1] = {SCALAPACK_PTTRS_VALUE(8.0, 0.0)};
        SCALAPACK_PTTRS_TYPE work[1] = {SCALAPACK_PTTRS_VALUE(0.0, 0.0)};

        SCALAPACK_PTTRS_CALL(&uplo, &n, &nrhs, d, e, &je, b, &ib, &jb, descb, work, &lwork, &info);

        ASSERT_EQ_INT(SCALAPACK_PTTRS_NEGATIVE_NRHS_INFO, info, SCALAPACK_PTTRS_LABEL " negative nrhs info");
        pttrs_assert_array_close(b, expected_b, 1, SCALAPACK_PTTRS_LABEL " negative nrhs b");
    }

#ifdef SCALAPACK_PTTRS_INVALID_UPLO_INFO
    TEST_CASE(SCALAPACK_PTTRS_LABEL ": invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        int je = 1;
        int ib = 1;
        int jb = 1;
        int lwork = 0;
        int descb[9] = {0};
        int info = 0;
        SCALAPACK_PTTRS_REAL_TYPE d[1] = {SCALAPACK_PTTRS_REAL_VALUE(4.0)};
        SCALAPACK_PTTRS_TYPE e[1] = {SCALAPACK_PTTRS_VALUE(1.0, -1.0)};
        SCALAPACK_PTTRS_TYPE b[1] = {SCALAPACK_PTTRS_VALUE(8.0, 4.0)};
        SCALAPACK_PTTRS_TYPE expected_b[1] = {SCALAPACK_PTTRS_VALUE(8.0, 4.0)};
        SCALAPACK_PTTRS_TYPE work[1] = {SCALAPACK_PTTRS_VALUE(0.0, 0.0)};

        SCALAPACK_PTTRS_CALL(&uplo, &n, &nrhs, d, e, &je, b, &ib, &jb, descb, work, &lwork, &info);

        ASSERT_EQ_INT(SCALAPACK_PTTRS_INVALID_UPLO_INFO, info, SCALAPACK_PTTRS_LABEL " invalid uplo info");
        pttrs_assert_array_close(b, expected_b, 1, SCALAPACK_PTTRS_LABEL " invalid uplo b");
    }
#endif

    TEST_CASE(SCALAPACK_PTTRS_LABEL ": descriptor offsets are ignored for factored 2x2 solve");
    {
        char uplo = SCALAPACK_PTTRS_UPLO;
        (void)uplo;
        int n = 2;
        int nrhs = 1;
        int je = 21;
        int ib = 23;
        int jb = 25;
        int lwork = 0;
        int descb[9] = {61, 62, 63, 64, 65, 66, 67, 68, 69};
        int info = -1;
        SCALAPACK_PTTRS_REAL_TYPE d[2] = {SCALAPACK_PTTRS_FACT_D};
        SCALAPACK_PTTRS_TYPE e[1] = {SCALAPACK_PTTRS_FACT_E};
        SCALAPACK_PTTRS_TYPE b[2] = {SCALAPACK_PTTRS_SOLVE_B};
        SCALAPACK_PTTRS_TYPE expected_b[2] = {SCALAPACK_PTTRS_SOLVE_EXPECTED_B};
        SCALAPACK_PTTRS_TYPE work[1] = {SCALAPACK_PTTRS_VALUE(0.0, 0.0)};

        SCALAPACK_PTTRS_CALL(&uplo, &n, &nrhs, d, e, &je, b, &ib, &jb, descb, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PTTRS_LABEL " descriptor-offset info");
        pttrs_assert_array_close(b, expected_b, 2, SCALAPACK_PTTRS_LABEL " descriptor-offset solution");
    }

    TEST_CASE(SCALAPACK_PTTRS_LABEL ": multiple right-hand sides solve exact factored system");
    {
        char uplo = SCALAPACK_PTTRS_UPLO;
        (void)uplo;
        int n = 2;
        int nrhs = 2;
        int je = 1;
        int ib = 1;
        int jb = 1;
        int lwork = 0;
        int descb[9] = {0};
        int info = -1;
        SCALAPACK_PTTRS_REAL_TYPE d[2] = {SCALAPACK_PTTRS_FACT_D};
        SCALAPACK_PTTRS_TYPE e[1] = {SCALAPACK_PTTRS_FACT_E};
        SCALAPACK_PTTRS_TYPE b[4] = {SCALAPACK_PTTRS_MULTI_B};
        SCALAPACK_PTTRS_TYPE expected_b[4] = {SCALAPACK_PTTRS_MULTI_EXPECTED_B};
        SCALAPACK_PTTRS_TYPE work[1] = {SCALAPACK_PTTRS_VALUE(0.0, 0.0)};

        SCALAPACK_PTTRS_CALL(&uplo, &n, &nrhs, d, e, &je, b, &ib, &jb, descb, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PTTRS_LABEL " multi-rhs info");
        pttrs_assert_array_close(b, expected_b, 4, SCALAPACK_PTTRS_LABEL " multi-rhs solution");
    }
}

int main(void) {
    srand(42);
    test_pttrs_basic();
    print_test_summary(SCALAPACK_PTTRS_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
