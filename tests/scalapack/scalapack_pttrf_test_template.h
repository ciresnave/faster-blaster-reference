#ifndef SCALAPACK_PTTRF_LABEL
#error SCALAPACK_PTTRF_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRF_REAL_TYPE
#error SCALAPACK_PTTRF_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRF_TYPE
#error SCALAPACK_PTTRF_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRF_VALUE
#error SCALAPACK_PTTRF_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRF_REAL_VALUE
#error SCALAPACK_PTTRF_REAL_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRF_ASSERT_EQ
#error SCALAPACK_PTTRF_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRF_CALL
#error SCALAPACK_PTTRF_CALL must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRF_FACT_INPUT_D
#error SCALAPACK_PTTRF_FACT_INPUT_D must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRF_FACT_INPUT_E
#error SCALAPACK_PTTRF_FACT_INPUT_E must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRF_FACT_EXPECTED_D
#error SCALAPACK_PTTRF_FACT_EXPECTED_D must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRF_FACT_EXPECTED_E
#error SCALAPACK_PTTRF_FACT_EXPECTED_E must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRF_FAIL_INPUT_D
#error SCALAPACK_PTTRF_FAIL_INPUT_D must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRF_FAIL_INPUT_E
#error SCALAPACK_PTTRF_FAIL_INPUT_E must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRF_FAIL_EXPECTED_D
#error SCALAPACK_PTTRF_FAIL_EXPECTED_D must be defined before including this template.
#endif

#ifndef SCALAPACK_PTTRF_FAIL_EXPECTED_E
#error SCALAPACK_PTTRF_FAIL_EXPECTED_E must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void pttrf_assert_array_close(const SCALAPACK_PTTRF_TYPE *actual, const SCALAPACK_PTTRF_TYPE *expected,
                                     int length, const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PTTRF_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_pttrf_basic(void) {
    TEST_SUITE(SCALAPACK_PTTRF_LABEL " basic");

    TEST_CASE(SCALAPACK_PTTRF_LABEL ": n=0 quick-return preserves guards");
    {
        int n = 0;
        int info = -123;
        SCALAPACK_PTTRF_REAL_TYPE d[1] = {SCALAPACK_PTTRF_REAL_VALUE(4.0)};
        SCALAPACK_PTTRF_TYPE e[1] = {SCALAPACK_PTTRF_VALUE(2.0, -1.0)};
        SCALAPACK_PTTRF_REAL_TYPE expected_d[1] = {SCALAPACK_PTTRF_REAL_VALUE(4.0)};
        SCALAPACK_PTTRF_TYPE expected_e[1] = {SCALAPACK_PTTRF_VALUE(2.0, -1.0)};

        SCALAPACK_PTTRF_CALL(&n, d, e, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PTTRF_LABEL " n=0 info");
        ASSERT_EQ_DBL((double)d[0], (double)expected_d[0], 0.0, SCALAPACK_PTTRF_LABEL " n=0 d[0]");
        pttrf_assert_array_close(e, expected_e, 1, SCALAPACK_PTTRF_LABEL " n=0 e");
    }

    TEST_CASE(SCALAPACK_PTTRF_LABEL ": negative order reports argument error");
    {
        int n = -1;
        int info = 0;
        SCALAPACK_PTTRF_REAL_TYPE d[1] = {SCALAPACK_PTTRF_REAL_VALUE(4.0)};
        SCALAPACK_PTTRF_TYPE e[1] = {SCALAPACK_PTTRF_VALUE(2.0, -1.0)};
        SCALAPACK_PTTRF_REAL_TYPE expected_d[1] = {SCALAPACK_PTTRF_REAL_VALUE(4.0)};
        SCALAPACK_PTTRF_TYPE expected_e[1] = {SCALAPACK_PTTRF_VALUE(2.0, -1.0)};

        SCALAPACK_PTTRF_CALL(&n, d, e, &info);

        ASSERT_EQ_INT(-1, info, SCALAPACK_PTTRF_LABEL " negative n info");
        ASSERT_EQ_DBL((double)d[0], (double)expected_d[0], 0.0, SCALAPACK_PTTRF_LABEL " negative n d[0]");
        pttrf_assert_array_close(e, expected_e, 1, SCALAPACK_PTTRF_LABEL " negative n e");
    }

    TEST_CASE(SCALAPACK_PTTRF_LABEL ": 1x1 positive diagonal leaves data unchanged");
    {
        int n = 1;
        int info = -123;
        SCALAPACK_PTTRF_REAL_TYPE d[1] = {SCALAPACK_PTTRF_REAL_VALUE(4.0)};
        SCALAPACK_PTTRF_TYPE e[1] = {SCALAPACK_PTTRF_VALUE(9.0, -2.0)};
        SCALAPACK_PTTRF_TYPE expected_e[1] = {SCALAPACK_PTTRF_VALUE(9.0, -2.0)};

        SCALAPACK_PTTRF_CALL(&n, d, e, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PTTRF_LABEL " 1x1 info");
        ASSERT_EQ_DBL((double)d[0], 4.0, 0.0, SCALAPACK_PTTRF_LABEL " 1x1 diagonal");
        pttrf_assert_array_close(e, expected_e, 1, SCALAPACK_PTTRF_LABEL " 1x1 e");
    }

    TEST_CASE(SCALAPACK_PTTRF_LABEL ": 2x2 factorization matches LAPACK form");
    {
        int n = 2;
        int info = -123;
        SCALAPACK_PTTRF_REAL_TYPE d[2] = {SCALAPACK_PTTRF_FACT_INPUT_D};
        SCALAPACK_PTTRF_TYPE e[1] = {SCALAPACK_PTTRF_FACT_INPUT_E};
        SCALAPACK_PTTRF_REAL_TYPE expected_d[2] = {SCALAPACK_PTTRF_FACT_EXPECTED_D};
        SCALAPACK_PTTRF_TYPE expected_e[1] = {SCALAPACK_PTTRF_FACT_EXPECTED_E};

        SCALAPACK_PTTRF_CALL(&n, d, e, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PTTRF_LABEL " factorization info");
        ASSERT_EQ_DBL((double)d[0], (double)expected_d[0], 1.0e-12, SCALAPACK_PTTRF_LABEL " factorization d[0]");
        ASSERT_EQ_DBL((double)d[1], (double)expected_d[1], 1.0e-12, SCALAPACK_PTTRF_LABEL " factorization d[1]");
        pttrf_assert_array_close(e, expected_e, 1, SCALAPACK_PTTRF_LABEL " factorization e");
    }

    TEST_CASE(SCALAPACK_PTTRF_LABEL ": non-positive second pivot reports failure");
    {
        int n = 2;
        int info = -123;
        SCALAPACK_PTTRF_REAL_TYPE d[2] = {SCALAPACK_PTTRF_FAIL_INPUT_D};
        SCALAPACK_PTTRF_TYPE e[1] = {SCALAPACK_PTTRF_FAIL_INPUT_E};
        SCALAPACK_PTTRF_REAL_TYPE expected_d[2] = {SCALAPACK_PTTRF_FAIL_EXPECTED_D};
        SCALAPACK_PTTRF_TYPE expected_e[1] = {SCALAPACK_PTTRF_FAIL_EXPECTED_E};

        SCALAPACK_PTTRF_CALL(&n, d, e, &info);

        ASSERT_EQ_INT(2, info, SCALAPACK_PTTRF_LABEL " failure info");
        ASSERT_EQ_DBL((double)d[0], (double)expected_d[0], 1.0e-12, SCALAPACK_PTTRF_LABEL " failure d[0]");
        ASSERT_EQ_DBL((double)d[1], (double)expected_d[1], 1.0e-12, SCALAPACK_PTTRF_LABEL " failure d[1]");
        pttrf_assert_array_close(e, expected_e, 1, SCALAPACK_PTTRF_LABEL " failure e");
    }
}

int main(void) {
    srand(42);
    test_pttrf_basic();
    print_test_summary(SCALAPACK_PTTRF_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}