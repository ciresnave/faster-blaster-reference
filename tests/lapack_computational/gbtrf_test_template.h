#ifndef GBTRF_FN
#error GBTRF_FN must be defined before including this template.
#endif

#ifndef GBTRF_LABEL
#error GBTRF_LABEL must be defined before including this template.
#endif

#ifndef GBTRF_MATRIX_TYPE
#error GBTRF_MATRIX_TYPE must be defined before including this template.
#endif

#ifndef GBTRF_MATRIX_VALUE
#error GBTRF_MATRIX_VALUE must be defined before including this template.
#endif

#ifndef GBTRF_ASSERT_MATRIX_EQ
#error GBTRF_ASSERT_MATRIX_EQ must be defined before including this template.
#endif

#include "../test_common.h"

static void test_quick_return_keeps_info_zero(void) {
    TEST_SUITE(GBTRF_LABEL " basic");
    TEST_CASE(GBTRF_LABEL ": n = 0 quick return keeps info zero");

    int m = 0;
    int n = 0;
    int kl = 0;
    int ku = 0;
    int ldab = 1;
    int ipiv[1] = { -1 };
    int info = -9;
    GBTRF_MATRIX_TYPE ab[1] = { GBTRF_MATRIX_VALUE(0.0, 0.0) };

    GBTRF_FN(&m, &n, &kl, &ku, ab, &ldab, ipiv, &info);

    ASSERT_EQ_INT(info, 0, GBTRF_LABEL " quick-return info");
}

static void test_invalid_ldab_reports_argument_six(void) {
    TEST_CASE(GBTRF_LABEL ": invalid ldab reports argument six");

    int m = 1;
    int n = 1;
    int kl = 1;
    int ku = 1;
    int ldab = 3;
    int ipiv[1] = { 0 };
    int info = -9;
    GBTRF_MATRIX_TYPE ab[3] = {
        GBTRF_MATRIX_VALUE(0.0, 0.0),
        GBTRF_MATRIX_VALUE(1.0, 0.0),
        GBTRF_MATRIX_VALUE(0.0, 0.0)
    };

    GBTRF_FN(&m, &n, &kl, &ku, ab, &ldab, ipiv, &info);

    ASSERT_EQ_INT(info, -6, GBTRF_LABEL " invalid-ldab info");
}

static void test_one_by_one_factorization_keeps_diagonal(void) {
    TEST_CASE(GBTRF_LABEL ": 1x1 diagonal factorization");

    int m = 1;
    int n = 1;
    int kl = 0;
    int ku = 0;
    int ldab = 1;
    int ipiv[1] = { 0 };
    int info = -9;
    GBTRF_MATRIX_TYPE ab[1] = { GBTRF_MATRIX_VALUE(4.0, 0.0) };

    GBTRF_FN(&m, &n, &kl, &ku, ab, &ldab, ipiv, &info);

    ASSERT_EQ_INT(info, 0, GBTRF_LABEL " factorization info");
    ASSERT_EQ_INT(ipiv[0], 1, GBTRF_LABEL " pivot index");
    GBTRF_ASSERT_MATRIX_EQ(ab[0], GBTRF_MATRIX_VALUE(4.0, 0.0), GBTRF_LABEL " stored factor");
}

static void test_zero_pivot_reports_first_column(void) {
    TEST_CASE(GBTRF_LABEL ": zero pivot reports first column");

    int m = 1;
    int n = 1;
    int kl = 0;
    int ku = 0;
    int ldab = 1;
    int ipiv[1] = { 0 };
    int info = -9;
    GBTRF_MATRIX_TYPE ab[1] = { GBTRF_MATRIX_VALUE(0.0, 0.0) };

    GBTRF_FN(&m, &n, &kl, &ku, ab, &ldab, ipiv, &info);

    ASSERT_EQ_INT(info, 1, GBTRF_LABEL " zero-pivot info");
    ASSERT_EQ_INT(ipiv[0], 1, GBTRF_LABEL " zero-pivot pivot index");
}

int main(void) {
    test_quick_return_keeps_info_zero();
    test_invalid_ldab_reports_argument_six();
    test_one_by_one_factorization_keeps_diagonal();
    test_zero_pivot_reports_first_column();
    print_test_summary(GBTRF_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
