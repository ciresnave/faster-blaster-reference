#ifndef GBCON_FN
#error GBCON_FN must be defined before including this template.
#endif

#ifndef GBCON_LABEL
#error GBCON_LABEL must be defined before including this template.
#endif

#ifndef GBCON_MATRIX_TYPE
#error GBCON_MATRIX_TYPE must be defined before including this template.
#endif

#ifndef GBCON_REAL_TYPE
#error GBCON_REAL_TYPE must be defined before including this template.
#endif

#ifndef GBCON_WORK_TYPE
#error GBCON_WORK_TYPE must be defined before including this template.
#endif

#ifndef GBCON_A_VALUE
#error GBCON_A_VALUE must be defined before including this template.
#endif

#ifndef GBCON_ASSERT_NEAR
#error GBCON_ASSERT_NEAR must be defined before including this template.
#endif

#include "../test_common.h"

static void test_zero_size_returns_unit_rcond(void) {
    TEST_SUITE(GBCON_LABEL " basic");
    TEST_CASE(GBCON_LABEL ": n = 0 quick return gives unit rcond");

    char norm = '1';
    int n = 0;
    int kl = 0;
    int ku = 0;
    int ldab = 1;
    int info = -9;
    int ipiv[1] = { 1 };
    GBCON_MATRIX_TYPE ab[1] = { GBCON_A_VALUE(0.0, 0.0) };
    GBCON_REAL_TYPE anorm = (GBCON_REAL_TYPE)2.0;
    GBCON_REAL_TYPE rcond = (GBCON_REAL_TYPE)-1.0;
    GBCON_WORK_TYPE work[1] = { 0 };
    int iwork[1] = { 0 };

    GBCON_FN(&norm, &n, &kl, &ku, ab, &ldab, ipiv, &anorm, &rcond, work, iwork, &info);

    ASSERT_EQ_INT(info, 0, GBCON_LABEL " quick-return info");
    GBCON_ASSERT_NEAR(rcond, (GBCON_REAL_TYPE)1.0, GBCON_LABEL " quick-return rcond");
}

static void test_invalid_ldab_reports_argument_six(void) {
    TEST_CASE(GBCON_LABEL ": invalid ldab reports argument six");

    char norm = '1';
    int n = 1;
    int kl = 1;
    int ku = 1;
    int ldab = 2;
    int info = -9;
    int ipiv[1] = { 1 };
    GBCON_MATRIX_TYPE ab[2] = {
        GBCON_A_VALUE(0.0, 0.0),
        GBCON_A_VALUE(1.0, 0.0)
    };
    GBCON_REAL_TYPE anorm = (GBCON_REAL_TYPE)1.0;
    GBCON_REAL_TYPE rcond = (GBCON_REAL_TYPE)-1.0;
    GBCON_WORK_TYPE work[1] = { 0 };
    int iwork[1] = { 0 };

    GBCON_FN(&norm, &n, &kl, &ku, ab, &ldab, ipiv, &anorm, &rcond, work, iwork, &info);

    ASSERT_EQ_INT(info, -6, GBCON_LABEL " invalid-ldab info");
}

static void test_negative_anorm_reports_argument_eight(void) {
    TEST_CASE(GBCON_LABEL ": negative anorm reports argument eight");

    char norm = '1';
    int n = 1;
    int kl = 0;
    int ku = 0;
    int ldab = 1;
    int info = -9;
    int ipiv[1] = { 1 };
    GBCON_MATRIX_TYPE ab[1] = { GBCON_A_VALUE(1.0, 0.0) };
    GBCON_REAL_TYPE anorm = (GBCON_REAL_TYPE)-1.0;
    GBCON_REAL_TYPE rcond = (GBCON_REAL_TYPE)-1.0;
    GBCON_WORK_TYPE work[1] = { 0 };
    int iwork[1] = { 0 };

    GBCON_FN(&norm, &n, &kl, &ku, ab, &ldab, ipiv, &anorm, &rcond, work, iwork, &info);

    ASSERT_EQ_INT(info, -8, GBCON_LABEL " negative-anorm info");
}

static void test_one_by_one_diagonal_factorization_has_unit_rcond(void) {
    TEST_CASE(GBCON_LABEL ": 1x1 diagonal factorization has unit rcond");

    char norm = '1';
    int n = 1;
    int kl = 0;
    int ku = 0;
    int ldab = 1;
    int info = -9;
    int ipiv[1] = { 1 };
    GBCON_MATRIX_TYPE ab[1] = { GBCON_A_VALUE(4.0, 0.0) };
    GBCON_REAL_TYPE anorm = (GBCON_REAL_TYPE)4.0;
    GBCON_REAL_TYPE rcond = (GBCON_REAL_TYPE)-1.0;
    GBCON_WORK_TYPE work[1] = { 0 };
    int iwork[1] = { 0 };

    GBCON_FN(&norm, &n, &kl, &ku, ab, &ldab, ipiv, &anorm, &rcond, work, iwork, &info);

    ASSERT_EQ_INT(info, 0, GBCON_LABEL " estimate info");
    GBCON_ASSERT_NEAR(rcond, (GBCON_REAL_TYPE)1.0, GBCON_LABEL " estimate rcond");
}

static void test_zero_diagonal_has_zero_rcond(void) {
    TEST_CASE(GBCON_LABEL ": zero diagonal has zero rcond");

    char norm = '1';
    int n = 1;
    int kl = 0;
    int ku = 0;
    int ldab = 1;
    int info = -9;
    int ipiv[1] = { 1 };
    GBCON_MATRIX_TYPE ab[1] = { GBCON_A_VALUE(0.0, 0.0) };
    GBCON_REAL_TYPE anorm = (GBCON_REAL_TYPE)4.0;
    GBCON_REAL_TYPE rcond = (GBCON_REAL_TYPE)-1.0;
    GBCON_WORK_TYPE work[1] = { 0 };
    int iwork[1] = { 0 };

    GBCON_FN(&norm, &n, &kl, &ku, ab, &ldab, ipiv, &anorm, &rcond, work, iwork, &info);

    ASSERT_EQ_INT(info, 0, GBCON_LABEL " singular info");
    GBCON_ASSERT_NEAR(rcond, (GBCON_REAL_TYPE)0.0, GBCON_LABEL " singular rcond");
}

int main(void) {
    test_zero_size_returns_unit_rcond();
    test_invalid_ldab_reports_argument_six();
    test_negative_anorm_reports_argument_eight();
    test_one_by_one_diagonal_factorization_has_unit_rcond();
    test_zero_diagonal_has_zero_rcond();
    print_test_summary(GBCON_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
