#ifndef GECON_FN
#error GECON_FN must be defined before including this template.
#endif

#ifndef GECON_LABEL
#error GECON_LABEL must be defined before including this template.
#endif

#ifndef GECON_MATRIX_TYPE
#error GECON_MATRIX_TYPE must be defined before including this template.
#endif

#ifndef GECON_REAL_TYPE
#error GECON_REAL_TYPE must be defined before including this template.
#endif

#ifndef GECON_WORK_TYPE
#error GECON_WORK_TYPE must be defined before including this template.
#endif

#ifndef GECON_A_VALUE
#error GECON_A_VALUE must be defined before including this template.
#endif

#ifndef GECON_ASSERT_NEAR
#error GECON_ASSERT_NEAR must be defined before including this template.
#endif

#ifndef GECON_DECLARE_AUX_WORK
#error GECON_DECLARE_AUX_WORK must be defined before including this template.
#endif

#ifndef GECON_CALL
#error GECON_CALL must be defined before including this template.
#endif

#include "../test_common.h"

static void test_zero_size_returns_unit_rcond(void) {
    TEST_SUITE(GECON_LABEL " basic");
    TEST_CASE(GECON_LABEL ": n = 0 quick return gives unit rcond");

    char norm = '1';
    int n = 0;
    int lda = 1;
    int info = -9;
    GECON_MATRIX_TYPE a[1] = { GECON_A_VALUE(0.0, 0.0) };
    GECON_REAL_TYPE anorm = (GECON_REAL_TYPE)2.0;
    GECON_REAL_TYPE rcond = (GECON_REAL_TYPE)-1.0;
    GECON_WORK_TYPE work[1] = { 0 };
    GECON_DECLARE_AUX_WORK(aux_work, 1);

    GECON_CALL(&norm, &n, a, &lda, &anorm, &rcond, work, aux_work, &info);

    ASSERT_EQ_INT(info, 0, GECON_LABEL " quick-return info");
    GECON_ASSERT_NEAR(rcond, (GECON_REAL_TYPE)1.0, GECON_LABEL " quick-return rcond");
}

static void test_invalid_norm_reports_argument_one(void) {
    TEST_CASE(GECON_LABEL ": invalid norm reports argument one");

    char norm = 'X';
    int n = 1;
    int lda = 1;
    int info = -9;
    GECON_MATRIX_TYPE a[1] = { GECON_A_VALUE(1.0, 0.0) };
    GECON_REAL_TYPE anorm = (GECON_REAL_TYPE)1.0;
    GECON_REAL_TYPE rcond = (GECON_REAL_TYPE)-1.0;
    GECON_WORK_TYPE work[1] = { 0 };
    GECON_DECLARE_AUX_WORK(aux_work, 1);

    GECON_CALL(&norm, &n, a, &lda, &anorm, &rcond, work, aux_work, &info);

    ASSERT_EQ_INT(info, -1, GECON_LABEL " invalid-norm info");
}

static void test_negative_order_reports_argument_two(void) {
    TEST_CASE(GECON_LABEL ": negative n reports argument two");

    char norm = '1';
    int n = -1;
    int lda = 1;
    int info = -9;
    GECON_MATRIX_TYPE a[1] = { GECON_A_VALUE(1.0, 0.0) };
    GECON_REAL_TYPE anorm = (GECON_REAL_TYPE)1.0;
    GECON_REAL_TYPE rcond = (GECON_REAL_TYPE)-1.0;
    GECON_WORK_TYPE work[1] = { 0 };
    GECON_DECLARE_AUX_WORK(aux_work, 1);

    GECON_CALL(&norm, &n, a, &lda, &anorm, &rcond, work, aux_work, &info);

    ASSERT_EQ_INT(info, -2, GECON_LABEL " negative-n info");
}

static void test_invalid_lda_reports_argument_four(void) {
    TEST_CASE(GECON_LABEL ": invalid lda reports argument four");

    char norm = '1';
    int n = 2;
    int lda = 1;
    int info = -9;
    GECON_MATRIX_TYPE a[2] = {
        GECON_A_VALUE(1.0, 0.0),
        GECON_A_VALUE(0.0, 0.0)
    };
    GECON_REAL_TYPE anorm = (GECON_REAL_TYPE)1.0;
    GECON_REAL_TYPE rcond = (GECON_REAL_TYPE)-1.0;
    GECON_WORK_TYPE work[2] = { 0 };
    GECON_DECLARE_AUX_WORK(aux_work, 2);

    GECON_CALL(&norm, &n, a, &lda, &anorm, &rcond, work, aux_work, &info);

    ASSERT_EQ_INT(info, -4, GECON_LABEL " invalid-lda info");
}

static void test_negative_anorm_reports_argument_five(void) {
    TEST_CASE(GECON_LABEL ": negative anorm reports argument five");

    char norm = '1';
    int n = 2;
    int lda = 2;
    int info = -9;
    GECON_MATRIX_TYPE a[4] = {
        GECON_A_VALUE(1.0, 0.0),
        GECON_A_VALUE(0.0, 0.0),
        GECON_A_VALUE(0.0, 0.0),
        GECON_A_VALUE(1.0, 0.0)
    };
    GECON_REAL_TYPE anorm = (GECON_REAL_TYPE)-1.0;
    GECON_REAL_TYPE rcond = (GECON_REAL_TYPE)-1.0;
    GECON_WORK_TYPE work[2] = { 0 };
    GECON_DECLARE_AUX_WORK(aux_work, 2);

    GECON_CALL(&norm, &n, a, &lda, &anorm, &rcond, work, aux_work, &info);

    ASSERT_EQ_INT(info, -5, GECON_LABEL " negative-anorm info");
}

static void test_one_norm_factorization_matches_expected_rcond(void) {
    TEST_CASE(GECON_LABEL ": one-norm estimate matches expected rcond");

    char norm = '1';
    int n = 3;
    int lda = 3;
    int info = -9;
    GECON_MATRIX_TYPE a[9] = {
        GECON_A_VALUE(1.0, 0.0),
        GECON_A_VALUE(0.0, 0.0),
        GECON_A_VALUE(0.0, 0.0),
        GECON_A_VALUE(2.0, 0.0),
        GECON_A_VALUE(1.0, 0.0),
        GECON_A_VALUE(0.0, 0.0),
        GECON_A_VALUE(0.0, 0.0),
        GECON_A_VALUE(3.0, 0.0),
        GECON_A_VALUE(1.0, 0.0)
    };
    GECON_REAL_TYPE anorm = (GECON_REAL_TYPE)4.0;
    GECON_REAL_TYPE rcond = (GECON_REAL_TYPE)-1.0;
    GECON_WORK_TYPE work[3] = { 0 };
    GECON_DECLARE_AUX_WORK(aux_work, 3);

    GECON_CALL(&norm, &n, a, &lda, &anorm, &rcond, work, aux_work, &info);

    ASSERT_EQ_INT(info, 0, GECON_LABEL " one-norm info");
    GECON_ASSERT_NEAR(rcond, (GECON_REAL_TYPE)(1.0 / 40.0), GECON_LABEL " one-norm rcond");
}

static void test_infinity_norm_factorization_matches_expected_rcond(void) {
    TEST_CASE(GECON_LABEL ": infinity-norm estimate matches expected rcond");

    char norm = 'I';
    int n = 3;
    int lda = 3;
    int info = -9;
    GECON_MATRIX_TYPE a[9] = {
        GECON_A_VALUE(1.0, 0.0),
        GECON_A_VALUE(0.0, 0.0),
        GECON_A_VALUE(0.0, 0.0),
        GECON_A_VALUE(2.0, 0.0),
        GECON_A_VALUE(1.0, 0.0),
        GECON_A_VALUE(0.0, 0.0),
        GECON_A_VALUE(0.0, 0.0),
        GECON_A_VALUE(3.0, 0.0),
        GECON_A_VALUE(1.0, 0.0)
    };
    GECON_REAL_TYPE anorm = (GECON_REAL_TYPE)4.0;
    GECON_REAL_TYPE rcond = (GECON_REAL_TYPE)-1.0;
    GECON_WORK_TYPE work[3] = { 0 };
    GECON_DECLARE_AUX_WORK(aux_work, 3);

    GECON_CALL(&norm, &n, a, &lda, &anorm, &rcond, work, aux_work, &info);

    ASSERT_EQ_INT(info, 0, GECON_LABEL " infinity-norm info");
    GECON_ASSERT_NEAR(rcond, (GECON_REAL_TYPE)(1.0 / 36.0), GECON_LABEL " infinity-norm rcond");
}

static void test_identity_factorization_has_unit_rcond(void) {
    TEST_CASE(GECON_LABEL ": identity factorization has unit rcond");

    char norm = '1';
    int n = 2;
    int lda = 2;
    int info = -9;
    GECON_MATRIX_TYPE a[4] = {
        GECON_A_VALUE(1.0, 0.0),
        GECON_A_VALUE(0.0, 0.0),
        GECON_A_VALUE(0.0, 0.0),
        GECON_A_VALUE(1.0, 0.0)
    };
    GECON_REAL_TYPE anorm = (GECON_REAL_TYPE)1.0;
    GECON_REAL_TYPE rcond = (GECON_REAL_TYPE)-1.0;
    GECON_WORK_TYPE work[2] = { 0 };
    GECON_DECLARE_AUX_WORK(aux_work, 2);

    GECON_CALL(&norm, &n, a, &lda, &anorm, &rcond, work, aux_work, &info);

    ASSERT_EQ_INT(info, 0, GECON_LABEL " identity info");
    GECON_ASSERT_NEAR(rcond, (GECON_REAL_TYPE)1.0, GECON_LABEL " identity rcond");
}

static void test_singular_factorization_has_zero_rcond(void) {
    TEST_CASE(GECON_LABEL ": singular factorization has zero rcond");

    char norm = '1';
    int n = 2;
    int lda = 2;
    int info = -9;
    GECON_MATRIX_TYPE a[4] = {
        GECON_A_VALUE(1.0, 0.0),
        GECON_A_VALUE(0.0, 0.0),
        GECON_A_VALUE(0.0, 0.0),
        GECON_A_VALUE(0.0, 0.0)
    };
    GECON_REAL_TYPE anorm = (GECON_REAL_TYPE)1.0;
    GECON_REAL_TYPE rcond = (GECON_REAL_TYPE)-1.0;
    GECON_WORK_TYPE work[2] = { 0 };
    GECON_DECLARE_AUX_WORK(aux_work, 2);

    GECON_CALL(&norm, &n, a, &lda, &anorm, &rcond, work, aux_work, &info);

    ASSERT_EQ_INT(info, 0, GECON_LABEL " singular info");
    GECON_ASSERT_NEAR(rcond, (GECON_REAL_TYPE)0.0, GECON_LABEL " singular rcond");
}

int main(void) {
    test_zero_size_returns_unit_rcond();
    test_invalid_norm_reports_argument_one();
    test_negative_order_reports_argument_two();
    test_invalid_lda_reports_argument_four();
    test_negative_anorm_reports_argument_five();
    test_one_norm_factorization_matches_expected_rcond();
    test_infinity_norm_factorization_matches_expected_rcond();
    test_identity_factorization_has_unit_rcond();
    test_singular_factorization_has_zero_rcond();
    print_test_summary(GECON_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
