#ifndef GBTRS_FN
#error GBTRS_FN must be defined before including this template.
#endif

#ifndef GBTRS_LABEL
#error GBTRS_LABEL must be defined before including this template.
#endif

#ifndef GBTRS_SCALAR_TYPE
#error GBTRS_SCALAR_TYPE must be defined before including this template.
#endif

#ifndef GBTRS_SCALAR_VALUE
#error GBTRS_SCALAR_VALUE must be defined before including this template.
#endif

#ifndef GBTRS_ASSERT_SCALAR_EQ
#error GBTRS_ASSERT_SCALAR_EQ must be defined before including this template.
#endif

#include "../test_common.h"

static void test_quick_return_keeps_info_zero(void) {
    TEST_SUITE(GBTRS_LABEL " basic");
    TEST_CASE(GBTRS_LABEL ": n = 0 quick return keeps info zero");

    char trans = 'N';
    int n = 0;
    int kl = 0;
    int ku = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldb = 1;
    int ipiv[1] = { 1 };
    int info = -9;
    GBTRS_SCALAR_TYPE ab[1] = { GBTRS_SCALAR_VALUE(1.0, 0.0) };
    GBTRS_SCALAR_TYPE b[1] = { GBTRS_SCALAR_VALUE(2.0, 0.0) };

    GBTRS_FN(&trans, &n, &kl, &ku, &nrhs, ab, &ldab, ipiv, b, &ldb, &info);

    ASSERT_EQ_INT(info, 0, GBTRS_LABEL " quick-return info");
}

static void test_invalid_trans_reports_argument_one(void) {
    TEST_CASE(GBTRS_LABEL ": invalid trans reports argument one");

    char trans = 'X';
    int n = 1;
    int kl = 0;
    int ku = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldb = 1;
    int ipiv[1] = { 1 };
    int info = -9;
    GBTRS_SCALAR_TYPE ab[1] = { GBTRS_SCALAR_VALUE(1.0, 0.0) };
    GBTRS_SCALAR_TYPE b[1] = { GBTRS_SCALAR_VALUE(2.0, 0.0) };

    GBTRS_FN(&trans, &n, &kl, &ku, &nrhs, ab, &ldab, ipiv, b, &ldb, &info);

    ASSERT_EQ_INT(info, -1, GBTRS_LABEL " invalid-trans info");
}

static void test_invalid_ldab_reports_argument_seven(void) {
    TEST_CASE(GBTRS_LABEL ": invalid ldab reports argument seven");

    char trans = 'N';
    int n = 1;
    int kl = 1;
    int ku = 1;
    int nrhs = 1;
    int ldab = 3;
    int ldb = 1;
    int ipiv[1] = { 1 };
    int info = -9;
    GBTRS_SCALAR_TYPE ab[3] = {
        GBTRS_SCALAR_VALUE(0.0, 0.0),
        GBTRS_SCALAR_VALUE(1.0, 0.0),
        GBTRS_SCALAR_VALUE(0.0, 0.0)
    };
    GBTRS_SCALAR_TYPE b[1] = { GBTRS_SCALAR_VALUE(2.0, 0.0) };

    GBTRS_FN(&trans, &n, &kl, &ku, &nrhs, ab, &ldab, ipiv, b, &ldb, &info);

    ASSERT_EQ_INT(info, -7, GBTRS_LABEL " invalid-ldab info");
}

static void test_invalid_ldb_reports_argument_ten(void) {
    TEST_CASE(GBTRS_LABEL ": invalid ldb reports argument ten");

    char trans = 'N';
    int n = 2;
    int kl = 0;
    int ku = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldb = 1;
    int ipiv[2] = { 1, 2 };
    int info = -9;
    GBTRS_SCALAR_TYPE ab[2] = {
        GBTRS_SCALAR_VALUE(1.0, 0.0),
        GBTRS_SCALAR_VALUE(1.0, 0.0)
    };
    GBTRS_SCALAR_TYPE b[2] = {
        GBTRS_SCALAR_VALUE(2.0, 0.0),
        GBTRS_SCALAR_VALUE(3.0, 0.0)
    };

    GBTRS_FN(&trans, &n, &kl, &ku, &nrhs, ab, &ldab, ipiv, b, &ldb, &info);

    ASSERT_EQ_INT(info, -10, GBTRS_LABEL " invalid-ldb info");
}

static void test_one_by_one_solve_returns_scaled_rhs(void) {
    TEST_CASE(GBTRS_LABEL ": 1x1 diagonal solve");

    char trans = 'N';
    int n = 1;
    int kl = 0;
    int ku = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldb = 1;
    int ipiv[1] = { 1 };
    int info = -9;
    GBTRS_SCALAR_TYPE ab[1] = { GBTRS_SCALAR_VALUE(4.0, 0.0) };
    GBTRS_SCALAR_TYPE b[1] = { GBTRS_SCALAR_VALUE(8.0, 0.0) };

    GBTRS_FN(&trans, &n, &kl, &ku, &nrhs, ab, &ldab, ipiv, b, &ldb, &info);

    ASSERT_EQ_INT(info, 0, GBTRS_LABEL " solve info");
    GBTRS_ASSERT_SCALAR_EQ(b[0], GBTRS_SCALAR_VALUE(2.0, 0.0), GBTRS_LABEL " solve result");
}

int main(void) {
    test_quick_return_keeps_info_zero();
    test_invalid_trans_reports_argument_one();
    test_invalid_ldab_reports_argument_seven();
    test_invalid_ldb_reports_argument_ten();
    test_one_by_one_solve_returns_scaled_rhs();
    print_test_summary(GBTRS_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
