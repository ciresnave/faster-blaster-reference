#ifndef GBRFS_FN
#error GBRFS_FN must be defined before including this template.
#endif

#ifndef GBRFS_LABEL
#error GBRFS_LABEL must be defined before including this template.
#endif

#ifndef GBRFS_MATRIX_TYPE
#error GBRFS_MATRIX_TYPE must be defined before including this template.
#endif

#ifndef GBRFS_REAL_TYPE
#error GBRFS_REAL_TYPE must be defined before including this template.
#endif

#ifndef GBRFS_MATRIX_VALUE
#error GBRFS_MATRIX_VALUE must be defined before including this template.
#endif

#ifndef GBRFS_ASSERT_NEAR
#error GBRFS_ASSERT_NEAR must be defined before including this template.
#endif

#include "../test_common.h"

static void test_quick_return_sets_zero_estimates(void) {
    TEST_SUITE(GBRFS_LABEL " basic");
    TEST_CASE(GBRFS_LABEL ": n = 0 quick return zeros estimates");

    char trans = 'N';
    int n = 0;
    int kl = 0;
    int ku = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldafb = 1;
    int ldb = 1;
    int ldx = 1;
    int info = -9;
    int ipiv[1] = { 1 };
    GBRFS_MATRIX_TYPE ab[1] = { GBRFS_MATRIX_VALUE(1.0, 0.0) };
    GBRFS_MATRIX_TYPE afb[1] = { GBRFS_MATRIX_VALUE(1.0, 0.0) };
    GBRFS_MATRIX_TYPE b[1] = { GBRFS_MATRIX_VALUE(2.0, 0.0) };
    GBRFS_MATRIX_TYPE x[1] = { GBRFS_MATRIX_VALUE(2.0, 0.0) };
    GBRFS_REAL_TYPE ferr[1] = { (GBRFS_REAL_TYPE)-1.0 };
    GBRFS_REAL_TYPE berr[1] = { (GBRFS_REAL_TYPE)-1.0 };
    GBRFS_MATRIX_TYPE work[1] = { GBRFS_MATRIX_VALUE(0.0, 0.0) };
    GBRFS_REAL_TYPE rwork[1] = { (GBRFS_REAL_TYPE)0.0 };

    GBRFS_FN(&trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, b, &ldb, x, &ldx,
             ferr, berr, work, rwork, &info);

    ASSERT_EQ_INT(info, 0, GBRFS_LABEL " quick-return info");
    GBRFS_ASSERT_NEAR(ferr[0], (GBRFS_REAL_TYPE)0.0, GBRFS_LABEL " quick-return ferr");
    GBRFS_ASSERT_NEAR(berr[0], (GBRFS_REAL_TYPE)0.0, GBRFS_LABEL " quick-return berr");
}

static void test_invalid_trans_reports_argument_one(void) {
    TEST_CASE(GBRFS_LABEL ": invalid trans reports argument one");

    char trans = 'X';
    int n = 1;
    int kl = 0;
    int ku = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldafb = 1;
    int ldb = 1;
    int ldx = 1;
    int info = -9;
    int ipiv[1] = { 1 };
    GBRFS_MATRIX_TYPE ab[1] = { GBRFS_MATRIX_VALUE(1.0, 0.0) };
    GBRFS_MATRIX_TYPE afb[1] = { GBRFS_MATRIX_VALUE(1.0, 0.0) };
    GBRFS_MATRIX_TYPE b[1] = { GBRFS_MATRIX_VALUE(2.0, 0.0) };
    GBRFS_MATRIX_TYPE x[1] = { GBRFS_MATRIX_VALUE(2.0, 0.0) };
    GBRFS_REAL_TYPE ferr[1] = { (GBRFS_REAL_TYPE)-1.0 };
    GBRFS_REAL_TYPE berr[1] = { (GBRFS_REAL_TYPE)-1.0 };
    GBRFS_MATRIX_TYPE work[1] = { GBRFS_MATRIX_VALUE(0.0, 0.0) };
    GBRFS_REAL_TYPE rwork[1] = { (GBRFS_REAL_TYPE)0.0 };

    GBRFS_FN(&trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, b, &ldb, x, &ldx,
             ferr, berr, work, rwork, &info);

    ASSERT_EQ_INT(info, -1, GBRFS_LABEL " invalid-trans info");
}

static void test_invalid_ldb_reports_argument_twelve(void) {
    TEST_CASE(GBRFS_LABEL ": invalid ldb reports argument twelve");

    char trans = 'N';
    int n = 2;
    int kl = 0;
    int ku = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldafb = 1;
    int ldb = 1;
    int ldx = 2;
    int info = -9;
    int ipiv[2] = { 1, 2 };
    GBRFS_MATRIX_TYPE ab[2] = { GBRFS_MATRIX_VALUE(1.0, 0.0), GBRFS_MATRIX_VALUE(1.0, 0.0) };
    GBRFS_MATRIX_TYPE afb[2] = { GBRFS_MATRIX_VALUE(1.0, 0.0), GBRFS_MATRIX_VALUE(1.0, 0.0) };
    GBRFS_MATRIX_TYPE b[2] = { GBRFS_MATRIX_VALUE(2.0, 0.0), GBRFS_MATRIX_VALUE(3.0, 0.0) };
    GBRFS_MATRIX_TYPE x[2] = { GBRFS_MATRIX_VALUE(2.0, 0.0), GBRFS_MATRIX_VALUE(3.0, 0.0) };
    GBRFS_REAL_TYPE ferr[1] = { (GBRFS_REAL_TYPE)-1.0 };
    GBRFS_REAL_TYPE berr[1] = { (GBRFS_REAL_TYPE)-1.0 };
    GBRFS_MATRIX_TYPE work[1] = { GBRFS_MATRIX_VALUE(0.0, 0.0) };
    GBRFS_REAL_TYPE rwork[1] = { (GBRFS_REAL_TYPE)0.0 };

    GBRFS_FN(&trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, b, &ldb, x, &ldx,
             ferr, berr, work, rwork, &info);

    ASSERT_EQ_INT(info, -12, GBRFS_LABEL " invalid-ldb info");
}

static void test_invalid_ldx_reports_argument_fourteen(void) {
    TEST_CASE(GBRFS_LABEL ": invalid ldx reports argument fourteen");

    char trans = 'N';
    int n = 2;
    int kl = 0;
    int ku = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldafb = 1;
    int ldb = 2;
    int ldx = 1;
    int info = -9;
    int ipiv[2] = { 1, 2 };
    GBRFS_MATRIX_TYPE ab[2] = { GBRFS_MATRIX_VALUE(1.0, 0.0), GBRFS_MATRIX_VALUE(1.0, 0.0) };
    GBRFS_MATRIX_TYPE afb[2] = { GBRFS_MATRIX_VALUE(1.0, 0.0), GBRFS_MATRIX_VALUE(1.0, 0.0) };
    GBRFS_MATRIX_TYPE b[2] = { GBRFS_MATRIX_VALUE(2.0, 0.0), GBRFS_MATRIX_VALUE(3.0, 0.0) };
    GBRFS_MATRIX_TYPE x[2] = { GBRFS_MATRIX_VALUE(2.0, 0.0), GBRFS_MATRIX_VALUE(3.0, 0.0) };
    GBRFS_REAL_TYPE ferr[1] = { (GBRFS_REAL_TYPE)-1.0 };
    GBRFS_REAL_TYPE berr[1] = { (GBRFS_REAL_TYPE)-1.0 };
    GBRFS_MATRIX_TYPE work[1] = { GBRFS_MATRIX_VALUE(0.0, 0.0) };
    GBRFS_REAL_TYPE rwork[1] = { (GBRFS_REAL_TYPE)0.0 };

    GBRFS_FN(&trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, b, &ldb, x, &ldx,
             ferr, berr, work, rwork, &info);

    ASSERT_EQ_INT(info, -14, GBRFS_LABEL " invalid-ldx info");
}

static void test_exact_one_by_one_solution_has_zero_estimates(void) {
    TEST_CASE(GBRFS_LABEL ": exact 1x1 solution has zero estimates");

    char trans = 'N';
    int n = 1;
    int kl = 0;
    int ku = 0;
    int nrhs = 1;
    int ldab = 1;
    int ldafb = 1;
    int ldb = 1;
    int ldx = 1;
    int info = -9;
    int ipiv[1] = { 1 };
    GBRFS_MATRIX_TYPE ab[1] = { GBRFS_MATRIX_VALUE(4.0, 0.0) };
    GBRFS_MATRIX_TYPE afb[1] = { GBRFS_MATRIX_VALUE(4.0, 0.0) };
    GBRFS_MATRIX_TYPE b[1] = { GBRFS_MATRIX_VALUE(8.0, 0.0) };
    GBRFS_MATRIX_TYPE x[1] = { GBRFS_MATRIX_VALUE(2.0, 0.0) };
    GBRFS_REAL_TYPE ferr[1] = { (GBRFS_REAL_TYPE)-1.0 };
    GBRFS_REAL_TYPE berr[1] = { (GBRFS_REAL_TYPE)-1.0 };
    GBRFS_MATRIX_TYPE work[1] = { GBRFS_MATRIX_VALUE(0.0, 0.0) };
    GBRFS_REAL_TYPE rwork[1] = { (GBRFS_REAL_TYPE)0.0 };

    GBRFS_FN(&trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, b, &ldb, x, &ldx,
             ferr, berr, work, rwork, &info);

    ASSERT_EQ_INT(info, 0, GBRFS_LABEL " exact-solution info");
    GBRFS_ASSERT_NEAR(ferr[0], (GBRFS_REAL_TYPE)0.0, GBRFS_LABEL " exact-solution ferr");
    GBRFS_ASSERT_NEAR(berr[0], (GBRFS_REAL_TYPE)0.0, GBRFS_LABEL " exact-solution berr");
}

int main(void) {
    test_quick_return_sets_zero_estimates();
    test_invalid_trans_reports_argument_one();
    test_invalid_ldb_reports_argument_twelve();
    test_invalid_ldx_reports_argument_fourteen();
    test_exact_one_by_one_solution_has_zero_estimates();
#ifdef GBRFS_EXTRA_TESTS
    GBRFS_EXTRA_TESTS();
#endif
    print_test_summary(GBRFS_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
