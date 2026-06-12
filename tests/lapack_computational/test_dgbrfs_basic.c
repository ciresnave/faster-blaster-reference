#include "../test_common.h"
#include <blas_reference.h>

static void assert_dgbrfs_near(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

static void test_dgbrfs_refinement_cases(void) {
    TEST_CASE("dgbrfs_: non-transposed 2x2 band refinement corrects the solution");
    {
        char trans = 'N';
        int n = 2;
        int kl = 1;
        int ku = 1;
        int nrhs = 1;
        int ldab = 3;
        int ldafb = 4;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        int factor_info = -1;
        int ipiv[2] = {0, 0};
        double ab[6] = {0.0, 2.0, 3.0, 1.0, 4.0, 0.0};
        double afb[8] = {0.0, 0.0, 2.0, 3.0, 0.0, 1.0, 4.0, 0.0};
        double b[2] = {3.0, 7.0};
        double x[2] = {0.5, 1.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[2] = {0.0, 0.0};
        int iwork[2] = {0, 0};
        int m = n;

        dgbtrf_(&m, &n, &kl, &ku, afb, &ldafb, ipiv, &factor_info);
        ASSERT_EQ_INT(0, factor_info, "dgbrfs_ factorization info");

        dgbrfs_(&trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, b, &ldb, x, &ldx,
                ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dgbrfs_ non-transposed info");
        ASSERT_EQ_DBL(1.0, x[0], 1.0e-12, "dgbrfs_ non-transposed x0");
        ASSERT_EQ_DBL(1.0, x[1], 1.0e-12, "dgbrfs_ non-transposed x1");
        ASSERT_EQ_DBL(0.5, ferr[0], 1.0e-12, "dgbrfs_ non-transposed ferr");
        ASSERT_EQ_DBL(0.2, berr[0], 1.0e-12, "dgbrfs_ non-transposed berr");
    }

    TEST_CASE("dgbrfs_: transposed 2x2 band refinement corrects the solution");
    {
        char trans = 'T';
        int n = 2;
        int kl = 1;
        int ku = 1;
        int nrhs = 1;
        int ldab = 3;
        int ldafb = 4;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        int factor_info = -1;
        int ipiv[2] = {0, 0};
        double ab[6] = {0.0, 2.0, 3.0, 1.0, 4.0, 0.0};
        double afb[8] = {0.0, 0.0, 2.0, 3.0, 0.0, 1.0, 4.0, 0.0};
        double b[2] = {5.0, 5.0};
        double x[2] = {1.0, 0.5};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[2] = {0.0, 0.0};
        int iwork[2] = {0, 0};
        int m = n;

        dgbtrf_(&m, &n, &kl, &ku, afb, &ldafb, ipiv, &factor_info);
        ASSERT_EQ_INT(0, factor_info, "dgbrfs_ transposed factorization info");

        dgbrfs_(&trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, b, &ldb, x, &ldx,
                ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dgbrfs_ transposed info");
        ASSERT_EQ_DBL(1.0, x[0], 1.0e-12, "dgbrfs_ transposed x0");
        ASSERT_EQ_DBL(1.0, x[1], 1.0e-12, "dgbrfs_ transposed x1");
        ASSERT_EQ_DBL(0.5, ferr[0], 1.0e-12, "dgbrfs_ transposed ferr");
        ASSERT_EQ_DBL(0.25, berr[0], 1.0e-12, "dgbrfs_ transposed berr");
    }
}

#define GBRFS_FN dgbrfs_
#define GBRFS_LABEL "dgbrfs_"
#define GBRFS_REAL_TYPE double
#define GBRFS_ASSERT_NEAR(actual, expected, label) assert_dgbrfs_near((actual), (expected), (label))
#define GBRFS_EXTRA_TESTS test_dgbrfs_refinement_cases

#include "gbrfs_real_test_template.h"
