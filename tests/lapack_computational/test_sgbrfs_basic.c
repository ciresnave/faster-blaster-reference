#include "../test_common.h"
#include <blas_reference.h>

static void assert_sgbrfs_near(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

static void test_sgbrfs_refinement_cases(void) {
    TEST_CASE("sgbrfs_: non-transposed 2x2 band refinement corrects the solution");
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
        float ab[6] = {0.0F, 2.0F, 3.0F, 1.0F, 4.0F, 0.0F};
        float afb[8] = {0.0F, 0.0F, 2.0F, 3.0F, 0.0F, 1.0F, 4.0F, 0.0F};
        float b[2] = {3.0F, 7.0F};
        float x[2] = {0.5F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};
        int iwork[2] = {0, 0};
        int m = n;

        sgbtrf_(&m, &n, &kl, &ku, afb, &ldafb, ipiv, &factor_info);
        ASSERT_EQ_INT(0, factor_info, "sgbrfs_ factorization info");

        sgbrfs_(&trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, b, &ldb, x, &ldx,
                ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "sgbrfs_ non-transposed info");
        ASSERT_EQ_FLT(1.0F, x[0], 1.0e-6F, "sgbrfs_ non-transposed x0");
        ASSERT_EQ_FLT(1.0F, x[1], 1.0e-6F, "sgbrfs_ non-transposed x1");
        ASSERT_EQ_FLT(0.5F, ferr[0], 1.0e-6F, "sgbrfs_ non-transposed ferr");
        ASSERT_EQ_FLT(0.2F, berr[0], 1.0e-6F, "sgbrfs_ non-transposed berr");
    }

    TEST_CASE("sgbrfs_: transposed 2x2 band refinement corrects the solution");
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
        float ab[6] = {0.0F, 2.0F, 3.0F, 1.0F, 4.0F, 0.0F};
        float afb[8] = {0.0F, 0.0F, 2.0F, 3.0F, 0.0F, 1.0F, 4.0F, 0.0F};
        float b[2] = {5.0F, 5.0F};
        float x[2] = {1.0F, 0.5F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};
        int iwork[2] = {0, 0};
        int m = n;

        sgbtrf_(&m, &n, &kl, &ku, afb, &ldafb, ipiv, &factor_info);
        ASSERT_EQ_INT(0, factor_info, "sgbrfs_ transposed factorization info");

        sgbrfs_(&trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, b, &ldb, x, &ldx,
                ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "sgbrfs_ transposed info");
        ASSERT_EQ_FLT(1.0F, x[0], 1.0e-6F, "sgbrfs_ transposed x0");
        ASSERT_EQ_FLT(1.0F, x[1], 1.0e-6F, "sgbrfs_ transposed x1");
        ASSERT_EQ_FLT(0.5F, ferr[0], 1.0e-6F, "sgbrfs_ transposed ferr");
        ASSERT_EQ_FLT(0.25F, berr[0], 1.0e-6F, "sgbrfs_ transposed berr");
    }
}

#define GBRFS_FN sgbrfs_
#define GBRFS_LABEL "sgbrfs_"
#define GBRFS_REAL_TYPE float
#define GBRFS_ASSERT_NEAR(actual, expected, label) assert_sgbrfs_near((actual), (expected), (label))
#define GBRFS_EXTRA_TESTS test_sgbrfs_refinement_cases

#include "gbrfs_real_test_template.h"
