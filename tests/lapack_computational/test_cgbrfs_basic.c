#include "../test_common.h"
#include <blas_reference.h>

static void assert_cgbrfs_near(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

static void test_cgbrfs_refinement_cases(void) {
    TEST_CASE("cgbrfs_: non-transposed 2x2 band refinement corrects the solution");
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
        float _Complex ab[6] = {0.0F + 0.0F * _Complex_I, 2.0F + 0.0F * _Complex_I,
                    3.0F - 1.0F * _Complex_I, 1.0F + 0.0F * _Complex_I,
                    4.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I};
        float _Complex afb[8] = {0.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I,
                     2.0F + 0.0F * _Complex_I, 3.0F - 1.0F * _Complex_I,
                     0.0F + 0.0F * _Complex_I, 1.0F + 0.0F * _Complex_I,
                     4.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I};
        float _Complex b[2] = {3.0F + 0.0F * _Complex_I, 7.0F - 1.0F * _Complex_I};
        float _Complex x[2] = {0.5F + 0.0F * _Complex_I, 1.0F + 0.0F * _Complex_I};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[2] = {0.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I};
        float rwork[2] = {0.0F, 0.0F};
        int m = n;

        cgbtrf_(&m, &n, &kl, &ku, afb, &ldafb, ipiv, &factor_info);
        ASSERT_EQ_INT(0, factor_info, "cgbrfs_ factorization info");

        cgbrfs_(&trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, b, &ldb, x, &ldx,
                ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cgbrfs_ non-transposed info");
        ASSERT_EQ_FLT(1.0F, crealf(x[0]), 1.0e-6F, "cgbrfs_ non-transposed x0 real");
        ASSERT_EQ_FLT(0.0F, cimagf(x[0]), 1.0e-6F, "cgbrfs_ non-transposed x0 imag");
        ASSERT_EQ_FLT(1.0F, crealf(x[1]), 1.0e-6F, "cgbrfs_ non-transposed x1 real");
        ASSERT_EQ_FLT(0.0F, cimagf(x[1]), 1.0e-6F, "cgbrfs_ non-transposed x1 imag");
        ASSERT_EQ_FLT(0.5F, ferr[0], 1.0e-6F, "cgbrfs_ non-transposed ferr");
        ASSERT_EQ_FLT(0.2F, berr[0], 1.0e-6F, "cgbrfs_ non-transposed berr");
    }

    TEST_CASE("cgbrfs_: conjugate-transposed lower-band refinement corrects the solution");
    {
        char trans = 'C';
        int n = 2;
        int kl = 1;
        int ku = 0;
        int nrhs = 1;
        int ldab = 2;
        int ldafb = 3;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        int factor_info = -1;
        int ipiv[2] = {0, 0};
        float _Complex ab[4] = {2.0F + 0.0F * _Complex_I, 3.0F - 1.0F * _Complex_I,
                    4.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I};
        float _Complex afb[6] = {0.0F + 0.0F * _Complex_I, 2.0F + 0.0F * _Complex_I,
                     3.0F - 1.0F * _Complex_I, 0.0F + 0.0F * _Complex_I,
                     4.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I};
        float _Complex b[2] = {5.0F + 1.0F * _Complex_I, 4.0F + 0.0F * _Complex_I};
        float _Complex x[2] = {1.0F + 0.0F * _Complex_I, 0.5F + 0.0F * _Complex_I};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[2] = {0.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I};
        float rwork[2] = {0.0F, 0.0F};
        int m = n;

        cgbtrf_(&m, &n, &kl, &ku, afb, &ldafb, ipiv, &factor_info);
        ASSERT_EQ_INT(0, factor_info, "cgbrfs_ conjugate factorization info");

        cgbrfs_(&trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, b, &ldb, x, &ldx,
                ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cgbrfs_ conjugate-transposed info");
        ASSERT_EQ_FLT(1.0F, crealf(x[0]), 1.0e-6F, "cgbrfs_ conjugate-transposed x0 real");
        ASSERT_EQ_FLT(0.0F, cimagf(x[0]), 1.0e-6F, "cgbrfs_ conjugate-transposed x0 imag");
        ASSERT_EQ_FLT(1.0F, crealf(x[1]), 1.0e-6F, "cgbrfs_ conjugate-transposed x1 real");
        ASSERT_EQ_FLT(0.0F, cimagf(x[1]), 1.0e-6F, "cgbrfs_ conjugate-transposed x1 imag");
        ASSERT_EQ_FLT(0.5F, ferr[0], 1.0e-6F, "cgbrfs_ conjugate-transposed ferr");
        ASSERT_EQ_FLT(1.0F / 3.0F, berr[0], 1.0e-6F, "cgbrfs_ conjugate-transposed berr");
    }
}

#define GBRFS_FN cgbrfs_
#define GBRFS_LABEL "cgbrfs_"
#define GBRFS_MATRIX_TYPE float _Complex
#define GBRFS_REAL_TYPE float
#define GBRFS_MATRIX_VALUE(real_part, imag_part)                                                                       \
    ((float _Complex)((float)(real_part) + (float)(imag_part) * _Complex_I))
#define GBRFS_ASSERT_NEAR(actual, expected, label) assert_cgbrfs_near((actual), (expected), (label))
#define GBRFS_EXTRA_TESTS test_cgbrfs_refinement_cases

#include "gbrfs_complex_test_template.h"
