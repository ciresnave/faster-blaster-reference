#include "../test_common.h"
#include <blas_reference.h>

static void assert_zgbrfs_near(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

static void test_zgbrfs_refinement_cases(void) {
    TEST_CASE("zgbrfs_: non-transposed 2x2 band refinement corrects the solution");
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
        double _Complex ab[6] = {0.0 + 0.0 * _Complex_I, 2.0 + 0.0 * _Complex_I,
                     3.0 - 1.0 * _Complex_I, 1.0 + 0.0 * _Complex_I,
                     4.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex afb[8] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I,
                      2.0 + 0.0 * _Complex_I, 3.0 - 1.0 * _Complex_I,
                      0.0 + 0.0 * _Complex_I, 1.0 + 0.0 * _Complex_I,
                      4.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex b[2] = {3.0 + 0.0 * _Complex_I, 7.0 - 1.0 * _Complex_I};
        double _Complex x[2] = {0.5 + 0.0 * _Complex_I, 1.0 + 0.0 * _Complex_I};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double rwork[2] = {0.0, 0.0};
        int m = n;

        zgbtrf_(&m, &n, &kl, &ku, afb, &ldafb, ipiv, &factor_info);
        ASSERT_EQ_INT(0, factor_info, "zgbrfs_ factorization info");

        zgbrfs_(&trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, b, &ldb, x, &ldx,
                ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zgbrfs_ non-transposed info");
        ASSERT_EQ_DBL(1.0, creal(x[0]), 1.0e-12, "zgbrfs_ non-transposed x0 real");
        ASSERT_EQ_DBL(0.0, cimag(x[0]), 1.0e-12, "zgbrfs_ non-transposed x0 imag");
        ASSERT_EQ_DBL(1.0, creal(x[1]), 1.0e-12, "zgbrfs_ non-transposed x1 real");
        ASSERT_EQ_DBL(0.0, cimag(x[1]), 1.0e-12, "zgbrfs_ non-transposed x1 imag");
        ASSERT_EQ_DBL(0.5, ferr[0], 1.0e-12, "zgbrfs_ non-transposed ferr");
        ASSERT_EQ_DBL(0.2, berr[0], 1.0e-12, "zgbrfs_ non-transposed berr");
    }

    TEST_CASE("zgbrfs_: conjugate-transposed lower-band refinement corrects the solution");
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
        double _Complex ab[4] = {2.0 + 0.0 * _Complex_I, 3.0 - 1.0 * _Complex_I,
                     4.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex afb[6] = {0.0 + 0.0 * _Complex_I, 2.0 + 0.0 * _Complex_I,
                      3.0 - 1.0 * _Complex_I, 0.0 + 0.0 * _Complex_I,
                      4.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex b[2] = {5.0 + 1.0 * _Complex_I, 4.0 + 0.0 * _Complex_I};
        double _Complex x[2] = {1.0 + 0.0 * _Complex_I, 0.5 + 0.0 * _Complex_I};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double rwork[2] = {0.0, 0.0};
        int m = n;

        zgbtrf_(&m, &n, &kl, &ku, afb, &ldafb, ipiv, &factor_info);
        ASSERT_EQ_INT(0, factor_info, "zgbrfs_ conjugate factorization info");

        zgbrfs_(&trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, b, &ldb, x, &ldx,
                ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zgbrfs_ conjugate-transposed info");
        ASSERT_EQ_DBL(1.0, creal(x[0]), 1.0e-12, "zgbrfs_ conjugate-transposed x0 real");
        ASSERT_EQ_DBL(0.0, cimag(x[0]), 1.0e-12, "zgbrfs_ conjugate-transposed x0 imag");
        ASSERT_EQ_DBL(1.0, creal(x[1]), 1.0e-12, "zgbrfs_ conjugate-transposed x1 real");
        ASSERT_EQ_DBL(0.0, cimag(x[1]), 1.0e-12, "zgbrfs_ conjugate-transposed x1 imag");
        ASSERT_EQ_DBL(0.5, ferr[0], 1.0e-12, "zgbrfs_ conjugate-transposed ferr");
        ASSERT_EQ_DBL(1.0 / 3.0, berr[0], 1.0e-12, "zgbrfs_ conjugate-transposed berr");
    }
}

#define GBRFS_FN zgbrfs_
#define GBRFS_LABEL "zgbrfs_"
#define GBRFS_MATRIX_TYPE double _Complex
#define GBRFS_REAL_TYPE double
#define GBRFS_MATRIX_VALUE(real_part, imag_part)                                                                       \
    ((double _Complex)((double)(real_part) + (double)(imag_part) * _Complex_I))
#define GBRFS_ASSERT_NEAR(actual, expected, label) assert_zgbrfs_near((actual), (expected), (label))
#define GBRFS_EXTRA_TESTS test_zgbrfs_refinement_cases

#include "gbrfs_complex_test_template.h"
