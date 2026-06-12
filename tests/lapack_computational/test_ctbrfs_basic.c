#include "../test_common.h"
#include <blas_reference.h>

#define TBRFS_LABEL "ctbrfs"
#define TBRFS_COMPLEX_TYPE float _Complex
#define TBRFS_REAL_TYPE float
#define TBRFS_CALL ctbrfs_
#define TBRFS_COMPLEX_ZERO (0.0F + 0.0F * _Complex_I)
#define TBRFS_COMPLEX_TWO (2.0F + 0.0F * _Complex_I)
#define TBRFS_COMPLEX_FOUR (4.0F + 0.0F * _Complex_I)
#define TBRFS_REAL_ZERO 0.0F
#define TBRFS_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0E-5F, (label))

#include "tbrfs_complex_test_template.h"

static void test_ctbrfs_refinement_cases(void) {
    TEST_CASE("ctbrfs: upper non-transposed band refinement corrects the solution");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        int ldab = 2;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        float rwork[2] = {0.0F, 0.0F};
        float _Complex ab[4] = {0.0F + 0.0F * _Complex_I, 2.0F + 0.0F * _Complex_I,
                                1.0F + 0.0F * _Complex_I, 4.0F + 0.0F * _Complex_I};
        float _Complex b[2] = {4.0F + 0.0F * _Complex_I, 8.0F + 0.0F * _Complex_I};
        float _Complex x[2] = {0.5F + 0.0F * _Complex_I, 1.0F + 0.0F * _Complex_I};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[2] = {0.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I};

        ctbrfs_(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "ctbrfs upper correction info");
        ASSERT_TRUE(ieee_equal_complex_float(x[0], 1.0F + 0.0F * _Complex_I, 1.0E-6F), "ctbrfs upper x0");
        ASSERT_TRUE(ieee_equal_complex_float(x[1], 2.0F + 0.0F * _Complex_I, 1.0E-6F), "ctbrfs upper x1");
        ASSERT_EQ_FLT(ferr[0], 0.5F, 1.0E-6F, "ctbrfs upper ferr");
        ASSERT_EQ_FLT(berr[0], 1.0F / 3.0F, 1.0E-6F, "ctbrfs upper berr");
    }

    TEST_CASE("ctbrfs: lower conjugate-transposed band refinement corrects the solution");
    {
        char uplo = 'L';
        char trans = 'C';
        char diag = 'N';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        int ldab = 2;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        float rwork[2] = {0.0F, 0.0F};
        float _Complex ab[4] = {1.0F + 1.0F * _Complex_I, 1.0F + 0.0F * _Complex_I,
                                2.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I};
        float _Complex b[2] = {4.0F + 0.0F * _Complex_I, 4.0F + 0.0F * _Complex_I};
        float _Complex x[2] = {0.0F + 0.0F * _Complex_I, 2.0F + 0.0F * _Complex_I};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[2] = {0.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I};

        ctbrfs_(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "ctbrfs lower conjugate-transpose correction info");
        ASSERT_TRUE(ieee_equal_complex_float(x[0], 1.0F + 1.0F * _Complex_I, 1.0E-6F), "ctbrfs lower conj x0");
        ASSERT_TRUE(ieee_equal_complex_float(x[1], 2.0F + 0.0F * _Complex_I, 1.0E-6F), "ctbrfs lower conj x1");
        ASSERT_EQ_FLT(ferr[0], 0.70710677F, 1.0E-6F, "ctbrfs lower conj ferr");
        ASSERT_EQ_FLT(berr[0], 1.0F / 3.0F, 1.0E-6F, "ctbrfs lower conj berr");
    }
}

int main(void) {
    TBRFS_RUN_COMPLEX_TESTS();
    test_ctbrfs_refinement_cases();
    print_test_summary("ctbrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
