#include "../test_common.h"
#include <blas_reference.h>

#define TBRFS_LABEL "ztbrfs"
#define TBRFS_COMPLEX_TYPE double _Complex
#define TBRFS_REAL_TYPE double
#define TBRFS_CALL ztbrfs_
#define TBRFS_COMPLEX_ZERO (0.0 + 0.0 * _Complex_I)
#define TBRFS_COMPLEX_TWO (2.0 + 0.0 * _Complex_I)
#define TBRFS_COMPLEX_FOUR (4.0 + 0.0 * _Complex_I)
#define TBRFS_REAL_ZERO 0.0
#define TBRFS_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-12, (label))

#include "tbrfs_complex_test_template.h"

static void test_ztbrfs_refinement_cases(void) {
    TEST_CASE("ztbrfs: upper non-transposed band refinement corrects the solution");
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
        double rwork[2] = {0.0, 0.0};
        double _Complex ab[4] = {0.0 + 0.0 * _Complex_I, 2.0 + 0.0 * _Complex_I,
                                 1.0 + 0.0 * _Complex_I, 4.0 + 0.0 * _Complex_I};
        double _Complex b[2] = {4.0 + 0.0 * _Complex_I, 8.0 + 0.0 * _Complex_I};
        double _Complex x[2] = {0.5 + 0.0 * _Complex_I, 1.0 + 0.0 * _Complex_I};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};

        ztbrfs_(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "ztbrfs upper correction info");
        ASSERT_TRUE(ieee_equal_complex_double(x[0], 1.0 + 0.0 * _Complex_I, 1.0E-12), "ztbrfs upper x0");
        ASSERT_TRUE(ieee_equal_complex_double(x[1], 2.0 + 0.0 * _Complex_I, 1.0E-12), "ztbrfs upper x1");
        ASSERT_EQ_DBL(ferr[0], 0.5, 1.0E-12, "ztbrfs upper ferr");
        ASSERT_EQ_DBL(berr[0], 1.0 / 3.0, 1.0E-12, "ztbrfs upper berr");
    }

    TEST_CASE("ztbrfs: lower conjugate-transposed band refinement corrects the solution");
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
        double rwork[2] = {0.0, 0.0};
        double _Complex ab[4] = {1.0 + 1.0 * _Complex_I, 1.0 + 0.0 * _Complex_I,
                                 2.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex b[2] = {4.0 + 0.0 * _Complex_I, 4.0 + 0.0 * _Complex_I};
        double _Complex x[2] = {0.0 + 0.0 * _Complex_I, 2.0 + 0.0 * _Complex_I};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};

        ztbrfs_(&uplo, &trans, &diag, &n, &kd, &nrhs, ab, &ldab, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "ztbrfs lower conjugate-transpose correction info");
        ASSERT_TRUE(ieee_equal_complex_double(x[0], 1.0 + 1.0 * _Complex_I, 1.0E-12), "ztbrfs lower conj x0");
        ASSERT_TRUE(ieee_equal_complex_double(x[1], 2.0 + 0.0 * _Complex_I, 1.0E-12), "ztbrfs lower conj x1");
        ASSERT_EQ_DBL(ferr[0], 0.7071067811865476, 1.0E-12, "ztbrfs lower conj ferr");
        ASSERT_EQ_DBL(berr[0], 1.0 / 3.0, 1.0E-12, "ztbrfs lower conj berr");
    }
}

int main(void) {
    TBRFS_RUN_COMPLEX_TESTS();
    test_ztbrfs_refinement_cases();
    print_test_summary("ztbrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
