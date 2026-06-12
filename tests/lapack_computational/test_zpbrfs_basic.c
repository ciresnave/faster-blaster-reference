#include "../test_common.h"
#include <blas_reference.h>

#define PBRFS_LABEL "zpbrfs"
#define PBRFS_COMPLEX_TYPE double _Complex
#define PBRFS_REAL_TYPE double
#define PBRFS_CALL zpbrfs_
#define PBRFS_COMPLEX_FOUR 4.0
#define PBRFS_COMPLEX_EIGHT 8.0
#define PBRFS_COMPLEX_TWO 2.0
#define PBRFS_COMPLEX_ZERO 0.0
#define PBRFS_REAL_ZERO 0.0
#define PBRFS_REAL_NEG_ONE -1.0
#define PBRFS_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-12, (label))

#include "pbrfs_complex_test_template.h"

static double make_zpbrfs_expected_berr(void) {
    return 1.0 / (sqrt(26.0) + 3.0 + sqrt(2.0));
}

static void test_zpbrfs_refinement_cases(void) {
    TEST_CASE("zpbrfs: 2x2 lower band refinement corrects the solution");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        int ldab = 2;
        int ldafb = 2;
        int ldb = 2;
        int ldx = 2;
        int fact_info = -1;
        int info = -1;
        double _Complex ab[4] = {4.0, 1.0 - (1.0 * _Complex_I), 3.0, 0.0};
        double _Complex afb[4] = {4.0, 1.0 - (1.0 * _Complex_I), 3.0, 0.0};
        double _Complex b[2] = {5.0 + (1.0 * _Complex_I), 4.0 - (1.0 * _Complex_I)};
        double _Complex x[2] = {0.75, 1.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[2] = {0.0, 0.0};
        double rwork[2] = {0.0, 0.0};

        zpbtrf_(&uplo, &n, &kd, afb, &ldafb, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "zpbrfs lower factorization info");

        zpbrfs_(&uplo, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zpbrfs lower refinement info");
        ASSERT_EQ_DBL(creal(x[0]), 1.0, 1.0E-12, "zpbrfs lower x0 real");
        ASSERT_EQ_DBL(creal(x[1]), 1.0, 1.0E-12, "zpbrfs lower x1 real");
        ASSERT_EQ_DBL(ferr[0], 0.25, 1.0E-12, "zpbrfs lower ferr");
        ASSERT_EQ_DBL(berr[0], make_zpbrfs_expected_berr(), 1.0E-12, "zpbrfs lower berr");
    }

    TEST_CASE("zpbrfs: 2x2 upper band refinement corrects the solution");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        int ldab = 2;
        int ldafb = 2;
        int ldb = 2;
        int ldx = 2;
        int fact_info = -1;
        int info = -1;
        double _Complex ab[4] = {0.0, 4.0, 1.0 + (1.0 * _Complex_I), 3.0};
        double _Complex afb[4] = {0.0, 4.0, 1.0 + (1.0 * _Complex_I), 3.0};
        double _Complex b[2] = {5.0 + (1.0 * _Complex_I), 4.0 - (1.0 * _Complex_I)};
        double _Complex x[2] = {0.75, 1.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[2] = {0.0, 0.0};
        double rwork[2] = {0.0, 0.0};

        zpbtrf_(&uplo, &n, &kd, afb, &ldafb, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "zpbrfs upper factorization info");

        zpbrfs_(&uplo, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zpbrfs upper refinement info");
        ASSERT_EQ_DBL(creal(x[0]), 1.0, 1.0E-12, "zpbrfs upper x0 real");
        ASSERT_EQ_DBL(creal(x[1]), 1.0, 1.0E-12, "zpbrfs upper x1 real");
        ASSERT_EQ_DBL(ferr[0], 0.25, 1.0E-12, "zpbrfs upper ferr");
        ASSERT_EQ_DBL(berr[0], make_zpbrfs_expected_berr(), 1.0E-12, "zpbrfs upper berr");
    }
}

int main(void) {
    PBRFS_RUN_COMPLEX_TESTS();
    test_zpbrfs_refinement_cases();
    print_test_summary("zpbrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
