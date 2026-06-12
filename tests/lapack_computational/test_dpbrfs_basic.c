#include "../test_common.h"
#include <blas_reference.h>

#define PBRFS_LABEL "dpbrfs"
#define PBRFS_SCALAR_TYPE double
#define PBRFS_CALL dpbrfs_
#define PBRFS_ZERO 0.0
#define PBRFS_ONE 1.0
#define PBRFS_FOUR 4.0
#define PBRFS_EIGHT 8.0
#define PBRFS_NEG_ONE -1.0
#define PBRFS_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-12, (label))

#include "pbrfs_real_test_template.h"

static void test_dpbrfs_refinement_cases(void) {
    TEST_CASE("dpbrfs: 2x2 lower band refinement corrects the solution");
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
        int iwork[2] = {0, 0};
        double ab[4] = {4.0, 1.0, 3.0, 0.0};
        double afb[4] = {4.0, 1.0, 3.0, 0.0};
        double b[2] = {5.0, 4.0};
        double x[2] = {0.75, 1.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[2] = {0.0, 0.0};

        dpbtrf_(&uplo, &n, &kd, afb, &ldafb, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "dpbrfs lower factorization info");

        dpbrfs_(&uplo, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dpbrfs lower refinement info");
        ASSERT_EQ_DBL(x[0], 1.0, 1.0E-12, "dpbrfs lower x0");
        ASSERT_EQ_DBL(x[1], 1.0, 1.0E-12, "dpbrfs lower x1");
        ASSERT_EQ_DBL(ferr[0], 0.25, 1.0E-12, "dpbrfs lower ferr");
        ASSERT_EQ_DBL(berr[0], 1.0 / 9.0, 1.0E-12, "dpbrfs lower berr");
    }

    TEST_CASE("dpbrfs: 2x2 upper band refinement corrects the solution");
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
        int iwork[2] = {0, 0};
        double ab[4] = {0.0, 4.0, 1.0, 3.0};
        double afb[4] = {0.0, 4.0, 1.0, 3.0};
        double b[2] = {5.0, 4.0};
        double x[2] = {0.75, 1.0};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double work[2] = {0.0, 0.0};

        dpbtrf_(&uplo, &n, &kd, afb, &ldafb, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "dpbrfs upper factorization info");

        dpbrfs_(&uplo, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dpbrfs upper refinement info");
        ASSERT_EQ_DBL(x[0], 1.0, 1.0E-12, "dpbrfs upper x0");
        ASSERT_EQ_DBL(x[1], 1.0, 1.0E-12, "dpbrfs upper x1");
        ASSERT_EQ_DBL(ferr[0], 0.25, 1.0E-12, "dpbrfs upper ferr");
        ASSERT_EQ_DBL(berr[0], 1.0 / 9.0, 1.0E-12, "dpbrfs upper berr");
    }
}

int main(void) {
    PBRFS_RUN_REAL_TESTS();
    test_dpbrfs_refinement_cases();
    print_test_summary("dpbrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
