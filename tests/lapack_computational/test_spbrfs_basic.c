#include "../test_common.h"
#include <blas_reference.h>

#define PBRFS_LABEL "spbrfs"
#define PBRFS_SCALAR_TYPE float
#define PBRFS_CALL spbrfs_
#define PBRFS_ZERO 0.0F
#define PBRFS_ONE 1.0F
#define PBRFS_FOUR 4.0F
#define PBRFS_EIGHT 8.0F
#define PBRFS_NEG_ONE -1.0F
#define PBRFS_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0E-7F, (label))

#include "pbrfs_real_test_template.h"

static void test_spbrfs_refinement_cases(void) {
    TEST_CASE("spbrfs: 2x2 lower band refinement corrects the solution");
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
        float ab[4] = {4.0F, 1.0F, 3.0F, 0.0F};
        float afb[4] = {4.0F, 1.0F, 3.0F, 0.0F};
        float b[2] = {5.0F, 4.0F};
        float x[2] = {0.75F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};

        spbtrf_(&uplo, &n, &kd, afb, &ldafb, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "spbrfs lower factorization info");

        spbrfs_(&uplo, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "spbrfs lower refinement info");
        ASSERT_EQ_FLT(x[0], 1.0F, 1.0E-6F, "spbrfs lower x0");
        ASSERT_EQ_FLT(x[1], 1.0F, 1.0E-6F, "spbrfs lower x1");
        ASSERT_EQ_FLT(ferr[0], 0.25F, 1.0E-6F, "spbrfs lower ferr");
        ASSERT_EQ_FLT(berr[0], 1.0F / 9.0F, 1.0E-6F, "spbrfs lower berr");
    }

    TEST_CASE("spbrfs: 2x2 upper band refinement corrects the solution");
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
        float ab[4] = {0.0F, 4.0F, 1.0F, 3.0F};
        float afb[4] = {0.0F, 4.0F, 1.0F, 3.0F};
        float b[2] = {5.0F, 4.0F};
        float x[2] = {0.75F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float work[2] = {0.0F, 0.0F};

        spbtrf_(&uplo, &n, &kd, afb, &ldafb, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "spbrfs upper factorization info");

        spbrfs_(&uplo, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "spbrfs upper refinement info");
        ASSERT_EQ_FLT(x[0], 1.0F, 1.0E-6F, "spbrfs upper x0");
        ASSERT_EQ_FLT(x[1], 1.0F, 1.0E-6F, "spbrfs upper x1");
        ASSERT_EQ_FLT(ferr[0], 0.25F, 1.0E-6F, "spbrfs upper ferr");
        ASSERT_EQ_FLT(berr[0], 1.0F / 9.0F, 1.0E-6F, "spbrfs upper berr");
    }
}

int main(void) {
    PBRFS_RUN_REAL_TESTS();
    test_spbrfs_refinement_cases();
    print_test_summary("spbrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
