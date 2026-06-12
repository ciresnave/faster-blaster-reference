#include "../test_common.h"
#include <blas_reference.h>

#define PBRFS_LABEL "cpbrfs"
#define PBRFS_COMPLEX_TYPE float _Complex
#define PBRFS_REAL_TYPE float
#define PBRFS_CALL cpbrfs_
#define PBRFS_COMPLEX_FOUR 4.0F
#define PBRFS_COMPLEX_EIGHT 8.0F
#define PBRFS_COMPLEX_TWO 2.0F
#define PBRFS_COMPLEX_ZERO 0.0F
#define PBRFS_REAL_ZERO 0.0F
#define PBRFS_REAL_NEG_ONE -1.0F
#define PBRFS_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0E-7F, (label))

#include "pbrfs_complex_test_template.h"

static float make_cpbrfs_expected_berr(void) {
    return 1.0F / (sqrtf(26.0F) + 3.0F + sqrtf(2.0F));
}

static void test_cpbrfs_refinement_cases(void) {
    TEST_CASE("cpbrfs: 2x2 lower band refinement corrects the solution");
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
        float _Complex ab[4] = {4.0F, 1.0F - (1.0F * _Complex_I), 3.0F, 0.0F};
        float _Complex afb[4] = {4.0F, 1.0F - (1.0F * _Complex_I), 3.0F, 0.0F};
        float _Complex b[2] = {5.0F + (1.0F * _Complex_I), 4.0F - (1.0F * _Complex_I)};
        float _Complex x[2] = {0.75F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[2] = {0.0F, 0.0F};
        float rwork[2] = {0.0F, 0.0F};

        cpbtrf_(&uplo, &n, &kd, afb, &ldafb, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "cpbrfs lower factorization info");

        cpbrfs_(&uplo, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cpbrfs lower refinement info");
        ASSERT_EQ_FLT(crealf(x[0]), 1.0F, 1.0E-6F, "cpbrfs lower x0 real");
        ASSERT_EQ_FLT(crealf(x[1]), 1.0F, 1.0E-6F, "cpbrfs lower x1 real");
        ASSERT_EQ_FLT(ferr[0], 0.25F, 1.0E-6F, "cpbrfs lower ferr");
        ASSERT_EQ_FLT(berr[0], make_cpbrfs_expected_berr(), 1.0E-6F, "cpbrfs lower berr");
    }

    TEST_CASE("cpbrfs: 2x2 upper band refinement corrects the solution");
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
        float _Complex ab[4] = {0.0F, 4.0F, 1.0F + (1.0F * _Complex_I), 3.0F};
        float _Complex afb[4] = {0.0F, 4.0F, 1.0F + (1.0F * _Complex_I), 3.0F};
        float _Complex b[2] = {5.0F + (1.0F * _Complex_I), 4.0F - (1.0F * _Complex_I)};
        float _Complex x[2] = {0.75F, 1.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[2] = {0.0F, 0.0F};
        float rwork[2] = {0.0F, 0.0F};

        cpbtrf_(&uplo, &n, &kd, afb, &ldafb, &fact_info);
        ASSERT_EQ_INT(0, fact_info, "cpbrfs upper factorization info");

        cpbrfs_(&uplo, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cpbrfs upper refinement info");
        ASSERT_EQ_FLT(crealf(x[0]), 1.0F, 1.0E-6F, "cpbrfs upper x0 real");
        ASSERT_EQ_FLT(crealf(x[1]), 1.0F, 1.0E-6F, "cpbrfs upper x1 real");
        ASSERT_EQ_FLT(ferr[0], 0.25F, 1.0E-6F, "cpbrfs upper ferr");
        ASSERT_EQ_FLT(berr[0], make_cpbrfs_expected_berr(), 1.0E-6F, "cpbrfs upper berr");
    }
}

int main(void) {
    PBRFS_RUN_COMPLEX_TESTS();
    test_cpbrfs_refinement_cases();
    print_test_summary("cpbrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
