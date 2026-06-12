#include "../test_common.h"
#include <blas_reference.h>

#define SPCON_LABEL "cspcon"
#define SPCON_COMPLEX_TYPE float _Complex
#define SPCON_REAL_TYPE float
#define SPCON_CALL cspcon_
#define SPCON_COMPLEX_ZERO (0.0F + 0.0F * _Complex_I)
#define SPCON_COMPLEX_TWO (2.0F + 0.0F * _Complex_I)
#define SPCON_REAL_ZERO 0.0F
#define SPCON_REAL_ONE 1.0F
#define SPCON_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0E-5F, (label))

#include "spcon_complex_test_template.h"

static void test_cspcon_coupled_condition_estimate(void) {
    TEST_CASE("cspcon: 2x2 packed symmetric factorization yields the exact condition estimate");
    {
        char uplo = 'L';
        int n = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        float anorm = 6.0F;
        float rcond = -1.0F;
        float _Complex ap[3] = {5.0F, 1.0F, 4.0F};
        float _Complex work[2] = {0.0F, 0.0F};
        const float expected_rcond = 19.0F / 36.0F;

        csptrf_(&uplo, &n, ap, ipiv, &info);
        ASSERT_EQ_INT(0, info, "csptrf 2x2 factorization for cspcon_");

        info = -1;
        cspcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "cspcon_ 2x2 estimate succeeds");
        ASSERT_EQ_FLT(rcond, expected_rcond, 1.0E-6F, "cspcon_ exact 2x2 estimate");
    }
}

int main(void) {
    srand(42);
    SPCON_RUN_COMPLEX_TESTS();
    test_cspcon_coupled_condition_estimate();
    print_test_summary("cspcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
