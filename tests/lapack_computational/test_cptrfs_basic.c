#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>

static void test_cptrfs_basic(void) {
    TEST_SUITE("cptrfs_ basic");
    TEST_CASE("1x1 diagonal refinement estimates");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        float d[1] = {4.0F};
        float _Complex e[1] = {0.0F};
        float df[1] = {4.0F};
        float _Complex ef[1] = {0.0F};
        float _Complex b[1] = {8.0F};
        float _Complex x[1] = {2.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cptrfs_(&uplo, &n, &nrhs, d, e, df, ef, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cptrfs info");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 1.0E-7F, "cptrfs forward error");
        ASSERT_EQ_FLT(berr[0], 0.0F, 1.0E-7F, "cptrfs backward error");
    }

    TEST_CASE("2x2 coupled system reports nonzero residual-based estimates");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        float d[2] = {4.0F, 5.0F};
        float _Complex e[1] = {csetf(1.0F, 1.0F)};
        float df[2] = {4.0F, 5.0F};
        float _Complex ef[1] = {csetf(1.0F, 1.0F)};
        float _Complex b[2] = {csetf(5.0F, 1.0F), csetf(10.0F, -3.0F)};
        float _Complex x[2] = {0.0F, 0.0F};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[2] = {0.0F, 0.0F};
        float rwork[2] = {0.0F, 0.0F};
        const float anorm = 5.0F + sqrtf(2.0F);
        const float expected_ferr = (anorm * anorm) / 18.0F;

        cpttrf_(&n, df, ef, &info);
        ASSERT_EQ_INT(0, info, "cpttrf factorization info");

        info = -1;
        cptrfs_(&uplo, &n, &nrhs, d, e, df, ef, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cptrfs coupled info");
        ASSERT_EQ_FLT(berr[0], 1.0F, 1.0E-6F, "cptrfs coupled backward error");
        ASSERT_EQ_FLT(ferr[0], expected_ferr, 1.0E-5F, "cptrfs coupled forward error");
    }
}

int main(void) {
    srand(42);
    test_cptrfs_basic();
    print_test_summary("cptrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
