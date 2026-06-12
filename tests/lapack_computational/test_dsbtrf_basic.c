#include "../test_common.h"
#include <blas_reference.h>

static void test_dsbtrf_basic(void) {
    TEST_SUITE("dsbtrf_ basic");
    TEST_CASE("1x1 symmetric band Cholesky factorization");
    {
        char uplo = 'U';
        int n = 1;
        int kd = 0;
        int ldab = 1;
        int info = -1;
        double ab[1] = {4.0};

        dsbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(0, info, "dsbtrf info");
        ASSERT_EQ_DBL(ab[0], 2.0, 1.0E-12, "dsbtrf diagonal factor");
    }
}

int main(void) {
    srand(42);
    test_dsbtrf_basic();
    print_test_summary("dsbtrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
