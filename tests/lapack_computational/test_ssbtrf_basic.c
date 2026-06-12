#include "../test_common.h"
#include <blas_reference.h>

static void test_ssbtrf_basic(void) {
    TEST_SUITE("ssbtrf_ basic");
    TEST_CASE("1x1 symmetric band Cholesky factorization");
    {
        char uplo = 'U';
        int n = 1;
        int kd = 0;
        int ldab = 1;
        int info = -1;
        float ab[1] = {4.0F};

        ssbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(0, info, "ssbtrf info");
        ASSERT_EQ_FLT(ab[0], 2.0F, 1.0E-7F, "ssbtrf diagonal factor");
    }
}

int main(void) {
    srand(42);
    test_ssbtrf_basic();
    print_test_summary("ssbtrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
