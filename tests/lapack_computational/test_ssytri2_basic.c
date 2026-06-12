#include "../test_common.h"
#include <blas_reference.h>

static void test_ssytri2_basic(void) {
    TEST_SUITE("ssytri2_ basic");
    TEST_CASE("1x1 factor inverse initializes identity");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        int ipiv[1] = {1};
        float a[1] = {4.0F};
        float work[1] = {0.0F};

        ssytri2_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "ssytri2 info");
        ASSERT_EQ_FLT(a[0], 1.0F, 1.0E-7F, "ssytri2 identity diagonal");
    }
}

int main(void) {
    srand(42);
    test_ssytri2_basic();
    print_test_summary("ssytri2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
