#include "../test_common.h"
#include <blas_reference.h>

static void test_ssytrf_rook_basic(void) {
    TEST_SUITE("ssytrf_rook_ basic");
    TEST_CASE("1x1 symmetric rook factorization");
    {
        char uplo = 'U';
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        int ipiv[1] = {-1};
        float a[1] = {4.0F};
        float work[1] = {0.0F};

        ssytrf_rook_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "ssytrf_rook info");
        ASSERT_EQ_INT(0, ipiv[0], "ssytrf_rook pivot index");
        ASSERT_EQ_FLT(a[0], 4.0F, 1.0E-7F, "ssytrf_rook diagonal preserved");
    }
}

int main(void) {
    srand(42);
    test_ssytrf_rook_basic();
    print_test_summary("ssytrf_rook_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
