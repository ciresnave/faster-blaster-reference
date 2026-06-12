#include "../test_common.h"
#include <blas_reference.h>

static void test_csytrf_rook_basic(void) {
    TEST_SUITE("csytrf_rook_ basic");
    TEST_CASE("1x1 complex symmetric rook factorization");
    {
        char uplo = 'U';
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        int ipiv[1] = {-1};
        float _Complex a[1] = {4.0F};
        float _Complex work[1] = {0.0F};

        csytrf_rook_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "csytrf_rook info");
        ASSERT_EQ_INT(0, ipiv[0], "csytrf_rook pivot index");
        ASSERT_EQ_FLT((float)__real__ a[0], 4.0F, 1.0E-7F, "csytrf_rook diagonal preserved");
    }
}

int main(void) {
    srand(42);
    test_csytrf_rook_basic();
    print_test_summary("csytrf_rook_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
