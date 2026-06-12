#include "../test_common.h"
#include <blas_reference.h>

static void test_ssytrf_aa_basic(void) {
    TEST_SUITE("ssytrf_aa_ basic");
    TEST_CASE("1x1 symmetric Aasen factorization");
    {
        char uplo = 'U';
        int n = 1;
        int lda = 1;
        int lwork = 2;
        int info = -1;
        int ipiv[1] = {-1};
        float a[1] = {4.0F};
        float work[2] = {0.0F, 0.0F};

        ssytrf_aa_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "ssytrf_aa info");
        ASSERT_EQ_INT(0, ipiv[0], "ssytrf_aa pivot index");
        ASSERT_EQ_FLT(a[0], 4.0F, 1.0E-7F, "ssytrf_aa diagonal preserved");
    }
}

int main(void) {
    srand(42);
    test_ssytrf_aa_basic();
    print_test_summary("ssytrf_aa_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
