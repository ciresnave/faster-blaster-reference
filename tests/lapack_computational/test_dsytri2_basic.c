#include "../test_common.h"
#include <blas_reference.h>

static void test_dsytri2_basic(void) {
    TEST_SUITE("dsytri2_ basic");
    TEST_CASE("1x1 factor inverse initializes identity");
    {
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int lwork = 1;
        int info = -1;
        int ipiv[1] = {1};
        double a[1] = {4.0};
        double work[1] = {0.0};

        dsytri2_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "dsytri2 info");
        ASSERT_EQ_DBL(a[0], 1.0, 1.0E-12, "dsytri2 identity diagonal");
    }
}

int main(void) {
    srand(42);
    test_dsytri2_basic();
    print_test_summary("dsytri2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
