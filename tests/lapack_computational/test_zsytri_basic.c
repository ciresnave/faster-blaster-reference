#include "../test_common.h"
#include <blas_reference.h>

static void test_zsytri_basic(void) {
    TEST_SUITE("zsytri_ basic");

    TEST_CASE("2x2 symmetric factorization is inverted exactly");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int lwork = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        double _Complex a[4] = {4.0, 1.0, 1.0, 3.0};
        double _Complex fact_work[2] = {0.0, 0.0};
        double _Complex inv_work[2] = {0.0, 0.0};

        zsytrf_(&uplo, &n, a, &lda, ipiv, fact_work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zsytrf factorization for zsytri_");

        info = -1;
        zsytri_(&uplo, &n, a, &lda, ipiv, inv_work, &info);

        ASSERT_EQ_INT(0, info, "zsytri info");
        ASSERT_EQ_DBL((double)__real__ a[0], 3.0 / 11.0, 1.0E-12, "zsytri inverse (0,0)");
        ASSERT_EQ_DBL((double)__real__ a[1], -1.0 / 11.0, 1.0E-12, "zsytri inverse (1,0)");
        ASSERT_EQ_DBL((double)__real__ a[2], -1.0 / 11.0, 1.0E-12, "zsytri inverse (0,1)");
        ASSERT_EQ_DBL((double)__real__ a[3], 4.0 / 11.0, 1.0E-12, "zsytri inverse (1,1)");
    }
}

int main(void) {
    srand(42);
    test_zsytri_basic();
    print_test_summary("zsytri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
