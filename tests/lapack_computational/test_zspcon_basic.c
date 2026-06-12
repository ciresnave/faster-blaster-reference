#include "../test_common.h"
#include <blas_reference.h>

#define SPCON_LABEL "zspcon"
#define SPCON_COMPLEX_TYPE double _Complex
#define SPCON_REAL_TYPE double
#define SPCON_CALL zspcon_
#define SPCON_COMPLEX_ZERO (0.0 + 0.0 * _Complex_I)
#define SPCON_COMPLEX_TWO (2.0 + 0.0 * _Complex_I)
#define SPCON_REAL_ZERO 0.0
#define SPCON_REAL_ONE 1.0
#define SPCON_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-12, (label))

#include "spcon_complex_test_template.h"

static void test_zspcon_coupled_condition_estimate(void) {
    TEST_CASE("zspcon: 2x2 packed symmetric factorization yields the exact condition estimate");
    {
        char uplo = 'L';
        int n = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        double anorm = 6.0;
        double rcond = -1.0;
        double _Complex ap[3] = {5.0, 1.0, 4.0};
        double _Complex work[2] = {0.0, 0.0};
        const double expected_rcond = 19.0 / 36.0;

        zsptrf_(&uplo, &n, ap, ipiv, &info);
        ASSERT_EQ_INT(0, info, "zsptrf 2x2 factorization for zspcon_");

        info = -1;
        zspcon_(&uplo, &n, ap, ipiv, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "zspcon_ 2x2 estimate succeeds");
        ASSERT_EQ_DBL(rcond, expected_rcond, 1.0E-12, "zspcon_ exact 2x2 estimate");
    }
}

int main(void) {
    srand(42);
    SPCON_RUN_COMPLEX_TESTS();
    test_zspcon_coupled_condition_estimate();
    print_test_summary("zspcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
