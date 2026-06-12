#include "../test_common.h"
#include <blas_reference.h>

#define GERFS_LABEL "zgerfs"
#define GERFS_REAL_TYPE double
#define GERFS_COMPLEX_TYPE double _Complex
#define GERFS_CALL zgerfs_
#define GERFS_VALUE(real_part, imag_part) ((double)(real_part) + ((double)(imag_part) * _Complex_I))
#define GERFS_ASSERT_REAL_EQ(actual, expected, tol)                                                                    \
    ASSERT_EQ_DBL((actual), (expected), (tol), GERFS_LABEL " value mismatch")

#include "gerfs_complex_test_template.h"

static void test_zgerfs_refines_inexact_solution(void) {
    TEST_CASE("zgerfs: 2x2 inexact solution is refined using LU factors");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        GERFS_COMPLEX_TYPE a[4] = {
            GERFS_VALUE(2.0, 0.0), GERFS_VALUE(0.0, 0.0),
            GERFS_VALUE(0.0, 0.0), GERFS_VALUE(4.0, 0.0)
        };
        int lda = 2;
        GERFS_COMPLEX_TYPE af[4] = {
            GERFS_VALUE(2.0, 0.0), GERFS_VALUE(0.0, 0.0),
            GERFS_VALUE(0.0, 0.0), GERFS_VALUE(4.0, 0.0)
        };
        int ldaf = 2;
        int ipiv[2] = {1, 2};
        GERFS_COMPLEX_TYPE b[2] = {GERFS_VALUE(2.0, 0.0), GERFS_VALUE(4.0, 0.0)};
        int ldb = 2;
        GERFS_COMPLEX_TYPE x[2] = {GERFS_VALUE(0.75, 0.0), GERFS_VALUE(1.0, 0.0)};
        int ldx = 2;
        GERFS_REAL_TYPE ferr[1] = {(GERFS_REAL_TYPE)-1.0};
        GERFS_REAL_TYPE berr[1] = {(GERFS_REAL_TYPE)-1.0};
        GERFS_COMPLEX_TYPE work[2] = {GERFS_VALUE(0.0, 0.0), GERFS_VALUE(0.0, 0.0)};
        GERFS_REAL_TYPE rwork[2] = {(GERFS_REAL_TYPE)0, (GERFS_REAL_TYPE)0};
        int info = -1;

        GERFS_CALL(&trans, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zgerfs_ refinement succeeds");
        ASSERT_EQ_DBL(__real__ x[0], 1.0, 1.0E-12, "zgerfs_ corrects x[0].real");
        ASSERT_EQ_DBL(__imag__ x[0], 0.0, 1.0E-12, "zgerfs_ corrects x[0].imag");
        ASSERT_EQ_DBL(__real__ x[1], 1.0, 1.0E-12, "zgerfs_ preserves x[1].real");
        ASSERT_EQ_DBL(__imag__ x[1], 0.0, 1.0E-12, "zgerfs_ preserves x[1].imag");
        GERFS_ASSERT_REAL_EQ(berr[0], (GERFS_REAL_TYPE)(1.0 / 7.0), (GERFS_REAL_TYPE)1.0E-12);
        GERFS_ASSERT_REAL_EQ(ferr[0], (GERFS_REAL_TYPE)0.25, (GERFS_REAL_TYPE)1.0E-12);
    }
}

int main(void) {
    srand(42);
    GERFS_RUN_COMPLEX_TESTS();
    test_zgerfs_refines_inexact_solution();
    print_test_summary("zgerfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
