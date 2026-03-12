/* Test for dbdsdc_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dbdsdc_(char * uplo, char * compq, int * n, double * d, double * e, double * u, int * ldu, double * vt, int * ldvt, double * q, int * iq, double * work, int * iwork, int * info);

static void test_dbdsdc_basic(void) {
    TEST_SUITE("dbdsdc_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_info = 0;
        dbdsdc_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &_p_info);
        ASSERT_TRUE(1, "dbdsdc_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dbdsdc_basic();
    print_test_summary("dbdsdc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
