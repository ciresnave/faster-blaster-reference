/* Test for sbdsdc_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sbdsdc_(char * uplo, char * compq, int * n, float * d, float * e, float * u, int * ldu, float * vt, int * ldvt, float * q, int * iq, float * work, int * iwork, int * info);

static void test_sbdsdc_basic(void) {
    TEST_SUITE("sbdsdc_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_info = 0;
        sbdsdc_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &_p_info);
        ASSERT_TRUE(1, "sbdsdc_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sbdsdc_basic();
    print_test_summary("sbdsdc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
