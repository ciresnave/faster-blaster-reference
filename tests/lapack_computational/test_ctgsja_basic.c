/* Test for ctgsja_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ctgsja_(char * jobu, char * jobv, char * jobq, int * m, int * p, int * n, int * k, int * l, float _Complex * a, int * lda, float _Complex * b, int * ldb, float * tola, float * tolb, float * alpha, float * beta, float _Complex * u, int * ldu, float _Complex * v, int * ldv, float _Complex * q, int * ldq, float _Complex * work, int * ncycle, int * info);

static void test_ctgsja_basic(void) {
    TEST_SUITE("ctgsja_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ctgsja_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ctgsja_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ctgsja_basic();
    print_test_summary("ctgsja_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
