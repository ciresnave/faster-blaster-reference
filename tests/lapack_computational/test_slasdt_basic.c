/* Test for slasdt_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasdt_(int *n, int *lvl, int *lnode, int *inode, int *ndiml, int *ndimr, int *msub);

static void test_slasdt_basic(void) {
    TEST_SUITE("slasdt_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    int _p_n = 0;
    int _p_lvl = 0;
    int _p_lnode = 0;
    int _p_inode = 0;
    int _p_ndiml = 0;
    int _p_ndimr = 0;
    int _p_msub = 0;
        slasdt_(
        &_p_n,
        &_p_lvl,
        &_p_lnode,
        &_p_inode,
        &_p_ndiml,
        &_p_ndimr,
        &_p_msub
    );
        ASSERT_TRUE(1, "slasdt_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slasdt_basic();
    print_test_summary("slasdt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
