/* Focused tests for dlasdt_ */
#include "../test_common.h"

#include <stdlib.h>

extern void dlasdt_(int *n, int *lvl, int *lnode, int *inode, int *ndiml, int *ndimr, int *msub);

static void test_dlasdt_basic(void) {
    TEST_SUITE("dlasdt_ basic");

    TEST_CASE("Returns a single node for trivial input");
    {
        int n = 0;
        int lvl = -1;
        int lnode = -1;
        int inode[1] = {0};
        int ndiml[1] = {-1};
        int ndimr[1] = {-1};
        int msub = 0;

        dlasdt_(&n, &lvl, &lnode, inode, ndiml, ndimr, &msub);

        ASSERT_EQ_INT(lvl, 0, "dlasdt trivial lvl");
        ASSERT_EQ_INT(lnode, 1, "dlasdt trivial lnode");
    }

    TEST_CASE("Builds a balanced tree shape for active input");
    {
        int n = 6;
        int lvl = -1;
        int lnode = -1;
        int inode[6] = {0};
        int ndiml[6] = {0};
        int ndimr[6] = {0};
        int msub = 0;

        dlasdt_(&n, &lvl, &lnode, inode, ndiml, ndimr, &msub);

        ASSERT_EQ_INT(lvl, 2, "dlasdt active lvl");
        ASSERT_EQ_INT(lnode, 11, "dlasdt active lnode");
        ASSERT_EQ_INT(ndiml[3], 1, "dlasdt ndiml[3]");
        ASSERT_EQ_INT(ndimr[3], 2, "dlasdt ndimr[3]");
    }
}

int main(void) {
    srand(42);
    test_dlasdt_basic();
    print_test_summary("dlasdt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
