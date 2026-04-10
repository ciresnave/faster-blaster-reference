/* Focused tests for slasdt_ */
#include "../test_common.h"

#include <stdlib.h>

extern void slasdt_(int *n, int *lvl, int *lnode, int *inode, int *ndiml, int *ndimr, int *msub);

static void test_slasdt_basic(void) {
    TEST_SUITE("slasdt_ basic");

    TEST_CASE("Returns a single node for trivial input");
    {
        int n = 1;
        int lvl = -1;
        int lnode = -1;
        int inode[1] = {0};
        int ndiml[1] = {-1};
        int ndimr[1] = {-1};
        int msub = 0;

        slasdt_(&n, &lvl, &lnode, inode, ndiml, ndimr, &msub);

        ASSERT_EQ_INT(lvl, 0, "slasdt trivial lvl");
        ASSERT_EQ_INT(lnode, 1, "slasdt trivial lnode");
    }

    TEST_CASE("Builds a balanced tree shape for active input");
    {
        int n = 8;
        int lvl = -1;
        int lnode = -1;
        int inode[8] = {0};
        int ndiml[8] = {0};
        int ndimr[8] = {0};
        int msub = 0;

        slasdt_(&n, &lvl, &lnode, inode, ndiml, ndimr, &msub);

        ASSERT_EQ_INT(lvl, 3, "slasdt active lvl");
        ASSERT_EQ_INT(lnode, 15, "slasdt active lnode");
        ASSERT_EQ_INT(ndiml[4], 2, "slasdt ndiml[4]");
        ASSERT_EQ_INT(ndimr[4], 3, "slasdt ndimr[4]");
    }
}

int main(void) {
    srand(42);
    test_slasdt_basic();
    print_test_summary("slasdt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
