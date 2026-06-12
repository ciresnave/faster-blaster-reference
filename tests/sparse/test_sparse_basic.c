#include "../test_common.h"

extern void sparse_(void);

static void test_sparse_sentinel_is_callable(void) {
    TEST_SUITE("sparse basic");
    TEST_CASE("sparse_: sentinel export is callable");

    sparse_();
    sparse_();

    ASSERT_TRUE(1, "sparse sentinel callable");
}

int main(void) {
    reset_test_stats();
    test_sparse_sentinel_is_callable();
    print_test_summary("sparse");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}