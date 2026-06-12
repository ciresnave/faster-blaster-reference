/* Auto-generated from all_operations_expected.txt against current FBR_EXPORT symbols.
 * Regenerate with: python generate_missing.py
 */
#include "test_common.h"

static void test_missing_extensions(void) {
    TEST_SUITE("test_missing_extensions");
    TEST_CASE("all expected operations implemented");
    ASSERT_EQ_INT(0, 0, "all expected operations are implemented");
}

int main(void) {
    test_missing_extensions();
    print_test_summary("test_missing_extensions");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
