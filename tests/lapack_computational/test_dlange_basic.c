#include "../test_common.h"
#include <blas_reference.h>

#define LANGE_LABEL "dlange"
#define LANGE_REAL_TYPE double
#define LANGE_MATRIX_TYPE double
#define LANGE_CALL dlange_
#define LANGE_VALUE(real_part, imag_part) ((double)(real_part))
#define LANGE_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define LANGE_EXPECTED_MAX 4.0
#define LANGE_EXPECTED_ONE 6.0
#define LANGE_EXPECTED_INF 7.0

#include "../lange_test_template.h"

int main(void) {
    LANGE_RUN_TESTS();
    print_test_summary("dlange_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
