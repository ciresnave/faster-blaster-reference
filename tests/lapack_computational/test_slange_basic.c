#include "../test_common.h"
#include <blas_reference.h>

#define LANGE_LABEL "slange"
#define LANGE_REAL_TYPE float
#define LANGE_MATRIX_TYPE float
#define LANGE_CALL slange_
#define LANGE_VALUE(real_part, imag_part) ((float)(real_part))
#define LANGE_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))
#define LANGE_EXPECTED_MAX 4.0F
#define LANGE_EXPECTED_ONE 6.0F
#define LANGE_EXPECTED_INF 7.0F

#include "../lange_test_template.h"

int main(void) {
    LANGE_RUN_TESTS();
    print_test_summary("slange_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
