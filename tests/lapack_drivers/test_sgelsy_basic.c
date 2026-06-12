#include "../test_common.h"
#include <blas_reference.h>

#define GELSY_LABEL "sgelsy"
#define GELSY_TYPE float
#define GELSY_REAL_TYPE float
#define GELSY_CALL sgelsy_
#define GELSY_VALUE(real_part, imag_part) ((float)(real_part))
#define GELSY_QUERY_VALUE(buffer) ((buffer)[0])
#define GELSY_ASSERT_VALUE_EQ(actual, expected, tolerance)                                                             \
    ASSERT_EQ_FLT((actual), (expected), (tolerance), GELSY_LABEL " value mismatch")

#include "gelsy_real_test_template.h"

int main(void) {
    GELSY_RUN_REAL_TESTS();
    print_test_summary("sgelsy");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
