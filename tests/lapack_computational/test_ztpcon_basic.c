#include "../test_common.h"
#include <blas_reference.h>

#define TPCON_LABEL "ztpcon"
#define TPCON_MATRIX_TYPE double _Complex
#define TPCON_REAL_TYPE double
#define TPCON_CALL ztpcon_
#define TPCON_COMPLEX_ZERO 0.0
#define TPCON_COMPLEX_FOUR 4.0
#define TPCON_REAL_ZERO 0.0
#define TPCON_REAL_ONE 1.0
#define TPCON_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-12, (label))

#include "tpcon_complex_test_template.h"

int main(void) {
    TPCON_RUN_COMPLEX_TESTS();
    print_test_summary("ztpcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
