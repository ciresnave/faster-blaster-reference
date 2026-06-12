#include "../test_common.h"
#include <blas_reference.h>

#define TRCON_LABEL "ztrcon"
#define TRCON_MATRIX_TYPE double _Complex
#define TRCON_REAL_TYPE double
#define TRCON_CALL ztrcon_
#define TRCON_COMPLEX_ZERO (0.0 + 0.0 * _Complex_I)
#define TRCON_COMPLEX_TWO (2.0 + 0.0 * _Complex_I)
#define TRCON_REAL_ZERO 0.0
#define TRCON_REAL_ONE 1.0
#define TRCON_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-12, (label))

#include "trcon_complex_test_template.h"

int main(void) {
    TRCON_RUN_COMPLEX_TESTS();
    print_test_summary("ztrcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
