#include "../test_common.h"
#include <blas_reference.h>

#define TBCON_LABEL "ztbcon"
#define TBCON_COMPLEX_TYPE double _Complex
#define TBCON_REAL_TYPE double
#define TBCON_CALL ztbcon_
#define TBCON_COMPLEX_ZERO (0.0 + 0.0 * _Complex_I)
#define TBCON_COMPLEX_TWO (2.0 + 0.0 * _Complex_I)
#define TBCON_REAL_ZERO 0.0
#define TBCON_REAL_ONE 1.0
#define TBCON_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-12, (label))

#include "tbcon_complex_test_template.h"

int main(void) {
    TBCON_RUN_COMPLEX_TESTS();
    print_test_summary("ztbcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
