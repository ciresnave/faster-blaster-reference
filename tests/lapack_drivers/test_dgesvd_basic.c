
#include "../test_common.h"
#include <blas_reference.h>

#define GESVD_LABEL "dgesvd"
#define GESVD_REAL_TYPE double
#define GESVD_CALL dgesvd_

#include "gesvd_real_test_template.h"

int main(void) {
    GESVD_RUN_REAL_TESTS();
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
