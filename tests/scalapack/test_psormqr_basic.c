#include "../../include/scalapack_reference.h"
#include "../test_common.h"

static void assert_psormqr_query_work(float actual, const char *label) {
    ASSERT_TRUE(actual >= 1.0F, label);
}

#define SCALAPACK_MQR_LABEL "psormqr"
#define SCALAPACK_MQR_TYPE float
#define SCALAPACK_MQR_VALUE(real, imag) ((float)(real))
#define SCALAPACK_MQR_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0E-6F, (label))
#define SCALAPACK_MQR_ASSERT_QUERY_WORK(actual, label) assert_psormqr_query_work((actual), (label))
#define SCALAPACK_MQR_CALL(...) psormqr_(__VA_ARGS__)
#define SCALAPACK_MQR_TRANS_APPLY 'T'

#include "scalapack_mqr_test_template.h"
