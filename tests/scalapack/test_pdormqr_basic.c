#include "../../include/scalapack_reference.h"
#include "../test_common.h"

static void assert_pdormqr_query_work(double actual, const char *label) {
    ASSERT_TRUE(actual >= 1.0, label);
}

#define SCALAPACK_MQR_LABEL "pdormqr"
#define SCALAPACK_MQR_TYPE double
#define SCALAPACK_MQR_VALUE(real, imag) ((double)(real))
#define SCALAPACK_MQR_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-12, (label))
#define SCALAPACK_MQR_ASSERT_QUERY_WORK(actual, label) assert_pdormqr_query_work((actual), (label))
#define SCALAPACK_MQR_CALL(...) pdormqr_(__VA_ARGS__)
#define SCALAPACK_MQR_TRANS_APPLY 'T'

#include "scalapack_mqr_test_template.h"
