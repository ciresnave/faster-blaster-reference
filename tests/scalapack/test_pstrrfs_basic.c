#include "../../include/scalapack_reference.h"

#define SCALAPACK_TRRFS_LABEL "pstrrfs"
#define SCALAPACK_TRRFS_TYPE float
#define SCALAPACK_TRRFS_WORK_TYPE float
#define SCALAPACK_TRRFS_AUX_TYPE int
#define SCALAPACK_TRRFS_ERR_TYPE float
#define SCALAPACK_TRRFS_VALUE(real, imag) ((float)(real))
#define SCALAPACK_TRRFS_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))
#define SCALAPACK_TRRFS_ASSERT_ERR(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-6, (label))
#define SCALAPACK_TRRFS_CALL(...) pstrrfs_(__VA_ARGS__)

#include "scalapack_trrfs_test_template.h"
