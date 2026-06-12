#include "../../include/scalapack_reference.h"

#define SCALAPACK_TRRFS_LABEL "pdtrrfs"
#define SCALAPACK_TRRFS_TYPE double
#define SCALAPACK_TRRFS_WORK_TYPE double
#define SCALAPACK_TRRFS_AUX_TYPE int
#define SCALAPACK_TRRFS_ERR_TYPE double
#define SCALAPACK_TRRFS_VALUE(real, imag) ((double)(real))
#define SCALAPACK_TRRFS_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define SCALAPACK_TRRFS_ASSERT_ERR(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define SCALAPACK_TRRFS_CALL(...) pdtrrfs_(__VA_ARGS__)

#include "scalapack_trrfs_test_template.h"
