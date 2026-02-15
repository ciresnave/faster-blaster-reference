/**
 * @file test_drot.c
 * @brief Comprehensive tests for DROT (Double precision Givens rotation)
 * 
 * Tests both calling conventions and equivalence:
 * 1. CBLAS convention: cblas_drot(n, x, incx, y, incy, c, s)
 * 2. Fortran convention: drot_(&n, x, &incx, y, &incy, &c, &s)
 * 3. Equivalence: Both conventions must produce identical results
 */

#include <stdio.h>
#include <string.h>
#include <math.h>
#include "../include/blas_reference.h"

/** Tolerance for floating-point comparisons */
#define DBL_TOLERANCE 1e-14

/** Test context */
typedef struct {
    int passed;
    int failed;
    int test_num;
} TestContext;

/**
 * Compare two double arrays with relative tolerance
 */
int arrays_equal(int n, const double *a, const double *b, double tol) {
    for (int i = 0; i < n; i++) {
        double diff = fabs(a[i] - b[i]);
        double max_val = fmax(fabs(a[i]), fabs(b[i]));
        double rel_tol = (max_val > 0) ? tol * max_val : tol;
        
        if (diff > rel_tol) {
            printf("  MISMATCH at index %d: %g vs %g (diff=%g, tol=%g)\n", 
                   i, a[i], b[i], diff, rel_tol);
            return 0;
        }
    }
    return 1;
}

/**
 * Test 1: Basic rotation (contiguous stride)
 * Tests: x_i := c * x_i + s * y_i, y_i := c * y_i - s * x_i
 */
void test_basic_rotation(TestContext *ctx) {
    printf("\n[Test %d] Basic rotation (contiguous stride)\n", ++ctx->test_num);
    
    double x1[] = {1.0, 2.0, 3.0, 4.0};
    double y1[] = {5.0, 6.0, 7.0, 8.0};
    double x2[] = {1.0, 2.0, 3.0, 4.0};
    double y2[] = {5.0, 6.0, 7.0, 8.0};
    
    double c = 0.6;
    double s = 0.8;
    
    // CBLAS convention
    cblas_drot(4, x1, 1, y1, 1, c, s);
    
    // Fortran convention
    int n = 4;
    int incx = 1;
    int incy = 1;
    drot_(&n, x2, &incx, y2, &incy, &c, &s);
    
    printf("  CBLAS  x: "); for (int i = 0; i < 4; i++) printf("%g ", x1[i]); printf("\n");
    printf("  Fortran  x: "); for (int i = 0; i < 4; i++) printf("%g ", x2[i]); printf("\n");
    printf("  CBLAS  y: "); for (int i = 0; i < 4; i++) printf("%g ", y1[i]); printf("\n");
    printf("  Fortran  y: "); for (int i = 0; i < 4; i++) printf("%g ", y2[i]); printf("\n");
    
    if (arrays_equal(4, x1, x2, DBL_TOLERANCE) && arrays_equal(4, y1, y2, DBL_TOLERANCE)) {
        printf("  PASS: Both conventions produce identical results\n");
        ctx->passed++;
    } else {
        printf("  FAIL: Results differ between conventions\n");
        ctx->failed++;
    }
}

/**
 * Test 2: Non-contiguous stride
 */
void test_non_contiguous_stride(TestContext *ctx) {
    printf("\n[Test %d] Non-contiguous stride\n", ++ctx->test_num);
    
    double x1[] = {1.0, 99.0, 2.0, 98.0, 3.0, 97.0};
    double y1[] = {5.0, 88.0, 6.0, 87.0, 7.0, 86.0};
    double x2[] = {1.0, 99.0, 2.0, 98.0, 3.0, 97.0};
    double y2[] = {5.0, 88.0, 6.0, 87.0, 7.0, 86.0};
    
    double c = 0.5;
    double s = sqrt(0.75);
    
    // CBLAS convention (stride=2)
    cblas_drot(3, x1, 2, y1, 2, c, s);
    
    // Fortran convention
    int n = 3;
    int incx = 2;
    int incy = 2;
    drot_(&n, x2, &incx, y2, &incy, &c, &s);
    
    printf("  CBLAS  x: "); for (int i = 0; i < 6; i++) printf("%g ", x1[i]); printf("\n");
    printf("  Fortran  x: "); for (int i = 0; i < 6; i++) printf("%g ", x2[i]); printf("\n");
    
    if (arrays_equal(6, x1, x2, DBL_TOLERANCE) && arrays_equal(6, y1, y2, DBL_TOLERANCE)) {
        printf("  PASS: Non-contiguous stride handled correctly\n");
        ctx->passed++;
    } else {
        printf("  FAIL: Non-contiguous stride results differ\n");
        ctx->failed++;
    }
}

/**
 * Test 3: Identity rotation (c=1, s=0)
 * Should leave vectors unchanged
 */
void test_identity_rotation(TestContext *ctx) {
    printf("\n[Test %d] Identity rotation (c=1, s=0)\n", ++ctx->test_num);
    
    double x1[] = {1.0, 2.0, 3.0};
    double y1[] = {4.0, 5.0, 6.0};
    double x2[] = {1.0, 2.0, 3.0};
    double y2[] = {4.0, 5.0, 6.0};
    double x_orig[] = {1.0, 2.0, 3.0};
    double y_orig[] = {4.0, 5.0, 6.0};
    
    double c = 1.0;
    double s = 0.0;
    
    cblas_drot(3, x1, 1, y1, 1, c, s);
    int n = 3, incx = 1, incy = 1;
    drot_(&n, x2, &incx, y2, &incy, &c, &s);
    
    if (arrays_equal(3, x1, x_orig, DBL_TOLERANCE) && 
        arrays_equal(3, y1, y_orig, DBL_TOLERANCE) &&
        arrays_equal(3, x2, x_orig, DBL_TOLERANCE) && 
        arrays_equal(3, y2, y_orig, DBL_TOLERANCE)) {
        printf("  PASS: Identity rotation preserves vectors\n");
        ctx->passed++;
    } else {
        printf("  FAIL: Identity rotation not identity\n");
        ctx->failed++;
    }
}

/**
 * Test 4: 90-degree rotation (c=0, s=1)
 * x_new = y, y_new = -x (approximately)
 */
void test_90_degree_rotation(TestContext *ctx) {
    printf("\n[Test %d] 90-degree rotation (c=0, s=1)\n", ++ctx->test_num);
    
    double x1[] = {1.0, 2.0, 3.0};
    double y1[] = {0.0, 0.0, 0.0};
    double x2[] = {1.0, 2.0, 3.0};
    double y2[] = {0.0, 0.0, 0.0};
    
    double c = 0.0;
    double s = 1.0;
    
    cblas_drot(3, x1, 1, y1, 1, c, s);
    int n = 3, incx = 1, incy = 1;
    drot_(&n, x2, &incx, y2, &incy, &c, &s);
    
    // After 90-degree rotation: x_new = y = [0,0,0], y_new = -x = [-1,-2,-3]
    double x_expected[] = {0.0, 0.0, 0.0};
    double y_expected[] = {-1.0, -2.0, -3.0};
    
    printf("  CBLAS  x: "); for (int i = 0; i < 3; i++) printf("%g ", x1[i]); printf("\n");
    printf("  CBLAS  y: "); for (int i = 0; i < 3; i++) printf("%g ", y1[i]); printf("\n");
    
    if (arrays_equal(3, x1, x_expected, DBL_TOLERANCE) && 
        arrays_equal(3, y1, y_expected, DBL_TOLERANCE) &&
        arrays_equal(3, x2, x_expected, DBL_TOLERANCE) && 
        arrays_equal(3, y2, y_expected, DBL_TOLERANCE)) {
        printf("  PASS: 90-degree rotation correct\n");
        ctx->passed++;
    } else {
        printf("  FAIL: 90-degree rotation incorrect\n");
        ctx->failed++;
    }
}

/**
 * Test 5: Zero-length vector (n=0)
 * Should do nothing
 */
void test_zero_length(TestContext *ctx) {
    printf("\n[Test %d] Zero-length vector\n", ++ctx->test_num);
    
    double x[] = {1.0, 2.0};
    double y[] = {3.0, 4.0};
    double x_orig[] = {1.0, 2.0};
    double y_orig[] = {3.0, 4.0};
    
    cblas_drot(0, x, 1, y, 1, 0.5, 0.5);
    
    if (arrays_equal(2, x, x_orig, DBL_TOLERANCE) && 
        arrays_equal(2, y, y_orig, DBL_TOLERANCE)) {
        printf("  PASS: Zero-length vector handled correctly\n");
        ctx->passed++;
    } else {
        printf("  FAIL: Zero-length vector modified\n");
        ctx->failed++;
    }
}

/**
 * Test 6: Reference vs wrapper equivalence
 * drot_ref should produce same result as wrappers
 */
void test_reference_equivalence(TestContext *ctx) {
    printf("\n[Test %d] Reference vs wrapper equivalence\n", ++ctx->test_num);
    
    double x_cblas[] = {1.0, 2.0, 3.0};
    double y_cblas[] = {4.0, 5.0, 6.0};
    double x_ref[] = {1.0, 2.0, 3.0};
    double y_ref[] = {4.0, 5.0, 6.0};
    
    double c = 0.6;
    double s = 0.8;
    
    cblas_drot(3, x_cblas, 1, y_cblas, 1, c, s);
    drot_ref(3, x_ref, 1, y_ref, 1, c, s);
    
    if (arrays_equal(3, x_cblas, x_ref, DBL_TOLERANCE) && 
        arrays_equal(3, y_cblas, y_ref, DBL_TOLERANCE)) {
        printf("  PASS: CBLAS wrapper matches reference\n");
        ctx->passed++;
    } else {
        printf("  FAIL: CBLAS wrapper differs from reference\n");
        ctx->failed++;
    }
}

int main(void) {
    TestContext ctx = {0, 0, 0};
    
    printf("===== DROT (Double Precision Givens Rotation) Tests =====\n");
    printf("Testing both CBLAS and Fortran calling conventions\n");
    
    test_basic_rotation(&ctx);
    test_non_contiguous_stride(&ctx);
    test_identity_rotation(&ctx);
    test_90_degree_rotation(&ctx);
    test_zero_length(&ctx);
    test_reference_equivalence(&ctx);
    
    printf("\n===== Test Summary =====\n");
    printf("Passed: %d\n", ctx.passed);
    printf("Failed: %d\n", ctx.failed);
    printf("Total:  %d\n", ctx.passed + ctx.failed);
    
    return ctx.failed > 0 ? 1 : 0;
}
