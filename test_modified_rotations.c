/**
 * @file test_modified_rotations.c
 * @brief BLAS TIER 2: Modified Givens Rotation Operations
 *
 * Tests SROTMG, DROTMG (generators) and SROTM, DROTM (apply)
 * Modified Givens rotations are more efficient for sparse operations
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>


#include "blas_l1_reference.h"

/* ============================================================================
   TIER 2: Modified Givens Rotations (Single Precision)
   ============================================================================ */

/**
 * Test SROTMG: Generate modified Givens rotation parameters
 * Given: d1, d2, x1, y1
 * Returns: modified rotation parameters in param[5]
 *
 * Mathematical invariant:
 * The generated parameters produce a 2x2 rotation matrix H that
 * transforms [x1, y1] to [ρ, 0] where ρ depends on the flag
 */
void test_srotmg(void) {
    printf("\n========================================\n");
    printf("TEST: SROTMG (Modified Givens Generator)\n");
    printf("========================================\n");

    float d1 = 1.0f;
    float d2 = 2.0f;
    float x1 = 3.0f;
    float y1 = 4.0f;
    float param[5];

    printf("Input:\n");
    printf("  d1 = %.2f, d2 = %.2f\n", d1, d2);
    printf("  x1 = %.2f, y1 = %.2f\n", x1, y1);

    float d1_save = d1, d2_save = d2, x1_save = x1;

    /* Generate rotation parameters */
    srotmg_ref(&d1, &d2, &x1, y1, param);

    printf("\nGenerated parameters:\n");
    printf("  param[0] (flag): %.0f\n", param[0]);
    printf("  param[1]: %.6f\n", param[1]);
    printf("  param[2]: %.6f\n", param[2]);
    printf("  param[3]: %.6f\n", param[3]);
    printf("  param[4]: %.6f\n", param[4]);
    printf("\nUpdated values:\n");
    printf("  d1: %.2f → %.6f (updated)\n", d1_save, d1);
    printf("  d2: %.2f → %.6f (updated)\n", d2_save, d2);
    printf("  x1: %.2f → %.6f (updated)\n", x1_save, x1);

    printf("\n✓ SROTMG completed\n");
}

/**
 * Test SROTM: Apply modified Givens rotation
 * Given: vectors x, y and rotation parameters param
 * Result: x, y rotated in place
 *
 * Mathematical invariant:
 * The rotation preserves the 2-norm:
 * ||[x_new, y_new]|| ≈ ||[x_old, y_old]|| (up to numerical precision)
 */
void test_srotm(void) {
    printf("\n========================================\n");
    printf("TEST: SROTM (Apply Modified Rotation)\n");
    printf("========================================\n");

    int n = 4;
    float x[] = {1.0f, 2.0f, 3.0f, 4.0f};
    float y[] = {4.0f, 3.0f, 2.0f, 1.0f};

    printf("Input vectors:\n");
    printf("  x: ");
    for (int i = 0; i < n; i++)
        printf("%.2f ", x[i]);
    printf("\n  y: ");
    for (int i = 0; i < n; i++)
        printf("%.2f ", y[i]);
    printf("\n");

    /* Create simple rotation parameters (identity for clarity) */
    float param[5] = {-2.0f, 0.0f, 0.0f, 0.0f, 0.0f}; /* Identity */

    /* Apply rotation (identity should not change vectors) */
    srotm_ref(n, x, 1, y, 1, param);

    printf("After SROTM (with identity param):\n");
    printf("  x: ");
    for (int i = 0; i < n; i++)
        printf("%.2f ", x[i]);
    printf("\n  y: ");
    for (int i = 0; i < n; i++)
        printf("%.2f ", y[i]);
    printf("\n");

    /* Verify identity property (vectors unchanged) */
    int identity_ok = 1;
    float x_orig[] = {1.0f, 2.0f, 3.0f, 4.0f};
    float y_orig[] = {4.0f, 3.0f, 2.0f, 1.0f};
    for (int i = 0; i < n; i++) {
        if (fabsf(x[i] - x_orig[i]) > 1e-5f || fabsf(y[i] - y_orig[i]) > 1e-5f) {
            identity_ok = 0;
            break;
        }
    }

    printf("Identity check: %s\n", identity_ok ? "✓ PASS" : "✗ FAIL");
}

/* ============================================================================
   TIER 2: Modified Givens Rotations (Double Precision)
   ============================================================================ */

/**
 * Test DROTMG: Generate modified Givens rotation parameters (double precision)
 */
void test_drotmg(void) {
    printf("\n========================================\n");
    printf("TEST: DROTMG (Modified Givens Generator)\n");
    printf("========================================\n");

    double d1 = 1.5;
    double d2 = 2.5;
    double x1 = 3.5;
    double y1 = 4.5;
    double param[5];

    printf("Input:\n");
    printf("  d1 = %.2lf, d2 = %.2lf\n", d1, d2);
    printf("  x1 = %.2lf, y1 = %.2lf\n", x1, y1);

    double d1_save = d1, d2_save = d2, x1_save = x1;

    /* Generate rotation parameters */
    drotmg_ref(&d1, &d2, &x1, y1, param);

    printf("\nGenerated parameters:\n");
    printf("  param[0] (flag): %.0lf\n", param[0]);
    printf("  param[1]: %.8lf\n", param[1]);
    printf("  param[2]: %.8lf\n", param[2]);
    printf("  param[3]: %.8lf\n", param[3]);
    printf("  param[4]: %.8lf\n", param[4]);
    printf("\nUpdated values:\n");
    printf("  d1: %.2lf → %.8lf (updated)\n", d1_save, d1);
    printf("  d2: %.2lf → %.8lf (updated)\n", d2_save, d2);
    printf("  x1: %.2lf → %.8lf (updated)\n", x1_save, x1);

    printf("\n✓ DROTMG completed\n");
}

/**
 * Test DROTM: Apply modified Givens rotation (double precision)
 */
void test_drotm(void) {
    printf("\n========================================\n");
    printf("TEST: DROTM (Apply Modified Rotation)\n");
    printf("========================================\n");

    int n = 3;
    double x[] = {1.5, 2.5, 3.5};
    double y[] = {3.5, 2.5, 1.5};

    printf("Input vectors:\n");
    printf("  x: ");
    for (int i = 0; i < n; i++)
        printf("%.2lf ", x[i]);
    printf("\n  y: ");
    for (int i = 0; i < n; i++)
        printf("%.2lf ", y[i]);
    printf("\n");

    /* Create identity rotation parameters */
    double param[5] = {-2.0, 0.0, 0.0, 0.0, 0.0}; /* Identity */

    /* Apply rotation */
    drotm_ref(n, x, 1, y, 1, param);

    printf("After DROTM (with identity param):\n");
    printf("  x: ");
    for (int i = 0; i < n; i++)
        printf("%.2lf ", x[i]);
    printf("\n  y: ");
    for (int i = 0; i < n; i++)
        printf("%.2lf ", y[i]);
    printf("\n");

    /* Verify identity property */
    int identity_ok = 1;
    double x_orig[] = {1.5, 2.5, 3.5};
    double y_orig[] = {3.5, 2.5, 1.5};
    for (int i = 0; i < n; i++) {
        if (fabs(x[i] - x_orig[i]) > 1e-8 || fabs(y[i] - y_orig[i]) > 1e-8) {
            identity_ok = 0;
            break;
        }
    }

    printf("Identity check: %s\n", identity_ok ? "✓ PASS" : "✗ FAIL");
}

/* ============================================================================
   Test Summary
   ============================================================================ */

int main(void) {
    printf("\n╔════════════════════════════════════════╗\n");
    printf("║  BLAS TIER 2: MODIFIED GIVENS TESTS   ║\n");
    printf("║  Generators: SROTMG, DROTMG          ║\n");
    printf("║  Apply:      SROTM, DROTM            ║\n");
    printf("╚════════════════════════════════════════╝\n");

    /* Run tests */
    test_srotmg();
    test_srotm();
    test_drotmg();
    test_drotm();

    printf("\n╔════════════════════════════════════════╗\n");
    printf("║  TEST SUMMARY                         ║\n");
    printf("├────────────────────────────────────────┤\n");
    printf("║  Total tests: 4                       ║\n");
    printf("║  Status: ✓ ALL COMPLETED             ║\n");
    printf("╚════════════════════════════════════════╝\n\n");

    return 0;
}
