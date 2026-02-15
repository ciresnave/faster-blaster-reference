#include <stdio.h>
#include <math.h>

// Forward declare
extern void ssymv_ref(char uplo, int n, float alpha, const float *A, int lda,
                      const float *x, int incx, float beta, float *y, int incy);

int main() {
    printf("Testing SSYMV debug\n");
    
    // Simple 2x2 symmetric lower triangle
    // A = [[2, 1], [1, 3]]
    // Stored in column-major as: [2, 1, 3] (with lda=2)
    // Memory layout: a[0]=A[0,0], a[1]=A[1,0], a[2]=A[0,1]
    // But it's lower triangle, so a[0]=A[0,0]=2, a[1]=A[1,0]=1, a[2]=A[1,1]=3
    
    float A[3] = {2, 1, 3};
    float x[2] = {1, 2};
    float y[2] = {0, 0};
    
    printf("A = {%.1f, %.1f, %.1f}\n", A[0], A[1], A[2]);
    printf("x = {%.1f, %.1f}\n", x[0], x[1]);
    printf("y before = {%.1f, %.1f}\n\n", y[0], y[1]);
    
    // Call SSYMV
    // y = A*x where A is symmetric lower triangle
    // A = [[2, 1], [1, 3]], x = [1, 2]
    // Expected: y = [2*1 + 1*2, 1*1 + 3*2] = [4, 7]
    ssymv_ref('L', 2, 1.0f, A, 2, x, 1, 0.0f, y, 1);
    
    printf("y after = {%.1f, %.1f}\n", y[0], y[1]);
    printf("Expected: {4.0, 7.0}\n");
    
    if (fabs(y[0] - 4.0f) < 1e-5 && fabs(y[1] - 7.0f) < 1e-5) {
        printf("✓ TEST PASSED\n");
        return 0;
    } else {
        printf("✗ TEST FAILED\n");
        return 1;
    }
}
