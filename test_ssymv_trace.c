#include <stdio.h>
#include <string.h>

void ssymv_fixed(char uplo, int n, float alpha, const float *A, int lda,
                 const float *x, int incx, float beta, float *y, int incy) {
    
    printf("DEBUG ssymv_fixed: uplo='%c', n=%d, alpha=%.1f, beta=%.1f, lda=%d, incx=%d, incy=%d\n",
           uplo, n, alpha, beta, lda, incx, incy);
    
    if (n <= 0) return;
    if (alpha == 0.0F && beta == 1.0F) return;
    
    /* Scale y by beta */
    if (beta == 0.0F) {
        for (int i = 0; i < n; i++) {
            y[i * incy] = 0.0F;
        }
    } else if (beta != 1.0F) {
        for (int i = 0; i < n; i++) {
            y[i * incy] *= beta;
        }
    }
    
    if (alpha == 0.0F) return;
    
    int is_lower = (uplo == 'L' || uplo == 'l');
    
    printf("is_lower=%d\n", is_lower);
    printf("x = [%.1f, %.1f]\n", x[0], x[1*incx]);
    printf("A matrix:\n");
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            if (is_lower && j <= i) printf("A[%d,%d]=%d, ", i, j, (int)A[i + j * lda]);
            else if (!is_lower && j >= i) printf("A[%d,%d]=%d, ", i, j, (int)A[i + j * lda]);
        }
        printf("\n");
    }
    
    if (is_lower) {
        for (int i = 0; i < n; i++) {
            float yi = 0.0F;
            
            printf("  i=%d: ", i);
            /* Diagonal and lower part: A[i,j] where j <= i */
            for (int j = 0; j <= i; j++) {
                printf("+ A[%d,%d]*x[%d]=%.0f*%.1f ", i, j, j, A[i + j * lda], x[j * incx]);
                yi += A[i + j * lda] * x[j * incx];
            }
            
            /* Upper part via symmetry: A[i,j] = A[j,i] where j > i */
            for (int j = i + 1; j < n; j++) {
                printf("+ A[%d,%d]*x[%d]=%.0f*%.1f ", j, i, j, A[j + i * lda], x[j * incx]);
                yi += A[j + i * lda] * x[j * incx];
            }
            
            printf("=> yi=%.1f\n", yi);
            y[i * incy] += alpha * yi;
        }
    }
}

int main() {
    printf("Testing SSYMV with detailed debug\n\n");
    
    // For n=2, lda=2: need 2*2=4 elements (column-major storage)
    // Column 0: A[0,0], A[1,0]  =>  A[0], A[1]
    // Column 1: ?,    A[1,1]    =>  A[2], A[3]  (but only A[3] is used for lower triangle)
    float A[4] = {2, 1, 0, 3};  // A[0,0]=2, A[1,0]=1, A[1,1]=3
    float x[2] = {1, 2};
    float y[2] = {0, 0};
    
    printf("Input: A={2,1,0,3}, x={1,2}, y={0,0}\n");
    printf("Matrix A (lower triangle, column-major with lda=2):\n  A[0,0]=2\n  A[1,0]=1, A[1,1]=3\n\n");
    
    ssymv_fixed('L', 2, 1.0F, A, 2, x, 1, 0.0F, y, 1);
    
    printf("\nFinal: y = {%.1f, %.1f}\n", y[0], y[1]);
    printf("Expected: y = {4.0, 7.0}\n");
    
    return 0;
}

