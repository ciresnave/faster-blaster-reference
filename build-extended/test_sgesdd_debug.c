#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

/* Forward declarations */
int sgesdd_ref(char jobz, int m, int n, float *a, int lda, float *s, float *u,
               int ldu, float *vt, int ldvt, float *work, int lwork, int *iwork, int *info);

static void print_mat(const char *name, float *m, int rows, int cols, int ld) {
    printf("%s:\n", name);
    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++)
            printf("  %8.4f", m[i*ld + j]);
        printf("\n");
    }
}

int main(void) {
    /* 3x3 test matrix */
    int m = 3, n = 3;
    float a_orig[] = { 3,  1,  4,
                       1,  5,  9,
                       2,  6,  5 };
    float a[9], s[3], u[9], vt[9];
    float work[100];
    int iwork[24];
    int info;
    
    /* Test with jobz='A' */
    memcpy(a, a_orig, sizeof(a));
    sgesdd_ref('A', m, n, a, n, s, u, m, vt, n, work, 100, iwork, &info);
    printf("sgesdd_ref (jobz=A): info=%d\n", info);
    printf("Singular values: %f %f %f\n", s[0], s[1], s[2]);
    print_mat("U", u, m, m, m);
    print_mat("VT", vt, n, n, n);
    
    /* Verify: U*diag(s)*VT should equal A_orig */
    printf("\nReconstruction A = U*S*VT (row-major):\n");
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++) {
            float sum = 0.0f;
            for (int k = 0; k < 3; k++) sum += u[i*m+k] * s[k] * vt[k*n+j];
            printf("  %8.4f", sum);
        }
        printf("  (orig: %4.0f %4.0f %4.0f)\n", a_orig[i*n], a_orig[i*n+1], a_orig[i*n+2]);
    }
    
    /* Check U orthogonality */
    float utu[9];
    printf("\nU^T * U (should be I):\n");
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            float sum = 0.0f;
            for (int k = 0; k < 3; k++) sum += u[k*3+i] * u[k*3+j];
            printf("  %7.4f", sum);
        }
        printf("\n");
    }
    
    return 0;
}
