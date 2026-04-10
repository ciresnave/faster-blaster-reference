/* slaed3 - Update eigenvectors */
#include <blas_reference.h>

#include <math.h>
#include <stdlib.h>

static void fb_slaed3_swap_columns(float *matrix, int rows, int left, int right) {
    for (int row = 0; row < rows; ++row) {
        float tmp = matrix[row + (left * rows)];
        matrix[row + (left * rows)] = matrix[row + (right * rows)];
        matrix[row + (right * rows)] = tmp;
    }
}

static int fb_slaed3_has_local_permutation(const int *indx, int k) {
    for (int i = 0; i < k; ++i) {
        if (indx[i] < 1 || indx[i] > k) {
            return 0;
        }
        for (int j = i + 1; j < k; ++j) {
            if (indx[i] == indx[j]) {
                return 0;
            }
        }
    }
    return 1;
}

static void fb_slaed3_jacobi(int n, float *matrix, float *eigenvalues, float *eigenvectors) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            eigenvectors[row + (col * n)] = (row == col) ? 1.0F : 0.0F;
        }
    }

    for (int sweep = 0; sweep < 64; ++sweep) {
        float max_offdiag = 0.0F;
        int p = 0;
        int q = 0;

        for (int col = 1; col < n; ++col) {
            for (int row = 0; row < col; ++row) {
                float value = fabsf(matrix[row + (col * n)]);
                if (value > max_offdiag) {
                    max_offdiag = value;
                    p = row;
                    q = col;
                }
            }
        }

        if (max_offdiag <= 1.0e-6F) {
            break;
        }

        float app = matrix[p + (p * n)];
        float aqq = matrix[q + (q * n)];
        float apq = matrix[p + (q * n)];
        float tau = (aqq - app) / (2.0F * apq);
        float t =
            (tau >= 0.0F) ? (1.0F / (tau + sqrtf(1.0F + (tau * tau)))) : (-1.0F / (-tau + sqrtf(1.0F + (tau * tau))));
        float c = 1.0F / sqrtf(1.0F + (t * t));
        float s = t * c;

        matrix[p + (p * n)] = app - (t * apq);
        matrix[q + (q * n)] = aqq + (t * apq);
        matrix[p + (q * n)] = 0.0F;
        matrix[q + (p * n)] = 0.0F;

        for (int col = 0; col < n; ++col) {
            if (col == p || col == q) {
                continue;
            }
            float mp = matrix[p + (col * n)];
            float mq = matrix[q + (col * n)];
            matrix[p + (col * n)] = (c * mp) - (s * mq);
            matrix[col + (p * n)] = matrix[p + (col * n)];
            matrix[q + (col * n)] = (s * mp) + (c * mq);
            matrix[col + (q * n)] = matrix[q + (col * n)];
        }

        for (int row = 0; row < n; ++row) {
            float vp = eigenvectors[row + (p * n)];
            float vq = eigenvectors[row + (q * n)];
            eigenvectors[row + (p * n)] = (c * vp) - (s * vq);
            eigenvectors[row + (q * n)] = (s * vp) + (c * vq);
        }
    }

    for (int i = 0; i < n; ++i) {
        eigenvalues[i] = matrix[i + (i * n)];
    }

    for (int i = 0; i < n - 1; ++i) {
        int min_index = i;
        for (int j = i + 1; j < n; ++j) {
            if (eigenvalues[j] < eigenvalues[min_index]) {
                min_index = j;
            }
        }
        if (min_index != i) {
            float tmp = eigenvalues[i];
            eigenvalues[i] = eigenvalues[min_index];
            eigenvalues[min_index] = tmp;
            fb_slaed3_swap_columns(eigenvectors, n, i, min_index);
        }
    }
}

static void fb_slaed3_build_split_vectors(int n, int n1, int k, const int *ctot, const float *q2, float *vectors) {
    const int n2 = n - n1;
    const int n12 = ctot[0] + ctot[1];
    int top_offset = 0;
    int bottom_offset = n1 * n12;

    for (int col = 0; col < k; ++col) {
        for (int row = 0; row < n; ++row) {
            vectors[row + (col * n)] = 0.0F;
        }
    }

    for (int col = 0; col < ctot[0] && col < k; ++col) {
        for (int row = 0; row < n1; ++row) {
            vectors[row + (col * n)] = q2[top_offset + row];
        }
        top_offset += n1;
    }

    for (int block = 0; block < ctot[1] && (ctot[0] + block) < k; ++block) {
        int col = ctot[0] + block;
        for (int row = 0; row < n1; ++row) {
            vectors[row + (col * n)] = q2[top_offset + row];
        }
        for (int row = 0; row < n2; ++row) {
            vectors[(n1 + row) + (col * n)] = q2[bottom_offset + row];
        }
        top_offset += n1;
        bottom_offset += n2;
    }

    for (int block = 0; block < ctot[2] && (n12 + block) < k; ++block) {
        int col = n12 + block;
        for (int row = 0; row < n2; ++row) {
            vectors[(n1 + row) + (col * n)] = q2[bottom_offset + row];
        }
        bottom_offset += n2;
    }
}

LAPACK_KERNEL FBR_EXPORT void slaed3_(int *k, int *n, int *n1, float *d, float *q, int *ldq, float *rho, float *dlamda,
                                      float *q2, int *indx, int *ctot, float *w, float *s, int *info) {
    const int k_value = *k;
    const int n_value = *n;
    const int n1_value = *n1;
    const int ldq_value = *ldq;
    float *secular = NULL;
    float *split_vectors = NULL;
    float *eigenvectors = NULL;
    float *grouped_eigenvectors = NULL;
    float *eigenvalues = NULL;
    (void)s;

    *info = 0;
    if (k_value < 0) {
        *info = -1;
        return;
    }
    if (n_value < k_value) {
        *info = -2;
        return;
    }
    if (ldq_value < (n_value > 1 ? n_value : 1)) {
        *info = -6;
        return;
    }
    if (k_value == 0) {
        return;
    }

    secular = (float *)malloc(sizeof(float) * (size_t)k_value * (size_t)k_value);
    split_vectors = (float *)malloc(sizeof(float) * (size_t)n_value * (size_t)k_value);
    eigenvectors = (float *)malloc(sizeof(float) * (size_t)k_value * (size_t)k_value);
    grouped_eigenvectors = (float *)malloc(sizeof(float) * (size_t)k_value * (size_t)k_value);
    eigenvalues = (float *)malloc(sizeof(float) * (size_t)k_value);
    if (secular == NULL || split_vectors == NULL || eigenvectors == NULL || grouped_eigenvectors == NULL ||
        eigenvalues == NULL) {
        free(secular);
        free(split_vectors);
        free(eigenvectors);
        free(grouped_eigenvectors);
        free(eigenvalues);
        *info = -100;
        return;
    }

    for (int col = 0; col < k_value; ++col) {
        for (int row = 0; row < k_value; ++row) {
            float update = (*rho) * w[row] * w[col];
            if (row == col) {
                update += dlamda[row];
            }
            secular[row + (col * k_value)] = update;
        }
    }

    fb_slaed3_jacobi(k_value, secular, eigenvalues, eigenvectors);
    fb_slaed3_build_split_vectors(n_value, n1_value, k_value, ctot, q2, split_vectors);

    if (fb_slaed3_has_local_permutation(indx, k_value)) {
        for (int col = 0; col < k_value; ++col) {
            for (int row = 0; row < k_value; ++row) {
                grouped_eigenvectors[row + (col * k_value)] = eigenvectors[(indx[row] - 1) + (col * k_value)];
            }
        }
    } else {
        for (int col = 0; col < k_value; ++col) {
            for (int row = 0; row < k_value; ++row) {
                grouped_eigenvectors[row + (col * k_value)] = eigenvectors[row + (col * k_value)];
            }
        }
    }

    for (int i = 0; i < k_value; ++i) {
        d[i] = eigenvalues[i];
    }
    for (int col = 0; col < k_value; ++col) {
        for (int row = 0; row < n_value; ++row) {
            float sum = 0.0F;
            for (int inner = 0; inner < k_value; ++inner) {
                sum += split_vectors[row + (inner * n_value)] * grouped_eigenvectors[inner + (col * k_value)];
            }
            q[row + (col * ldq_value)] = sum;
        }
    }

    free(secular);
    free(split_vectors);
    free(eigenvectors);
    free(grouped_eigenvectors);
    free(eigenvalues);
}
