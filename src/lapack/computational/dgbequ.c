/* DGBEQU: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dgbequ_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dgbequ: no-underscore C alias for Fortran-convention dgbequ_ */
void dgbequ(int *info) {
    dgbequ_(info);
}
