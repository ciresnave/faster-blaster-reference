/* CGEEQU: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cgeequ_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cgeequ: no-underscore C alias for Fortran-convention cgeequ_ */
void cgeequ(int *info) {
    cgeequ_(info);
}
