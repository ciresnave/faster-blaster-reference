/* SPBEQU: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void spbequ_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* spbequ: no-underscore C alias for Fortran-convention spbequ_ */
void spbequ(int *info) {
    spbequ_(info);
}
