/* SPPEQU: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void sppequ_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* sppequ: no-underscore C alias for Fortran-convention sppequ_ */
void sppequ(int *info) {
    sppequ_(info);
}
