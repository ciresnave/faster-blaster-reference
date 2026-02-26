/* DPPEQU: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dppequ_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dppequ: no-underscore C alias for Fortran-convention dppequ_ */
void dppequ(int *info) {
    dppequ_(info);
}
