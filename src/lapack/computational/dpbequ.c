/* DPBEQU: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dpbequ_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dpbequ: no-underscore C alias for Fortran-convention dpbequ_ */
void dpbequ(int *info) {
    dpbequ_(info);
}
