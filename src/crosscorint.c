#include "crosscorint.h"

#include "mydefs.h"
#include "myfft.h"
#include "printing.h"

#include <fftw3.h>
#include <limits.h>
#include <math.h>
#include <stdlib.h>

// Perform cross-correlation using FFT
void crosscorint(size_t ArrayLength,
                 const int* array,
                 const int* ref,
                 int* cross)
{
    // Allocate memory for FFTW complex arrays
    fftw_complex* tmparr = fftw_alloc_complex(ArrayLength);
    fftw_complex* tmpref = fftw_alloc_complex(ArrayLength);
    if (!tmparr || !tmpref)
    {
        print("Memory allocation failed in crosscorint\n");
        if (tmparr)
        {
            fftw_free(tmparr);
        }
        if (tmpref)
        {
            fftw_free(tmpref);
        }
        fftw_cleanup();
        exit(ERROR_ALLOCATE_MEM);
    }

    // Initialize FFTW complex arrays with input data
    for (unsigned int j = 0; j < ArrayLength; j++)
    {
        tmparr[j][0] = array[j];
        tmparr[j][1] = 0.0;
        tmpref[j][0] = ref[j];
        tmpref[j][1] = 0.0;
    }

    // Perform cross-correlation
    fftw_complex* coor = crosscor(ArrayLength, tmparr, tmpref);
    if (!coor)
    {
        print("Cross-correlation failed in crosscorint\n");
        fftw_free(tmpref);
        fftw_free(tmparr);
        fftw_cleanup();
        exit(ERROR_ALLOCATE_MEM);
    }

    // Store results in the output array
    for (unsigned int j = 0; j < ArrayLength; j++)
    {

        long tmp = lround(coor[j][0] * (double)ArrayLength);

        if (tmp > INT_MAX)
        {
            tmp = INT_MAX;
        }
        else if (tmp < INT_MIN)
        {
            tmp = INT_MIN;
        }
        cross[j] = (int)tmp;
    }

    // Free allocated memory
    fftw_free(tmpref);
    fftw_free(tmparr);
    fftw_free(coor);
    fftw_cleanup();
}
