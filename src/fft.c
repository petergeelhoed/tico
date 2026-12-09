
#include "mydefs.h"
#include "mymath.h"
#include "printing.h"

#include <errno.h>
#include <fftw3.h>
#include <getopt.h> // NOLINT(misc-include-cleaner) umbrella header for getopt
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/** @brief Stores command-line options for the FFT utility. */
typedef struct
{
    /** Zero-padding multiplier for the FFT. */
    unsigned int z;
    /** Nonzero to print positive-frequency magnitudes. */
    int pval;
    /** Nonzero to remove a linear trend before the transform. */
    int lval;
    /** Optional frequency scaling value for the output. */
    int fval;
} Config;

/** @brief Holds a dynamically allocated signal and its sample count. */
typedef struct
{
    /** Signal samples. */
    double* data;
    /** Number of samples in data. */
    unsigned int count;
} Signal;

/**
 * @brief Safely reallocates memory for a double array, exits on failure.
 *
 * @param ptr Pointer to the current memory block.
 * @param new_size New size for the array.
 * @return Pointer to the reallocated memory.
 */
static double* safeRealloc(double* ptr, unsigned int new_size)
{
    double* next = realloc(ptr, new_size * sizeof(double));
    if (!next)
    {
        print("Memory allocation failed\n");
        free(ptr);
        exit(EXIT_FAILURE);
    }
    return next;
}

/**
 * @brief Reads double values from stdin into a dynamically allocated Signal
 * struct.
 *
 * @return Signal struct containing the data and count.
 */
static Signal readInput(void)
{
    Signal signalStruct = {malloc(INIT_N * sizeof(double)), 0};
    if (signalStruct.data == NULL)
    {
        print("Initial memory allocation failed\n");
        free(signalStruct.data);
        exit(EXIT_FAILURE);
    }
    unsigned int capacity = INIT_N;
    char line[BUFFER_SIZE];
    char* ptr;
    char* endptr;

    while (fgets(line, sizeof(line), stdin))
    {
        ptr = line;
        while (*ptr)
        {
            errno = 0;
            double readDouble = strtod(ptr, &endptr);
            if (ptr == endptr)
            {
                ptr++;
                continue;
            }

            if (signalStruct.count >= capacity)
            {
                capacity = (capacity * 3) / 2;
                signalStruct.data = safeRealloc(signalStruct.data, capacity);
            }

            signalStruct.data[signalStruct.count++] = readDouble;
            ptr = endptr;
        }
    }
    return signalStruct;
}

/**
 * @brief Runs FFT and optional linear regression on the input signal.
 *
 * @param sig Input signal data.
 * @param cfg Configuration parameters.
 */
static void runFft(Signal sig, Config cfg)
{
    unsigned int arrayLength = sig.count * cfg.z;
    double intercept = 0.0;
    double slope = 0.0;
    double s_err = 0.0;

    // Linear regression removal
    if (cfg.lval)
    {
        double* tmpx = malloc(sig.count * sizeof(double));
        for (unsigned int i = 0; i < sig.count; i++)
        {
            tmpx[i] = i;
        }
        linreg(tmpx, sig.data, sig.count, &intercept, &slope, &s_err);
        print("intercept=%lf slope=%lf s=%lf\n", intercept, slope, s_err);
        free(tmpx);
    }

    fftw_complex* data_in = fftw_alloc_complex(arrayLength);
    fftw_complex* data_out = fftw_alloc_complex(arrayLength);

    for (unsigned int i = 0; i < arrayLength; i++)
    {
        data_in[i][0] =
            (i < sig.count) ? (sig.data[i] - intercept - slope * i) : 0;
        data_in[i][1] = 0;
    }

    fftw_plan plan = fftw_plan_dft_1d((int)arrayLength,
                                      data_in,
                                      data_out,
                                      FFTW_FORWARD,
                                      FFTW_ESTIMATE);
    fftw_execute(plan);

    // Result Printing Logic
    if (cfg.pval)
    {
        for (unsigned int i = (cfg.lval ? 1 : 0); i < (sig.count + 2) / 2; i++)
        {
            double freq = cfg.fval
                              ? (double)sig.count / (i * (unsigned int)cfg.fval)
                              : (double)i / sig.count;
            double mag = 2 * cfg.z *
                         sqrt(pow(data_out[i][0] / arrayLength, 2) +
                              pow(data_out[i][1] / arrayLength, 2));
            printf("%g %g\n", freq, mag);
        }
    }
    else
    {
        for (unsigned int i = 0; i < arrayLength; i++)
        {
            printf("%d %g %g\n",
                   i,
                   data_out[i][0] / arrayLength,
                   data_out[i][1] / arrayLength);
        }
    }

    fftw_destroy_plan(plan);
    fftw_free(data_in);
    fftw_free(data_out);
}

int main(int argc, char** argv)
{
    Config cfg = {1, 0, 0, 0};
    int flag;
    char* endptr;
    // NOLINTNEXTLINE(misc-include-cleaner): getopt.h provides getopt.
    while ((flag = getopt(argc, argv, "zplf:")) != -1)
    {
        switch (flag)
        {
        case 'z':
            cfg.z = 2;
            break;
        case 'p':
            cfg.pval = 1;
            break;
        case 'l':
            cfg.lval = 1;
            break;
        case 'f':
            errno = 0;
            endptr = NULL;
            // NOLINTNEXTLINE(misc-include-cleaner): getopt.h provides getopt.
            long val = strtol(optarg, &endptr, DECIMAL);
            cfg.fval = (int)val;
            break;
        default:
            return -1;
        }
    }

    Signal sig = readInput();
    if (sig.count == 0)
    {
        free(sig.data);
        return -1;
    }

    runFft(sig, cfg);

    free(sig.data);
    fftw_cleanup();
    return 0;
}
