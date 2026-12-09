#pragma once

#include "config.h"
#include "myarr.h"
#include <alsa/asoundlib.h> //NOLINT(misc-include-cleaner) // IWYU pragma: export
#include <alsa/mixer.h>
#include <alsa/pcm.h>
#include <stdint.h>
#include <stdio.h>

/** @brief Tracks automatic audio-level adjustment and clipping statistics. */
struct AmpResult
{
    /** Sum of absolute sample amplitudes for the current block. */
    long avg;
    /** Number of saturated samples in the current block. */
    int clipCount;
    /** Signed streak of blocks with or without clipping. */
    int clipStreak;
    /** Nonzero when further automatic gain adjustments are locked. */
    int gain_increase_locked;
    /** Nonzero after an automatic gain increase has occurred. */
    int has_increased;
    /** Minimum permitted capture gain. */
    long min_gain;
    /** Maximum permitted capture gain. */
    long max_gain;
};

/** * @brief Context for audio capture, containing ALSA parameters and
 * configuration.
 */
typedef struct CaptureCtx
{
    /** ALSA capture PCM handle. */
    snd_pcm_t* cap;
    /** Actual capture sample rate in samples per second. */
    unsigned int rate;
    /** Number of frames in one ALSA period. */
    snd_pcm_uframes_t periodSize;
    /** Total ALSA buffer size in frames. */
    snd_pcm_uframes_t bufferSize;
    /** Frames processed in each block. */
    size_t ArrayLength;
    /** ALSA mixer handle used for capture gain control. */
    snd_mixer_t* mixerHandle;
    /** ALSA mixer element used for capture gain control. */
    snd_mixer_elem_t* mixerElem;
    /** State used to track clipping and automatic gain changes. */
    struct AmpResult ampResult;
} CaptureCtx;

void open_capture_elem(CaptureCtx* ctx, const CapConfig* cfg);

/**@brief Retrieves the default ALSA audio capture device, preferring sysdefault
 * devices with 'usb' in their description. This function executes the 'arecord
 * -L' command to list available ALSA devices and parses the output to find a
 * suitable default device. It first looks for devices with 'sysdefault:' in
 * their name and 'usb' in their description. If such a device is found, it is
 * returned as the default. If no USB sysdefault device is found, it falls back
 * to any sysdefault device. If no sysdefault devices are found, it returns
 * 'default'.
 * @return A string representing the default ALSA device to use for audio
 * capture.
 */
const char* get_default_device(void);

/** * @brief Initializes the ALSA audio capture device with the specified
 * format, device name, and sample rate.
 *
 * @param format The audio format to use (e.g., SND_PCM_FORMAT_S16_LE).
 * @param device The name of the ALSA device to open (e.g., "default").
 * @param rate A pointer to an unsigned int where the actual sample rate will
 * be stored. This may be modified if the requested rate is not supported.
 * @return A pointer to the initialized snd_pcm_t capture handle, or NULL on
 * failure.
 */
// NOLINTNEXTLINE(misc-include-cleaner)
snd_pcm_t* initAudio(snd_pcm_format_t format, char* device, unsigned int* rate);

/** * @brief Initializes the audio source for capture based on the provided
 * configuration. This function sets up the ALSA capture device and retrieves
 * the actual sample rate being used.
 *
 * @param cfg A pointer to the CapConfig structure containing the desired
 * configuration for audio capture.
 * @param actualRate A pointer to an unsigned int where the actual sample rate
 * will be stored after initialization.
 * @return An integer status code (0 for success, non-zero for failure).
 */
int initAudioSource(CapConfig* cfg, unsigned int* actualRate);

/** * @brief Reads audio data from the capture device or a file into a buffer.
 *
 * This function reads audio samples from the ALSA capture device or from a
 * specified input file, depending on the context. The read samples are stored
 * in the provided buffer.
 *
 * @param derivative A pointer to an integer array where the read audio samples
 * will be stored.
 * @param ArrayLength The number of audio samples to read into the buffer.
 * @param fpInput A pointer to a FILE object representing the input file to read
 * from. If NULL, audio will be read from the capture device.
 * @param ctx A pointer to the CaptureCtx structure containing the capture
 * context and configuration.
 * @param buffer16 A pointer to an int16_t array where the raw audio samples
 * will be stored before being processed into the derivative array.
 * @return An integer status code (0 for success, non-zero for failure).
 */
int readBufferOrFile(int* derivative,
                     size_t ArrayLength,
                     FILE* fpInput,
                     CaptureCtx* ctx,
                     int16_t* buffer16);

/** * @brief Retrieves audio data from the capture context or input file and
 * processes it into a derivative array.
 *
 * This function reads audio samples from the ALSA capture device or from a
 * specified input file, depending on the context. The read samples are stored
 * in the provided output buffer, and a derivative array is computed based on
 * the raw audio samples.
 *
 * @param fpInput A pointer to a FILE object representing the input file to read
 * from. If NULL, audio will be read from the capture device.
 * @param derivative A pointer to a myarr structure where the computed
 * derivative values will be stored.
 * @param ctx A pointer to the CaptureCtx structure containing the capture
 * context and configuration.
 * @param out A pointer to an int16_t array where the raw audio samples will be
 * stored before being processed into the derivative array.
 * @return An integer status code (0 for success, non-zero for failure).
 */
int getData(FILE* fpInput,
            struct myarr* derivative,
            CaptureCtx* ctx,
            int16_t* out);

/** * @brief Cleans up and releases resources associated with the audio capture
 * context.
 *
 * This function resets the CaptureCtx structure, effectively releasing any
 * resources associated with the audio capture context. It is important to call
 * this function when the capture context is no longer needed to prevent
 * resource leaks.
 *
 * @param ctx A pointer to the CaptureCtx structure to be cleaned up.
 */
void captureTeardown(CaptureCtx* ctx);

/** * @brief Sets up the ALSA audio capture device based on the provided context
 * and configuration.
 *
 * This function configures the ALSA capture device according to the parameters
 * specified in the CaptureCtx structure and the CapConfig configuration. It
 * initializes the capture device and prepares it for audio data capture.
 *
 * @param ctx A pointer to the CaptureCtx structure containing the capture
 * context and configuration.
 * @param cfg A pointer to the CapConfig structure containing the desired
 * configuration for audio capture.
 * @param rate The sample rate to be used for audio capture.
 * @return An integer status code (0 for success, non-zero for failure).
 */
int captureSetup(CaptureCtx* ctx, CapConfig* cfg, unsigned int rate);

/** * @brief Reads audio samples from the ALSA capture device into a buffer.
 *
 * This function reads a specified number of audio samples from the ALSA
 * capture device and stores them in the provided output buffer. It handles
 * potential errors such as EAGAIN (no data available) and XRUN (buffer
 * underrun) by implementing appropriate recovery strategies.
 *
 * @param cap A pointer to the snd_pcm_t capture handle representing the ALSA
 * capture device.
 * @param ArrayLength The number of audio samples to read into the output
 * buffer.
 * @param out A pointer to an int16_t array where the read audio samples will be
 * stored.
 * @return The number of samples successfully read, or a negative error code on
 * failure.
 */
int readSamples(snd_pcm_t* cap, size_t ArrayLength, int16_t* out);

/**
 * @brief Get the current microphone amplification (capture volume) from ALSA
 * mixer.
 *
 * This function queries the ALSA mixer for the current capture volume
 * (microphone gain) for the specified capture context.
 *
 * @param ctx Pointer to the CaptureCtx containing the mixer handle and element.
 * @param value Output pointer for the amplification value.
 * @return 0 on success, -1 on failure.
 */
int get_mic_amplification(const CaptureCtx* ctx, long* value);

/**
 * @brief Set the microphone amplification (capture volume) using ALSA mixer.
 *
 * This function sets the ALSA mixer capture volume (microphone gain) to the
 * specified value for the given capture context. The value should be within the
 * hardware limits stored in the context's AmpResult struct.
 *
 * @param ctx Pointer to the CaptureCtx containing the mixer handle and element.
 * @param value The amplification value to set.
 * @return 0 on success, -1 on failure.
 */
int set_mic_amplification(const CaptureCtx* ctx, long value);
