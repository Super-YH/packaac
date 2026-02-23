#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "au_channel.h"

typedef struct {
    FILE* fp;
    unsigned short audioFormat;
    unsigned short bitsPerSample;
} AuChannelHandle;

static void skip_chunk(FILE* fp, unsigned int chunkSize)
{
    long skip = (long)chunkSize;
    if (chunkSize & 1U) {
        skip += 1;
    }
    fseek(fp, skip, SEEK_CUR);
}

AuChanError AuChannelOpen(hAudioChannel* audioChannel,
                          char const* filename,
                          AuChanMode mode,
                          AuChanType* type,
                          AuChanInfo* info)
{
    FILE* fp;
    char chunkId[4];
    unsigned int chunkSize;
    int fmtFound = 0;
    int dataFound = 0;
    unsigned short audioFormat = 0;
    unsigned short bitsPerSample = 16;
    unsigned short blockAlign = 0;

    if (mode != AU_CHAN_READ) {
        return AU_CHAN_UNSUPPORTED_SETTINGS;
    }

    fp = fopen(filename, "rb");
    if (!fp) {
        return AU_CHAN_FILE_INEXISTENT;
    }

    if (fread(chunkId, 1, 4, fp) != 4 || strncmp(chunkId, "RIFF", 4) != 0) goto error;
    if (fread(&chunkSize, 4, 1, fp) != 1) goto error;
    if (fread(chunkId, 1, 4, fp) != 4 || strncmp(chunkId, "WAVE", 4) != 0) goto error;

    info->valid = 0;

    while (fread(chunkId, 1, 4, fp) == 4 && fread(&chunkSize, 4, 1, fp) == 1) {
        if (strncmp(chunkId, "fmt ", 4) == 0) {
            unsigned short numChannels;
            unsigned int sampleRate;
            unsigned int byteRate;

            if (fread(&audioFormat, 2, 1, fp) != 1) goto error;
            if (fread(&numChannels, 2, 1, fp) != 1) goto error;
            if (fread(&sampleRate, 4, 1, fp) != 1) goto error;
            if (fread(&byteRate, 4, 1, fp) != 1) goto error;
            if (fread(&blockAlign, 2, 1, fp) != 1) goto error;
            if (fread(&bitsPerSample, 2, 1, fp) != 1) goto error;

            info->valid = 1;
            info->bitsPerSample = bitsPerSample;
            info->sampleRate = (int)sampleRate;
            info->nChannels = (int)numChannels;
            info->isLittleEndian = 1;

            fmtFound = 1;

            if (audioFormat != 1) {
                goto error;
            }
            if (bitsPerSample != 8 && bitsPerSample != 16 && bitsPerSample != 24 && bitsPerSample != 32) {
                goto error;
            }

            if (chunkSize > 16) {
                fseek(fp, (long)(chunkSize - 16), SEEK_CUR);
            }
            if (chunkSize & 1U) {
                fseek(fp, 1, SEEK_CUR);
            }
        } else if (strncmp(chunkId, "data", 4) == 0) {
            if (fmtFound) {
                if (blockAlign == 0) {
                    goto error;
                }
                info->nSamples = chunkSize / (long)(bitsPerSample / 8);
            }
            dataFound = 1;
            break;
        } else {
            skip_chunk(fp, chunkSize);
        }
    }

    if (!fmtFound || !dataFound) {
        goto error;
    }

    {
        AuChannelHandle* handle = (AuChannelHandle*)malloc(sizeof(AuChannelHandle));
        if (!handle) {
            goto error;
        }
        handle->fp = fp;
        handle->audioFormat = audioFormat;
        handle->bitsPerSample = bitsPerSample;

        *type = TYPE_PCM;
        *audioChannel = (hAudioChannel)handle;
    }

    return AU_CHAN_OK;

error:
    if (fp) fclose(fp);
    return AU_CHAN_INFO_INVALID;
}

void AuChannelClose(hAudioChannel audioChannel)
{
    AuChannelHandle* handle = (AuChannelHandle*)audioChannel;
    if (handle) {
        if (handle->fp) {
            fclose(handle->fp);
        }
        free(handle);
    }
}

AuChanError AuChannelReadShort(hAudioChannel audioChannel,
                               short* samples,
                               int nSamples,
                               int* read)
{
    AuChannelHandle* handle = (AuChannelHandle*)audioChannel;
    int i;

    if (!handle || !handle->fp) return AU_CHAN_GENERAL_ERROR;

    if (handle->bitsPerSample == 16) {
        size_t result = fread(samples, sizeof(short), (size_t)nSamples, handle->fp);
        if (read) {
            *read = (int)result;
        }
        if (result == 0 && feof(handle->fp)) {
            return AU_CHANNEL_READ_EXHAUSTED;
        }
        return AU_CHAN_OK;
    }

    for (i = 0; i < nSamples; ++i) {
        if (handle->bitsPerSample == 8) {
            unsigned char v;
            if (fread(&v, 1, 1, handle->fp) != 1) {
                break;
            }
            samples[i] = (short)(((int)v - 128) << 8);
        } else if (handle->bitsPerSample == 24) {
            unsigned char b[3];
            int val;
            if (fread(b, 1, 3, handle->fp) != 3) {
                break;
            }
            val = (int)b[0] | ((int)b[1] << 8) | ((int)b[2] << 16);
            if (val & 0x800000) {
                val |= ~0xFFFFFF;
            }
            samples[i] = (short)(val >> 8);
        } else if (handle->bitsPerSample == 32) {
            unsigned char b[4];
            int val;
            if (fread(b, 1, 4, handle->fp) != 4) {
                break;
            }
            val = (int)b[0] | ((int)b[1] << 8) | ((int)b[2] << 16) | ((int)b[3] << 24);
            samples[i] = (short)(val >> 16);
        } else {
            return AU_CHAN_UNSUPPORTED_SETTINGS;
        }
    }

    if (read) {
        *read = i;
    }

    if (i == 0 && feof(handle->fp)) {
        return AU_CHANNEL_READ_EXHAUSTED;
    }

    return AU_CHAN_OK;
}
