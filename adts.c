/*
   ADTS (Audio Data Transport Stream) header writer for HE-AAC encoder
   
   Writes a 7-byte ADTS fixed+variable header per ISO 14496-3 / ISO 13818-7.
   CRC is absent (protection_absent=1), so no CRC word is appended.
 */

#include "adts.h"

static const int adtsSrIndexTable[] = {
  96000, 88200, 64000, 48000, 44100, 32000,
  24000, 22050, 16000, 12000, 11025,  8000,
   7350,    -1
};


int GetAdtsSrIndex(int sampleRate)
{
  int i;
  for (i = 0; adtsSrIndexTable[i] > 0; i++) {
    if (adtsSrIndexTable[i] == sampleRate)
      return i;
  }
  return -1;  /* not found */
}


void WriteAdtsHeader(FILE *f,
                     int   profile,
                     int   sampleRate,
                     int   channels,
                     int   frameBytes)
{
  unsigned char header[7];
  int srIndex;
  int frameLenWithHeader;

  srIndex = GetAdtsSrIndex(sampleRate);
  if (srIndex < 0) srIndex = 4; /* fallback to 44100 */

  frameLenWithHeader = frameBytes + 7;  /* payload + 7 byte header */

  /* Fixed header (28 bits) */
  /* syncword                 12 bits: 0xFFF */
  /* ID                        1 bit:  0 = MPEG-4, 1 = MPEG-2 */
  /* layer                     2 bits: 00 */
  /* protection_absent         1 bit:  1 (no CRC) */
  header[0] = 0xFF;
  header[1] = 0xF1;  /* 1111 0001 = sync(4) | ID=0(MPEG4) | layer=00 | protection=1 */

  /* profile                   2 bits: (profile) 01=LC */
  /* sampling_frequency_index  4 bits */
  /* private_bit               1 bit:  0 */
  /* channel_configuration     3 bits (upper 1 bit here) */
  header[2] = (unsigned char)(((profile & 0x3) << 6) | 
               ((srIndex & 0xF) << 2) |
               (0 << 1) |             /* private bit */
               ((channels >> 2) & 0x1));

  /* channel_configuration     2 bits (lower 2 bits) */
  /* original_copy             1 bit: 0 */
  /* home                      1 bit: 0 */
  /* copyright_id_bit          1 bit: 0 */
  /* copyright_id_start        1 bit: 0 */
  /* frame_length             13 bits (upper 2 bits here) */
  header[3] = (unsigned char)(((channels & 0x3) << 6) |
               (0 << 5) |             /* original/copy */
               (0 << 4) |             /* home */
               (0 << 3) |             /* copyright_id_bit */
               (0 << 2) |             /* copyright_id_start */
               ((frameLenWithHeader >> 11) & 0x3));

  /* frame_length             13 bits (middle 8 bits) */
  header[4] = (unsigned char)((frameLenWithHeader >> 3) & 0xFF);

  /* frame_length             13 bits (lower 3 bits) */
  /* buffer_fullness          11 bits (upper 5 bits) */
  header[5] = (unsigned char)(((frameLenWithHeader & 0x7) << 5) |
               0x1F);  /* buffer fullness = 0x7FF (VBR) upper 5 bits */

  /* buffer_fullness          11 bits (lower 6 bits) */
  /* number_of_raw_data_blocks_in_frame  2 bits: 0 (1 block per frame) */
  header[6] = (unsigned char)(0xFC);   /* 111111 00 = fullness(6 low bits=0x3F) | num_blocks=0 */

  fwrite(header, 1, 7, f);
}
