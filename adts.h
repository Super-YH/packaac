/*
   ADTS (Audio Data Transport Stream) header writer for HE-AAC encoder
 */

#ifndef __ADTS_H
#define __ADTS_H

#include <stdio.h>

/*
  Write a 7-byte ADTS header (no CRC) to the given FILE.
  
  Parameters:
    f           - output file handle
    profile     - 0=Main, 1=LC, 2=SSR, 3=LTP  (we use LC=1)
    sampleRate  - core sample rate in Hz
    channels    - number of channels in the AAC core (1 or 2)
    frameBytes  - total frame size in bytes (including the 7-byte header)
*/
void WriteAdtsHeader(FILE *f,
                     int   profile,
                     int   sampleRate,
                     int   channels,
                     int   frameBytes);

/*
  Look up the sample rate index for ADTS header.
  Returns -1 if not found.
*/
int GetAdtsSrIndex(int sampleRate);

#endif /* __ADTS_H */
