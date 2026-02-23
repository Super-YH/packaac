#ifndef LOOKAHEAD_H
#define LOOKAHEAD_H

#include "typedef.h"

/* NUM_SUBBANDSはlookahead.hで定義 */
#define NUM_SUBBANDS        4
#define ATTACK_HOLD_FRAMES  2

#define MAX_CHANNELS        2
#define FRAME_LEN_LONG      1024

typedef struct {
    Word32 energy;
    Word32 prevEnergy;
    Word16 attack;
    Word16 holdCount;
    Word32 subbandEnergy[NUM_SUBBANDS];
} LOOKAHEAD_CHANNEL_DATA;

typedef struct {
    Word16               active;
    LOOKAHEAD_CHANNEL_DATA data[MAX_CHANNELS];
    Word16               lookaheadSamples[MAX_CHANNELS][FRAME_LEN_LONG];
} LOOKAHEAD_STATE;

void LookaheadInit(LOOKAHEAD_STATE *hLook);
void LookaheadProcess(LOOKAHEAD_STATE *hLook,
                      Word16          *timeSignal,
                      Word16           nChannels,
                      Word16           chIncrement);

#endif /* LOOKAHEAD_H */