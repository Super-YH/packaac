/*
   RDO-based dynamic SBR crossover frequency optimization
   
   Per-frame search for optimal startFreq that minimizes combined
   core coding cost + SBR reconstruction quality penalty.
 */

#ifndef __RDO_CUTOFF_H
#define __RDO_CUTOFF_H

#include "basic_op.h"
#include "sbr_def.h"

/* Search window: how many startFreq values above/below default to try.
   Now bitrate-dependent: wider at high bitrates to reach 14kHz crossover.
   The actual radius is computed in RdoCutoffInit(). */
#define RDO_SEARCH_RADIUS_MIN 2
#define RDO_SEARCH_RADIUS_MAX 5

/* Maximum frame-to-frame startFreq change (smoothing).
   Now dynamic based on search effort. */

/* After a crossover change, hold the same frequency for this many frames.
   Now dynamic based on search effort. */

typedef struct {
  Word16 prevStartFreq;      /* previous frame's chosen startFreq */
  Word16 defaultStartFreq;   /* static default from tuning table */
  Word16 minStartFreq;       /* search range lower bound (clamped to 0) */
  Word16 maxStartFreq;       /* search range upper bound (clamped to 15) */
  Word32 sampleFreq;         /* core sample rate */
  Word32 bitrate;            /* total bitrate */
  Word16 nChannels;          /* number of channels */
  Word16 max_k0;             /* maximum allowed k0 for this frame */
  Word16 vbrMode;            /* VBR mode (1) or ABR mode (0) */
  Word16 vbrQuality;         /* VBR quality level (0-100) */
  Word16 searchEffort;       /* Search effort level (0-10) */
  Word16 maxDelta;           /* Max frame-to-frame jump */
  Word16 holdFrames;         /* Frames to wait after change */
  Word32 coreWeight;         /* Core cost weight (Q8) */
  Word32 sbrWeight;          /* SBR cost weight (Q8) */
  Word32 pathCost[17];       /* Viterbi path cost for each startFreq + 1 for SBR OFF */
  Word16 holdCounter;        /* frames remaining before next change allowed */
  Word16 lastK0;             /* previously selected k0 */
  Word16 autoMode;           /* Toggle for mixed LC/HE-AAC (SBR-OFF candidate) */
  Word32 smoothedFrameEnergy;/* low-pass filtered frame energy for penalty scaling */
  Word16 prevPrevStartFreq;  /* second-order temporal anchor for hysteresis */
  Word16 frameCounter;       /* processed frame counter for periodic probe */
  Word16 probeInterval;      /* interval for temporary wider candidate scan */
} RDO_CUTOFF_STATE;


void RdoCutoffInit(RDO_CUTOFF_STATE *state,
                   Word16 defaultStartFreq,
                   Word32 sampleFreq,
                   Word32 bitrate,
                   Word16 nChannels,
                   Word16 max_k0,
                   Word16 vbrMode,
                   Word16 vbrQuality,
                   Word16 searchEffort,
                   Word16 autoMode);

/*
  Perform RDO search over candidate startFreq values.
  
  Parameters:
    state           - RDO state (updated with chosen startFreq)
    qmfEnergies     - YBuffer: [noTimeSlots][QMF_CHANNELS] Word32 energies
    yBufferScale    - scale factors for YBuffer [2]
    noTimeSlots     - number of QMF time slots (typically 16 = 32/2)
    noQmfChannels   - number of QMF channels (typically 64)
    
  Returns:
    Optimal startFreq index (0-15)
*/
Word16 RdoCutoffSearch(RDO_CUTOFF_STATE *state,
                       Word32 **qmfEnergies,
                       Word16 *yBufferScale,
                       Word16 noTimeSlots,
                       Word16 noQmfChannels);

#endif /* __RDO_CUTOFF_H */
