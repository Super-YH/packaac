/*
   RDO-based dynamic SBR crossover frequency optimization
   
   Analyzes QMF subband energies to find the optimal startFreq that
   minimizes a combined rate-distortion cost:
   
     RD_cost(k0) = CoreCost(k0) + lambda * SbrCost(k0)
   
   CoreCost: estimated lowband coding difficulty (energy + spectral flatness)
   SbrCost:  estimated highband reconstruction penalty (boundary discontinuity + tonality)
 */

#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <stdio.h>

#include "rdo_cutoff.h"
#include "freq_sca.h"
#include "ffr.h"
#include "count.h"


/* Forward declarations */
static Word32 computeCoreCost(Word32 **qmfEnergies, Word16 *yBufferScale,
                              Word16 noTimeSlots, Word16 k0);
static Word32 computeSbrCost(Word32 **qmfEnergies, Word16 *yBufferScale,
                             Word16 noTimeSlots, Word16 k0, Word16 noQmfChannels);
static Word32 computeTransitionBandRisk(Word32 **qmfEnergies,
                                        Word16 noTimeSlots,
                                        Word16 k0,
                                        Word16 noQmfChannels);
static Word16 getK0ForStartFreq(Word32 sampleFreq, Word16 startFreq);
static Word16 getAdaptiveMaxDelta(const RDO_CUTOFF_STATE *state,
                                  Word32 frameEnergy,
                                  Word16 prevK0,
                                  Word16 currK0);
static Word32 computeNodeCost(const RDO_CUTOFF_STATE *state,
                              Word32 **qmfEnergies,
                              Word16 *yBufferScale,
                              Word16 noTimeSlots,
                              Word16 noQmfChannels,
                              Word16 k0);


/*****************************************************************************

 functionname: RdoCutoffInit
 description:  Initialize the RDO cutoff search state
 returns:      -
 
*****************************************************************************/
void RdoCutoffInit(RDO_CUTOFF_STATE *state,
                   Word16 defaultStartFreq,
                   Word32 sampleFreq,
                   Word32 bitrate,
                   Word16 nChannels,
                   Word16 max_k0,
                   Word16 vbrMode,
                   Word16 vbrQuality,
                   Word16 searchEffort,
                   Word16 autoMode)
{
  Word16 minSf, maxSf;
  Word16 bitrateMaxK0;
  Word16 searchRadius;
  Word32 bitsPerChannel;

  state->defaultStartFreq = defaultStartFreq;                       move16();
  state->prevStartFreq    = defaultStartFreq;                       move16();
  state->sampleFreq       = sampleFreq;                             move32();
  state->bitrate          = bitrate;                                move32();
  state->nChannels        = nChannels;                              move16();
  state->max_k0           = max_k0;                                 move16();

  state->vbrMode          = vbrMode;                                move16();
  state->vbrQuality       = vbrQuality;                             move16();
  state->searchEffort     = searchEffort;                           move16();
  state->autoMode         = autoMode;                               move16();

  bitsPerChannel = ffr_Integer_Div(bitrate, (Word32)nChannels);

  /* Dynamically map search effort (0-10) to RDO parameters */
  if (searchEffort < 0) {
    state->maxDelta = 0;                                            move16();
    state->holdFrames = 32767;                                      move16();
    searchRadius = 0;                                               move16();
  } else if (searchEffort >= 8) {
    state->maxDelta = 8;                                            move16();
    state->holdFrames = 4;                                          move16();
    searchRadius = RDO_SEARCH_RADIUS_MAX;                           move16();
  } else if (searchEffort >= 5) {
    state->maxDelta = 4;                                            move16();
    state->holdFrames = 6;                                          move16();
    searchRadius = bitsPerChannel >= 40000 ? 3 : RDO_SEARCH_RADIUS_MIN; move16();
  } else {
    state->maxDelta = 2;                                            move16();
    state->holdFrames = 12;                                         move16();
    searchRadius = RDO_SEARCH_RADIUS_MIN;                           move16();
  }

  /* Search range: default ± searchRadius, clamped to [0, 15] */
  minSf = sub(defaultStartFreq, searchRadius);
  maxSf = add(defaultStartFreq, searchRadius);

  state->minStartFreq = S_max(0, minSf);                            move16();
  state->maxStartFreq = S_min(15, maxSf);                           move16();

  /* Prevent choosing a startFreq that would yield a k0 exceeding max_k0.
     In dual-rate SBR, max_k0 is typically 32 (half the QMF bands).
     If k0 > 32, it dictates a crossover frequency higher than the 
     core coder's Nyquist, causing a black gap in the spectrogram and 
     potentially memory corruption/FFmpeg decoding errors. */
  while (state->maxStartFreq >= 0) {
    if (getK0ForStartFreq(sampleFreq, state->maxStartFreq) <= state->max_k0)
      break;
    state->maxStartFreq = sub(state->maxStartFreq, 1);
  }

  if (state->maxStartFreq < state->minStartFreq) {
    state->minStartFreq = S_max(0, state->maxStartFreq);            move16();
  }

  /*
    Extra low-bitrate protection against core-band spectrogram holes:
    do not allow very high k0 when the AAC core has too few bits/ch.
  */
  bitrateMaxK0 = state->max_k0;                                     move16();
  test(); sub(1, 1);
  if (bitsPerChannel <= 18000) {
    bitrateMaxK0 = S_min(bitrateMaxK0, 22);                         move16();
  } else if (bitsPerChannel <= 24000) {
    bitrateMaxK0 = S_min(bitrateMaxK0, 24);                         move16();
  } else if (bitsPerChannel <= 32000) {
    bitrateMaxK0 = S_min(bitrateMaxK0, 26);                         move16();
  }

  while (state->maxStartFreq >= state->minStartFreq) {
    if (getK0ForStartFreq(sampleFreq, state->maxStartFreq) <= bitrateMaxK0)
      break;
    state->maxStartFreq = sub(state->maxStartFreq, 1);
  }



  /*
    R-D Weights calculation:
    We scale the weights based on available bitrate (bitsPerChannel).
    
    If bitrate is high (>= 64kbps/ch), the AAC core naturally has plenty
    of bits to achieve transparent coding, so core quantization distortion
    is negligible. In this case, coreWeight becomes 0, and we strongly
    penalize SBR (sbrWeight is high) because we want to push the crossover
    frequency up (larger k0) as much as possible to maximize fidelity.

    SBR errors to save core bits. Thus, coreWeight runs high (256) and
    sbrWeight drops to low (64), pulling k0 down to let SBR cover more.
  */
  if (vbrMode) {
    /* VBR Mode: weights are static targets based purely on requested quality */
    if (vbrQuality >= 80) {
      state->coreWeight = 64;                                               move32();
      state->sbrWeight  = 512;                                              move32();
    } else if (vbrQuality >= 50) {
      state->coreWeight = 128;                                              move32();
      state->sbrWeight  = 256;                                              move32();
    } else {
      state->coreWeight = 256;                                              move32();
      state->sbrWeight  = 64;                                               move32();
    }
  } else {
    /* ABR Mode: adjust weights based on instantaneous effective bitrate */
    test();
  if (bitrate > 0) {
    if (bitsPerChannel >= 64000) {
      state->coreWeight = 64;                                               move32();
    } else if (bitsPerChannel >= 16000) {
      /* ramp down core weight from 256 to 0 */
      Word32 ratio = ffr_Integer_Div(L_sub(64000, bitsPerChannel), 187); /* (64000-16000)/256 ~ 187 */
      state->coreWeight = S_min(256, S_max(0, ratio));                      move32();
    } else {
      state->coreWeight = 256;                                              move32();
    }

    if (bitsPerChannel >= 48000) {
      state->sbrWeight = 512; /* High SBR penalty for max fidelity */       move32();
    } else if (bitsPerChannel >= 24000) {
      state->sbrWeight = 256;                                               move32();
    } else {
      state->sbrWeight = 64;  /* Tolerate more SBR at low bitrates */       move32();
    }
    } else {
      state->coreWeight = 256;                                                move32();
      state->sbrWeight  = 128;                                                move32();
    }
  }

  /* Initialize Viterbi path costs */
  for (minSf = 0; minSf < 17; minSf++) {
    if (minSf == defaultStartFreq) {
      state->pathCost[minSf] = 0;                                   move32();
    } else {
      state->pathCost[minSf] = 0x0FFFFFFF; /* High initial cost for non-default */ move32();
    }
  }

  /* Discourage switching to SBR-OFF state initially unless it's very clear */
  if (autoMode) {
      state->pathCost[16] = 0x0FFFFFFF;                              move32();
  }

  state->holdCounter = 0;                                            move16();
  state->lastK0 = getK0ForStartFreq(sampleFreq, defaultStartFreq);   move16();
  state->smoothedFrameEnergy = 0;                                    move32();
  state->prevPrevStartFreq = defaultStartFreq;                       move16();
  state->frameCounter = 0;                                           move16();
  state->probeInterval = (searchEffort >= 8) ? 6 : ((searchEffort >= 5) ? 10 : 16); move16();
}

static Word16 getAdaptiveMaxDelta(const RDO_CUTOFF_STATE *state,
                                  Word32 frameEnergy,
                                  Word16 prevK0,
                                  Word16 currK0)
{
  Word16 dynamicMaxDelta = state->maxDelta;
  Word16 k0Diff = abs_s(sub(currK0, prevK0));

  test(); sub(1, 1);
  if (frameEnergy < 0x00040000) {
    dynamicMaxDelta = S_min(dynamicMaxDelta, 1);
  }

  test(); sub(1, 1);
  if (k0Diff >= 8) {
    dynamicMaxDelta = S_min(dynamicMaxDelta, 2);
  }

  return S_max(dynamicMaxDelta, 1);
}


/*****************************************************************************

 functionname: getK0ForStartFreq
 description:  Wrapper to compute QMF subband index k0 from startFreq
 returns:      k0 (QMF subband index)
 
*****************************************************************************/
static Word16 getK0ForStartFreq(Word32 sampleFreq, Word16 startFreq)
{
  Word16 k0_min = 11;

  test();
  switch (sampleFreq) {
    case 16000: k0_min = 16; break;
    case 22050: k0_min = 12; break;
    case 24000: k0_min = 11; break;
    case 32000: k0_min = 16; break;
    case 44100: k0_min = 12; break;
    case 48000: k0_min = 11; break;
    default:    k0_min = 11; break;
  }

  test();
  switch (sampleFreq) {
    case 32000:
    {
      Word16 v_offset[] = {-6, -4, -2, -1, 0, 1, 2, 3, 4, 5, 6, 7, 9, 11, 13, 16};
      test(); sub(1, 1);
      if (startFreq < 0) startFreq = 0;
      test(); sub(1, 1);
      if (startFreq > 15) startFreq = 15;
      return add(k0_min, v_offset[startFreq]);
    }
    case 44100:
    case 48000:
    {
      Word16 v_offset[] = {-4, -2, -1, 0, 1, 2, 3, 4, 5, 6, 7, 9, 11, 13, 16, 20};
      test(); sub(1, 1);
      if (startFreq < 0) startFreq = 0;
      test(); sub(1, 1);
      if (startFreq > 15) startFreq = 15;
      return add(k0_min, v_offset[startFreq]);
    }
    default:
    {
      Word16 v_offset[] = {0, 1, 2, 3, 4, 5, 6, 7, 9, 11, 13, 16, 20, 24, 28, 33};
      test(); sub(1, 1);
      if (startFreq < 0) startFreq = 0;
      test(); sub(1, 1);
      if (startFreq > 15) startFreq = 15;
      return add(k0_min, v_offset[startFreq]);
    }
  }
}

static Word16 getK0ForStartFreqExt(Word32 sampleFreq, Word16 startFreq, Word16 noQmfChannels)
{
  test(); sub(1, 1);
  if (startFreq == 16) return noQmfChannels;
  return getK0ForStartFreq(sampleFreq, startFreq);
}


/*****************************************************************************

 functionname: computeCoreCost
 description:  Estimate lowband coding cost from QMF energy distribution.
               Higher energy and flatter spectrum → higher cost.
 returns:      cost value (Q0, higher = more expensive)
 
*****************************************************************************/
static Word32 computeCoreCost(Word32 **qmfEnergies,
                              Word16 *yBufferScale,
                              Word16 noTimeSlots,
                              Word16 k0)
{
  Word32 totalEnergy = 0;
  Word32 meanEnergy = 0;
  Word32 sad = 0;
  Word16 count = 0;
  Word16 t, k;

  (void)yBufferScale; /* scale not needed for relative comparisons */

  /* Calculate total energy and count */
  for (k = 0; k < k0; k++) {
    for (t = 0; t < noTimeSlots; t++) {
      Word32 bandEnergy = L_shr(qmfEnergies[t][k], 8); /* scale down to prevent overflow */
      totalEnergy = L_add(totalEnergy, bandEnergy);
      count = add(count, 1);
    }
  }

  /* Compute Mean energy */
  test();
  if (count > 0) {
    meanEnergy = ffr_Integer_Div(totalEnergy, (Word32)count);
  }

  /* Calculate SAD (Sum of Absolute Differences) from the mean.
     Flattening reduces SAD. A spiky/tonal spectrum has high SAD.
     Core needs more bits for high SAD (complex) signals compared to flat noise. 
     Using SAD instead of MSE keeps the cost scaling linearly with signal power,
     preventing cost explosions during loud transients (attacks). */
  for (k = 0; k < k0; k++) {
    for (t = 0; t < noTimeSlots; t++) {
      Word32 bandEnergy = L_shr(qmfEnergies[t][k], 8);
      Word32 diff = L_abs(L_sub(bandEnergy, meanEnergy));
      sad = L_add(sad, diff);
    }
  }

  /* Core Cost = totalEnergy + SAD penalty.
     SAD indicates how non-flat (tonal/transient) the spectrum is, 
     which requires more precision/bits to encode cleanly in the lowband. */
  totalEnergy = L_add(totalEnergy, sad);

  return totalEnergy;
}


/*****************************************************************************

 functionname: computeSbrCost
 description:  Estimate highband reconstruction quality penalty.
               Tonal energy near crossover and energy discontinuity → high cost.
 returns:      cost value (Q0, higher = worse SBR quality)
 
*****************************************************************************/
static Word32 computeSbrCost(Word32 **qmfEnergies,
                             Word16 *yBufferScale,
                             Word16 noTimeSlots,
                             Word16 k0,
                             Word16 noQmfChannels)
{
  Word32 boundarySAD = 0;
  Word32 highbandSAD = 0;
  Word32 highbandEnergy = 0;
  Word32 meanHBEnergy = 0;
  Word32 sbrCost;
  Word16 countHB = 0;
  Word16 t, k;

  (void)yBufferScale;

  test(); sub(1, 1);
  if (k0 >= noQmfChannels)
    return 0; /* SBR is off, no distortion cost */
  
  test(); sub(1, 1);
  if (k0 <= 0)
    return 0x7FFFFFFF; /* invalid cutoff */

  /* Compute boundary discontinuity cost (SAD at crossover) */
  for (t = 0; t < noTimeSlots; t++) {
    Word32 eCore = L_shr(qmfEnergies[t][sub(k0, 1)], 8);
    Word32 eSbr  = L_shr(qmfEnergies[t][k0], 8);
    Word32 diff  = L_abs(L_sub(eCore, eSbr));
    boundarySAD = L_add(boundarySAD, diff);
  }
  
  /* emphasize boundary matching (scale up SAD) */
  boundarySAD = L_add(boundarySAD, L_shl(boundarySAD, 1));

  /* Compute highband variance (SAD) to penalize sending complex highbands to SBR */
  for (k = k0; k < S_min(noQmfChannels, add(k0, 20)); k++) {
    for (t = 0; t < noTimeSlots; t++) {
      Word32 bandEng = L_shr(qmfEnergies[t][k], 8);
      highbandEnergy = L_add(highbandEnergy, bandEng);
      countHB = add(countHB, 1);
    }
  }

  test();
  if (countHB > 0) {
    meanHBEnergy = ffr_Integer_Div(highbandEnergy, (Word32)countHB);
    
    for (k = k0; k < S_min(noQmfChannels, add(k0, 20)); k++) {
      for (t = 0; t < noTimeSlots; t++) {
        Word32 bandEng = L_shr(qmfEnergies[t][k], 8);
        Word32 diff = L_abs(L_sub(bandEng, meanHBEnergy));
        highbandSAD = L_add(highbandSAD, diff);
      }
    }
  }

  /*
    Combine: SBR cost = Highband Energy + Highband SAD + Boundary SAD
  */
  sbrCost = L_add(highbandEnergy, highbandSAD);
  sbrCost = L_add(sbrCost, boundarySAD);

  /* Boost to make it competitive with core cost scaling */
  sbrCost = L_add(sbrCost, ffr_Integer_Div(sbrCost, 2)); 

  return sbrCost;
}

static Word32 computeTransitionBandRisk(Word32 **qmfEnergies,
                                        Word16 noTimeSlots,
                                        Word16 k0,
                                        Word16 noQmfChannels)
{
  Word32 risk = 0;
  Word16 t;

  test(); test(); sub(1, 1); sub(1, 1);
  if (k0 <= 1 || k0 >= noQmfChannels) {
    return 0;
  }

  for (t = 0; t < noTimeSlots; t++) {
    Word32 e0 = L_shr(qmfEnergies[t][sub(k0, 1)], 8);
    Word32 e1 = L_shr(qmfEnergies[t][k0], 8);
    Word32 e2 = L_shr(qmfEnergies[t][add(k0, 1)], 8);
    Word32 diff01 = L_abs(L_sub(e0, e1));
    Word32 diff12 = L_abs(L_sub(e1, e2));
    risk = L_add(risk, diff01);
    risk = L_add(risk, diff12);
  }

  return risk;
}

static Word32 computeNodeCost(const RDO_CUTOFF_STATE *state,
                              Word32 **qmfEnergies,
                              Word16 *yBufferScale,
                              Word16 noTimeSlots,
                              Word16 noQmfChannels,
                              Word16 k0)
{
  Word32 coreCost = computeCoreCost(qmfEnergies, yBufferScale, noTimeSlots, k0);
  Word32 sbrCost  = computeSbrCost(qmfEnergies, yBufferScale, noTimeSlots, k0, noQmfChannels);

  test(); sub(1, 1);
  if (k0 >= noQmfChannels) {
     /* SBR OFF state: no SBR bits, but core is full bandwidth.
        Add a small bias to bits saving. */
     sbrCost = 0;
  }

  test(); L_sub(1, 1);
  if (state->bitrate > 0 && ffr_Integer_Div(state->bitrate, (Word32)state->nChannels) <= 20000) {
    Word32 transRisk = computeTransitionBandRisk(qmfEnergies, noTimeSlots, k0, noQmfChannels);
    Word32 lowBitrateBias = ffr_Integer_Mult(sub(k0, 11), 0x00008000);
    coreCost = L_add(coreCost, L_shr(lowBitrateBias, 8));
    coreCost = L_add(coreCost, L_shr(transRisk, 2));
  }

  return L_add(L_shr(ffr_Integer_Mult(state->coreWeight, coreCost), 8),
               L_shr(ffr_Integer_Mult(state->sbrWeight, sbrCost), 8));
}


/*****************************************************************************

 functionname: RdoCutoffSearch
 description:  Iterate over candidate startFreq values and select the one
               with minimum R-D cost.
 returns:      optimal startFreq (0-15)
 
*****************************************************************************/
Word16 RdoCutoffSearch(RDO_CUTOFF_STATE *state,
                       Word32 **qmfEnergies,
                       Word16 *yBufferScale,
                       Word16 noTimeSlots,
                       Word16 noQmfChannels)
{
  Word16 sf, prev_sf;
  Word16 searchMinSf, searchMaxSf;
  Word16 bestStartFreq;
  Word32 bestCost;
  Word32 nextPathCost[17];
  Word32 transitionPenalty = 0x00008000;
  Word32 frameEnergy = 0;
  Word32 localFrameEnergy;
  Word16 t, k;

  /*
    Calculate a frame-wide energy to dynamically scale the transition penalty.
    Costs in the RDO scale linearly with energy (amplitude squared), which means 
    a constant penalty would be ignored during loud attacks, and too strong during 
    quiet parts. Scaling by frame energy yields a robust transition penalty across all volumes.
  */
  for (k = 0; k < state->max_k0; k++) {
    for (t = 0; t < noTimeSlots; t++) {
      frameEnergy = L_add(frameEnergy, L_shr(qmfEnergies[t][k], 8));
    }
  }
  
  state->smoothedFrameEnergy = L_add(L_shr(state->smoothedFrameEnergy, 1), L_shr(frameEnergy, 1)); move32();
  localFrameEnergy = state->smoothedFrameEnergy;
  /* Base penalty + scaled energy penalty to maintain stability during loud transients */
  transitionPenalty = L_add(0x00008000, L_shr(localFrameEnergy, 3));

  /*
    Cooldown: after a crossover change, hold the same frequency for
    state->holdFrames frames. This prevents the destructive
    ResetTonCorrParamExtr from being called too frequently.
    Without this, the noise floor estimator and inverse filter detector
    never get a chance to reconverge, causing silence + fade-in.
  */
  test();
  if (state->holdCounter > 0) {
    state->holdCounter = sub(state->holdCounter, 1);                move16();
    return state->prevStartFreq;
  }

  bestStartFreq = state->prevStartFreq;                             move16();
  bestCost = 0x7FFFFFFF;                                            move32();

  /*
    Initialize ALL 16 entries of nextPathCost.
    The search loop only writes entries within [minStartFreq, maxStartFreq].
    Without this, entries outside that range contain stack garbage which
    gets copied into state->pathCost, corrupting future frames' Viterbi
    Decision decisions and causing erratic crossover jumps.
  */
  for (sf = 0; sf < 17; sf++) {
    nextPathCost[sf] = 0x7FFFFFFF;                                  move32();
  }

  searchMinSf = state->minStartFreq;                                move16();
  searchMaxSf = state->maxStartFreq;                                move16();

  if (state->autoMode) {
      searchMaxSf = 16;                                             move16();
  }
  test(); test(); sub(1, 1); sub(1, 1);
  if (state->searchEffort >= 7 && state->probeInterval > 0 &&
      (state->frameCounter % state->probeInterval) == 0) {
    searchMinSf = S_max(0, sub(state->minStartFreq, 1));
    searchMaxSf = S_min(16, add(state->maxStartFreq, 1)); /* Changed from 15 to 16 */
  }

  for (sf = searchMinSf; sf <= searchMaxSf; sf++) {
    Word16 k0;
    Word16 dynamicMaxDelta;
    Word32 totalCost, minTransCost, nodeCost;

    k0 = getK0ForStartFreqExt(state->sampleFreq, sf, noQmfChannels);

    /* Validate k0 range */
    test(); test(); sub(1, 1); sub(1, 1);
    if (k0 <= 0 || (sf < 16 && k0 >= noQmfChannels)) {
      continue;  /* nextPathCost[sf] stays 0x7FFFFFFF from init */
    }

    /* Also enforce max_k0 constraint at search time */
    test(); sub(1, 1);
    if (k0 > state->max_k0) {
      continue;
    }

    dynamicMaxDelta = getAdaptiveMaxDelta(state, localFrameEnergy, state->lastK0, k0);

    nodeCost = computeNodeCost(state, qmfEnergies, yBufferScale, noTimeSlots, noQmfChannels, k0);

    /* Viterbi transition search: find best predecessor state */
    minTransCost = 0x7FFFFFFF;                                      move32();
    for (prev_sf = searchMinSf; prev_sf <= searchMaxSf; prev_sf++) {
      Word32 transCost = state->pathCost[prev_sf];

      if (transCost >= 0x3FFFFFFF) continue;

      /* Penalty for changing frequency, stronger penalty for larger jumps */
      if (sf != prev_sf) {
        Word16 jump = abs_s(sub(sf, prev_sf));
        /* Disallow jumps larger than maxDelta */
        if (jump > dynamicMaxDelta) {
          transCost = L_add(transCost, 0x1FFFFFFF);
        } else {
          Word16 j;
          Word32 jumpPenalty = 0;
          for (j = 0; j < jump; j++) {
            jumpPenalty = L_add(jumpPenalty, transitionPenalty);
          }
          transCost = L_add(transCost, jumpPenalty);
        }

        /* two-frame hysteresis: discourage ping-pong A-B-A crossover movement */
        if (prev_sf == state->prevStartFreq && sf == state->prevPrevStartFreq) {
          transCost = L_add(transCost, L_shl(transitionPenalty, 1));
        }
      }

      if (transCost < minTransCost) {
        minTransCost = transCost;                                   move32();
      }
    }

    totalCost = L_add(nodeCost, minTransCost);
    nextPathCost[sf] = totalCost;                                   move32();

    test(); L_sub(1, 1);
    if (totalCost < bestCost) {
      bestCost = totalCost;                                         move32();
      bestStartFreq = sf;                                           move16();
    }
  }

  /* Update ALL path costs (subtract minimum to prevent overflow while preserving relative differences) */
  {
    Word32 minPathCost = 0x7FFFFFFF;                                move32();
    for (sf = 0; sf < 17; sf++) {
      test(); L_sub(1, 1);
      if (nextPathCost[sf] < minPathCost) {
        minPathCost = nextPathCost[sf];                             move32();
      }
    }
    for (sf = 0; sf < 17; sf++) {
      test(); L_sub(1, 1);
      if (minPathCost < 0x3FFFFFFF && nextPathCost[sf] < 0x7FFFFFFF) {
        state->pathCost[sf] = L_sub(nextPathCost[sf], minPathCost);  move32();
      } else {
        state->pathCost[sf] = nextPathCost[sf];                     move32();
      }
    }
  }

  /* Update state */
  test(); sub(1, 1);
  if (bestStartFreq != state->prevStartFreq) {
    /* Crossover is changing — start cooldown to let SBR state reconverge */
    state->holdCounter = state->holdFrames;                         move16();
  }
  state->prevPrevStartFreq = state->prevStartFreq;                   move16();

  /* High-effort local refine: evaluate neighbors around current optimum and pick best. */
  if (state->searchEffort >= 8) {
    Word16 candSf;
    Word16 refined = bestStartFreq;
    Word32 refinedCost = computeNodeCost(state, qmfEnergies, yBufferScale, noTimeSlots, noQmfChannels,
                                         getK0ForStartFreq(state->sampleFreq, refined));

    for (candSf = S_max(searchMinSf, sub(bestStartFreq, 1)); candSf <= S_min(searchMaxSf, add(bestStartFreq, 1)); candSf++) {
      Word16 candK0 = getK0ForStartFreq(state->sampleFreq, candSf);
      Word32 candCost;
      if (candK0 <= 0 || candK0 >= noQmfChannels || candK0 > state->max_k0) continue;
      candCost = computeNodeCost(state, qmfEnergies, yBufferScale, noTimeSlots, noQmfChannels, candK0);
      if (candCost < refinedCost) {
        refinedCost = candCost;                                      move32();
        refined = candSf;                                            move16();
      }
    }
    bestStartFreq = refined;                                         move16();
  }

  state->prevStartFreq = bestStartFreq;                             move16();
  state->lastK0 = getK0ForStartFreqExt(state->sampleFreq, bestStartFreq, noQmfChannels); move16();
  state->frameCounter = add(state->frameCounter, 1);                move16();

#ifdef RDO_CUTOFF_DEBUG
  fprintf(stderr, "[RDO] sf=%d k0=%d energy=%ld coreW=%ld sbrW=%ld hold=%d\n",
          bestStartFreq, state->lastK0, (long)localFrameEnergy,
          (long)state->coreWeight, (long)state->sbrWeight, state->holdCounter);
#endif

  return bestStartFreq;
}
