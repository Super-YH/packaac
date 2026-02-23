/*
   Quantization
 */
#ifndef _QUANTIZE_H_
#define _QUANTIZE_H_
#include "ffr.h"
#include "intrinsics.h"

/* quantizing */

#define MAX_QUANT 8191

void QuantizeSpectrum(Word16 sfbCnt, 
                      Word16 maxSfbPerGroup,
                      Word16 sfbPerGroup,
                      Word16 *sfbOffset, Word32 *mdctSpectrum,
                      Word16 globalGain, Word16 *scalefactors,
                      Word16 *quantizedSpectrum,
                      Word16 errorDiffusion,
                      Word32 lambda,
                      Word16 *pnsMask,
                      Word16 *isMask,
                      Word32 *sfbEnergy,
                      Word32 *sfbThreshold);

Word32 calcSfbDist(const Word32 *spec,
                   Word16  sfbWidth,
                   Word16  gain);

void AAC_TrellisQuantize(
    Word16 sfbCnt,
    Word16 maxSfbPerGroup,
    Word16 sfbPerGroup,
    Word16 *sfbOffset,
    Word32 *mdctSpectrum,
    Word32 *sfbThreshold,
    Word16 targetBits,
    Word16 *globalGain,
    Word16 *scf,
    Word32 lambda,
    Word16 ch,
    Word16 *isMask,
    Word16 *pnsMask,
    Word16 verbose,
    Word32 sampleRate
);

void AAC_OptimizeMsRdo(
    Word16 sfbCnt,
    Word16 maxSfbPerGroup,
    Word16 sfbPerGroup,
    Word16 *sfbOffset,
    Word32 *mdctSpectrumLeft,
    Word32 *mdctSpectrumRight,
    Word32 *sfbThresholdLeft,
    Word32 *sfbThresholdRight,
    Word16 globalGainLeft,
    Word16 globalGainRight,
    Word16 *scfLeft,
    Word16 *scfRight,
    Word16 *msDigest,
    Word16 *msMask,
    Word16 *isMask,
    Word16 *pnsMaskLeft,
    Word16 *pnsMaskRight,
    Word32 inputLambda,
    Word16 verbose,
    Word16 noIntensityStereo,
    Word32 sampleRate
);

#endif /* _QUANTIZE_H_ */
