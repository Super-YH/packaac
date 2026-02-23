/*
   Psychoacoustic major function block
 */
#include <stdlib.h>
#include <string.h>

#include <math.h>
#include "psy_const.h"
#include "block_switch.h"
#include "transform.h"
#include "spreading.h"
#include "pre_echo_control.h"
#include "band_nrg.h"
#include "psy_configuration.h"
#include "psy_data.h"
#include "ms_stereo.h"
#include "interface.h"
#include "psy_main.h"
#include "grp_data.h"
#include "tns_func.h"
#include "aac_ram.h"
#include "count.h"

/*                                    long       start       short       stop */
static Word16 blockType2windowShape[] = {SINE_WINDOW,SINE_WINDOW,SINE_WINDOW,SINE_WINDOW};

/* Tonality detection constants */
#define NOISE_RATIO_BASE  0x0800  /* -12 dB */
#define TONAL_RATIO       0x0029  /* -29 dB */

/* 周波数帯域に応じた許容ノイズ比 */
static Word16 GetFreqAdjustedNoiseRatio(Word16 sfbIndex)
{
    if (sfbIndex > 45) return 0x4000;  /* -3dB  : 20kHz付近 */
    if (sfbIndex > 40) return 0x2000;  /* -6dB  : 17kHz付近 */
    if (sfbIndex > 35) return 0x1800;  /* -8dB  : 14kHz付近 */
    if (sfbIndex > 30) return 0x0900;  /* -10dB : 11kHz付近 */
    if (sfbIndex > 25) return 0x0800;  /* -12dB : 8kHz付近 */
    if (sfbIndex > 20) return 0x0600;  /* -14dB : 5kHz付近 */
    if (sfbIndex > 15) return 0x0400;  /* -16dB : 2.5kHz付近 */
    return NOISE_RATIO_BASE;           /* -12dB : それ以下  */
}

/*****************************************************************************
    ffr_log2
    入力: x (Word32, 正の値)
    出力: log2(x) Q15形式
*****************************************************************************/
static Word32 ffr_log2(Word32 x)
{
    Word16 exp;
    Word16 frac, t;
    Word32 log_mant;

    if (x <= 0) return -0x00100000L; /* -32.0 in Q15 */

    exp = norm_l(x);
    frac = extract_h(L_shl(x, exp)); /* Q15, range [0.5, 1.0) */
    t = sub(frac, 0x4000); /* [0, 0x4000) */
    
    /* Linear approximation: log2(0.5 + t) approx -1 + 2.8854 * t */
    /* 23637 is 1.4427 in Q14. 2 * 1.4427 = 2.8854 */
    /* L_mult(t, 23637) is Q15 * Q14 -> Q30. 
       Shift by 14 -> Q16. 
    */
    log_mant = L_shr(L_mult(t, 23637), 14);

    /* Result (Q15) = (30 - exp - 1) + (log_mant >> 1) */
    return L_add(L_shl(L_deposit_l(sub(29, exp)), 15), L_shr(log_mant, 1));
}

/*****************************************************************************
    ffr_pow2
    入力: x (Word32, Q15形式のlog2値)
    出力: 2^x (Word32)
*****************************************************************************/
static Word32 ffr_pow2(Word32 x)
{
    Word16 intPart;
    Word16 fracPart;
    Word32 result;

    /* Separate into integer and fractional parts */
    intPart  = extract_l(L_shr(x, 15));
    fracPart = extract_l(L_sub(x, L_shl(L_deposit_l(intPart), 15))); /* [0, 1.0) in Q15 */

    /* 2^f approx 1 + 0.6931*f + 0.2402*f^2 */
    {
        Word16 t = fracPart;
        Word16 t2 = extract_l(L_shr(L_mult(t, t), 15));
        /* 0x58B9 ≈ 0.6931 in Q15. 0x1EB8 ≈ 0.2402 in Q15. */
        Word32 term1 = L_mult(t, 0x58B9);  /* Q31 */
        Word32 term2 = L_mult(t2, 0x1EB8); /* Q31 */
        
        /* frac result in Q30 */
        Word32 frac = L_add(0x40000000L, L_shr(L_add(term1, term2), 1));

        /* Since frac is Q30 (representing 1.x), Log2(frac) is in [0, 1).
           Applying intPart corresponds to shifting. */
        /* We return a value where 1.0 is 0x40000000 (Q30). */
        if (intPart >= 0)
            result = L_shl(frac, intPart);
        else
            result = L_shr(frac, negate(intPart));
    }

    return result;
}

/*****************************************************************************
    functionname: GetMaskingRatio
    description:  SFMベースのトーナリティ検出によるマスキング比計算
                  高域ほど量子化ノイズを許容する
*****************************************************************************/
static Word16 GetMaskingRatio(const Word32 *spectrum,
                              Word16 start,
                              Word16 end,
                              Word32 globalEnergy,
                              Word16 sfbIndex)
{
    Word16 i, n, weight;
    Word32 maxVal = 0;
    Word16 noiseRatio, ratio;
    Word32 arithMean, geoMean;
    Word32 sfm, par;

    noiseRatio = GetFreqAdjustedNoiseRatio(sfbIndex);

    n = sub(end, start);
    if (n <= 0) return noiseRatio;

    /* Find max magnitude for normalization */
    for (i = start; i < end; i++) {
        Word32 val = L_abs(spectrum[i]);
        if (val > maxVal) maxVal = val;
    }

    if (maxVal <= 0) return noiseRatio;

    /* Calculate SFM and PAR using local normalization to avoid fixed-point precision issues */
    {
        double doubleArithMag = 0.0;
        double doubleArithEn = 0.0;
        double doubleSumLog = 0.0;
        double doubleN = (double)n;

        for (i = start; i < end; i++) {
            double v = (double)L_abs(spectrum[i]);
            if (v > 0.0) {
                doubleSumLog += log(v);
                doubleArithMag += v;
                doubleArithEn += v * v;
            } else {
                doubleSumLog -= 10.0; /* Small penalty */
            }
        }

        if (doubleArithMag > 1.0e-10) {
            double geoMeanM = exp(doubleSumLog / doubleN);
            double arithMeanM = doubleArithMag / doubleN;
            double arithMeanE = doubleArithEn / doubleN;

            double sfmD = geoMeanM / arithMeanM;
            double parD = 1.0;
            if (arithMeanE > 1.0e-10) {
                parD = ((double)maxVal * (double)maxVal) / arithMeanE;
            }

            /* Map SFM [0.2, 0.8] to score [0, 1] (noise if high) */
            double sfmScoreD;
            if (sfmD <= 0.2) sfmScoreD = 0.0;
            else if (sfmD >= 0.8) sfmScoreD = 1.0;
            else sfmScoreD = (sfmD - 0.2) / 0.6;

            /* Map PAR [3.0, 10.0] to score [1, 0] (noise if low) */
            double parScoreD;
            if (parD >= 10.0) parScoreD = 0.0;
            else if (parD <= 3.0) parScoreD = 1.0;
            else parScoreD = (10.0 - parD) / 7.0;

            /* Combined score: noise if both agree it's noise */
            double weightD = (sfmScoreD > parScoreD) ? sfmScoreD : parScoreD;

            double ratioD = (double)TONAL_RATIO + weightD * (double)(noiseRatio - TONAL_RATIO);
            ratio = (Word16)(ratioD + 0.5);
            
            /* High frequency relaxation for tonal bands */
            if (weightD < 0.25 && sfbIndex > 35) {
                ratio += (sfbIndex - 35) * 4;
            }
            if (ratio > noiseRatio) ratio = noiseRatio;
        } else {
            ratio = noiseRatio;
        }
    }

    return ratio;
}

/*
  forward definitions
*/
static Word16 advancePsychLong(PSY_DATA* psyData,
                               TNS_DATA* tnsData,
                               PSY_CONFIGURATION_LONG *hPsyConfLong,
                               PSY_OUT_CHANNEL* psyOutChannel,
                               Word32 *pScratchTns,
                               const TNS_DATA *tnsData2,
                               const Word16 ch,
                               Word32 lambda,
                               Word16 verbose);

static Word16 advancePsychLongMS (PSY_DATA  psyData[MAX_CHANNELS],
                                  const PSY_CONFIGURATION_LONG *hPsyConfLong);

static Word16 advancePsychShort(PSY_DATA* psyData,
                                TNS_DATA* tnsData,
                                const PSY_CONFIGURATION_SHORT *hPsyConfShort,
                                PSY_OUT_CHANNEL* psyOutChannel,
                                Word32 *pScratchTns,
                                const TNS_DATA *tnsData2,
                                const Word16 ch,
                                Word32 lambda,
                                Word16 verbose);

static Word16 advancePsychShortMS (PSY_DATA  psyData[MAX_CHANNELS],
                                   const PSY_CONFIGURATION_SHORT *hPsyConfShort);


/*****************************************************************************

    functionname: PsyNew
    description:  allocates memory for psychoacoustic
    returns:      an error code
    input:        pointer to a psych handle

*****************************************************************************/
Word16 PsyNew(PSY_KERNEL *hPsy, Word32 nChan)
{
  Word16 i;
   
  for (i=0; i<nChan; i++){
    /*
      reserve memory for mdct delay buffer
    */
    hPsy->psyData[i].mdctDelayBuffer = &mdctDelayBuffer[i*BLOCK_SWITCHING_OFFSET];
      
    /*
      reserve memory for mdct spectum
    */
      
    hPsy->psyData[i].mdctSpectrum = &mdctSpectrum[i*FRAME_LEN_LONG];
  }

  hPsy->pScratchTns = scratchTNS;

  return 0;
}


/*****************************************************************************

    functionname: PsyDelete
    description:  allocates memory for psychoacoustic
    returns:      an error code

*****************************************************************************/
Word16 PsyDelete(PSY_KERNEL  *hPsy)
{
  /*
    nothing to do
  */
  hPsy=NULL;
  return 0;
}


/*****************************************************************************

    functionname: PsyOutNew
    description:  allocates memory for psyOut struc
    returns:      an error code
    input:        pointer to a psych handle

*****************************************************************************/
Word16 PsyOutNew(PSY_OUT *hPsyOut)
{
  memset(hPsyOut,0,sizeof(PSY_OUT));
  /*
    alloc some more stuff, tbd
  */
  return 0;
}

/*****************************************************************************

    functionname: PsyOutDelete
    description:  allocates memory for psychoacoustic
    returns:      an error code

*****************************************************************************/
Word16 PsyOutDelete(PSY_OUT *hPsyOut)
{
  hPsyOut=NULL;
  return 0;
}


/*****************************************************************************

    functionname: psyMainInit
    description:  initializes psychoacoustic
    returns:      an error code

*****************************************************************************/

Word16 psyMainInit(PSY_KERNEL *hPsy,
                   Word32 sampleRate,
                   Word32 bitRate,
                   Word16 channels,
                   Word16 tnsMask,
                   Word16 bandwidth)
{
  Word16 ch, err;
  Word32 channelBitRate = ffr_divideWord32(bitRate, channels);

  err = InitPsyConfigurationLong(channelBitRate,
                                 sampleRate,
                                 bandwidth,
                                 &(hPsy->psyConfLong));

  
  if (!err) {
    err = InitTnsConfigurationLong(bitRate, sampleRate, channels,
                                   &hPsy->psyConfLong.tnsConf, &hPsy->psyConfLong, tnsMask&2);
    
  }

  
  if (!err)
    err = InitPsyConfigurationShort(channelBitRate,
                                    sampleRate,
                                    bandwidth,
                                    &hPsy->psyConfShort);
  
  if (!err) {
    err = InitTnsConfigurationShort(bitRate, sampleRate, channels,
                                    &hPsy->psyConfShort.tnsConf, &hPsy->psyConfShort, tnsMask&1);
    
  }

  
  if (!err)
    for(ch=0;ch < channels;ch++){
  
      InitBlockSwitching(&hPsy->psyData[ch].blockSwitchingControl,
                         bitRate, channels);

      InitPreEchoControl(hPsy->psyData[ch].sfbThresholdnm1,
                         hPsy->psyConfLong.sfbCnt,
                         hPsy->psyConfLong.sfbThresholdQuiet);
      hPsy->psyData[ch].mdctScalenm1 = 0;                               
    }

  return(err);
}







/*****************************************************************************

    functionname: psyMain
    description:  psychoacoustic
    returns:      an error code

        This function assumes that enough input data is in the modulo buffer.

*****************************************************************************/

Word16 psyMain(Word16                   nChannels,
               ELEMENT_INFO            *elemInfo,
               Word16                  *timeSignal, 
               PSY_DATA                 psyData[MAX_CHANNELS],
               TNS_DATA                 tnsData[MAX_CHANNELS],
               PSY_CONFIGURATION_LONG  *hPsyConfLong,
               PSY_CONFIGURATION_SHORT *hPsyConfShort,
               PSY_OUT_CHANNEL          psyOutChannel[MAX_CHANNELS],
               PSY_OUT_ELEMENT         *psyOutElement,
               Word32                  *pScratchTns,
               Word32                   lambda,
               Word16                   verbose)
{
  Word16 maxSfbPerGroup[MAX_CHANNELS];
  Word16 groupedSfbOffset[MAX_CHANNELS][MAX_GROUPED_SFB+1];  /* plus one for last dummy offset ! */
  Word16 groupedSfbMinSnr[MAX_CHANNELS][MAX_GROUPED_SFB];
  Word16 mdctScalingArray[MAX_CHANNELS];

  Word16 ch;   /* counts through channels          */
  Word16 sfb;  /* counts through scalefactor bands */
  Word16 line; /* counts through lines             */
  Word16 channels;
  Word16 maxScale;

  channels = elemInfo->nChannelsInEl;                           
  maxScale = 0;                                                 

  /* block switching */
  for(ch = 0; ch < channels; ch++) {
    BlockSwitching(&psyData[ch].blockSwitchingControl,
                   timeSignal+elemInfo->ChannelIndex[ch],
                   nChannels);
  }

  /* synch left and right block type */
  SyncBlockSwitching(&psyData[0].blockSwitchingControl,
                     &psyData[1].blockSwitchingControl,
                     channels);

  /* transform
     and get maxScale (max mdctScaling) for all channels */
  for(ch=0; ch<channels; ch++) {
    Transform_Real(psyData[ch].mdctDelayBuffer,
                   timeSignal+elemInfo->ChannelIndex[ch],
                   nChannels,
                   psyData[ch].mdctSpectrum,
                   &(mdctScalingArray[ch]),
                   psyData[ch].blockSwitchingControl.windowSequence);
    maxScale = S_max(maxScale, mdctScalingArray[ch]);
  }

  /* common scaling for all channels */
  for (ch=0; ch<channels; ch++) {
    Word16 scaleDiff = sub(maxScale, mdctScalingArray[ch]);
    
    if (scaleDiff > 0) {
      for(line=0; line<FRAME_LEN_LONG; line++) {
        psyData[ch].mdctSpectrum[line] = L_shr(psyData[ch].mdctSpectrum[line], scaleDiff);
      }
    }
    psyData[ch].mdctScale = maxScale;                                   
  }

  for (ch=0; ch<channels; ch++) {
    
    if(sub(psyData[ch].blockSwitchingControl.windowSequence, SHORT_WINDOW) != 0) {
      advancePsychLong(&psyData[ch],
                       &tnsData[ch],
                       hPsyConfLong,
                       &psyOutChannel[ch],
                       pScratchTns,
                       &tnsData[sub(1,ch)],
                       ch,
                       lambda,
                       verbose);

      /* determine maxSfb */
      for (sfb=hPsyConfLong->sfbCnt-1; sfb>=0; sfb--) {
        for (line=sub(hPsyConfLong->sfbOffset[sfb+1],1); line>=hPsyConfLong->sfbOffset[sfb]; line--) {
          
          if (psyData[ch].mdctSpectrum[line] != 0) break;
        }
        if (sub(line, hPsyConfLong->sfbOffset[sfb]) >= 0) break;
      }
      maxSfbPerGroup[ch] = add(sfb, 1);

      /* Calc bandwise energies for mid and side channel
         Do it only if 2 channels exist */
      
      if (sub(ch,1) == 0)
        advancePsychLongMS(psyData, hPsyConfLong);
    }
    else {
      advancePsychShort(&psyData[ch],
                        &tnsData[ch],
                        hPsyConfShort,
                        &psyOutChannel[ch],
                        pScratchTns,
                        &tnsData[sub(1,ch)],
                        ch,
                        lambda,
                        verbose);

      /* Calc bandwise energies for mid and side channel
         Do it only if 2 channels exist */
      
      if (sub(ch,1) == 0)
        advancePsychShortMS (psyData, hPsyConfShort);
    }
  }

  /* group short data */
  for(ch=0; ch<channels; ch++) {
    
    if (sub(psyData[ch].blockSwitchingControl.windowSequence, SHORT_WINDOW) == 0) {
      groupShortData(psyData[ch].mdctSpectrum,
                     pScratchTns,
                     &psyData[ch].sfbThreshold,
                     &psyData[ch].sfbEnergy,
                     &psyData[ch].sfbEnergyMS,
                     &psyData[ch].sfbSpreadedEnergy,
                     hPsyConfShort->sfbCnt,
                     hPsyConfShort->sfbOffset,
                     hPsyConfShort->sfbMinSnr,
                     groupedSfbOffset[ch],
                     &maxSfbPerGroup[ch],
                     groupedSfbMinSnr[ch],
                     psyData[ch].blockSwitchingControl.noOfGroups,
                     psyData[ch].blockSwitchingControl.groupLen);
    }
  }


#if (MAX_CHANNELS>1)
  /*
    stereo Processing
  */
  if (sub(channels, 2) == 0) {
    psyOutElement->toolsInfo.msDigest = MS_NONE;                
    maxSfbPerGroup[0] = maxSfbPerGroup[1] = S_max(maxSfbPerGroup[0], maxSfbPerGroup[1]);

    
    if (sub(psyData[0].blockSwitchingControl.windowSequence, SHORT_WINDOW) != 0)
      MsStereoProcessing(psyData[0].sfbEnergy.sfbLong,
                         psyData[1].sfbEnergy.sfbLong,
                         psyData[0].sfbEnergyMS.sfbLong,
                         psyData[1].sfbEnergyMS.sfbLong,
                         psyData[0].mdctSpectrum,
                         psyData[1].mdctSpectrum,
                         psyData[0].sfbThreshold.sfbLong,
                         psyData[1].sfbThreshold.sfbLong,
                         psyData[0].sfbSpreadedEnergy.sfbLong,
                         psyData[1].sfbSpreadedEnergy.sfbLong,
                         (Word16*)&psyOutElement->toolsInfo.msDigest,
                         (Word16*)psyOutElement->toolsInfo.msMask,
                         hPsyConfLong->sfbCnt,
                         hPsyConfLong->sfbCnt,
                         maxSfbPerGroup[0],
                         (const Word16*)hPsyConfLong->sfbOffset,
                         &psyOutElement->weightMsLrPeRatio);
      else
        MsStereoProcessing(psyData[0].sfbEnergy.sfbLong,
                           psyData[1].sfbEnergy.sfbLong,
                           psyData[0].sfbEnergyMS.sfbLong,
                           psyData[1].sfbEnergyMS.sfbLong,
                           psyData[0].mdctSpectrum,
                           psyData[1].mdctSpectrum,
                           psyData[0].sfbThreshold.sfbLong,
                           psyData[1].sfbThreshold.sfbLong,
                           psyData[0].sfbSpreadedEnergy.sfbLong,
                           psyData[1].sfbSpreadedEnergy.sfbLong,
                           (Word16*)&psyOutElement->toolsInfo.msDigest,
                           (Word16*)psyOutElement->toolsInfo.msMask,
                           psyData[0].blockSwitchingControl.noOfGroups*hPsyConfShort->sfbCnt,
                           hPsyConfShort->sfbCnt,
                           maxSfbPerGroup[0],
                           (const Word16*)groupedSfbOffset[0],
                           &psyOutElement->weightMsLrPeRatio);
  }

#endif /* (MAX_CHANNELS>1) */

  /*
    build output
  */
  for(ch=0;ch<channels;ch++) {
    
    if (sub(psyData[ch].blockSwitchingControl.windowSequence, SHORT_WINDOW) != 0)
      BuildInterface(psyData[ch].mdctSpectrum,
                     psyData[ch].mdctScale,
                     &psyData[ch].sfbThreshold,
                     &psyData[ch].sfbEnergy,
                     &psyData[ch].sfbSpreadedEnergy,
                     psyData[ch].sfbEnergySum,
                     psyData[ch].sfbEnergySumMS,
                     psyData[ch].blockSwitchingControl.windowSequence,
                     blockType2windowShape[psyData[ch].blockSwitchingControl.windowSequence],
                     hPsyConfLong->sfbCnt,
                     hPsyConfLong->sfbOffset,
                     maxSfbPerGroup[ch],
                     hPsyConfLong->sfbMinSnr,
                     psyData[ch].blockSwitchingControl.noOfGroups,
                     psyData[ch].blockSwitchingControl.groupLen,
                     &psyOutChannel[ch]);
    else
      BuildInterface(psyData[ch].mdctSpectrum,
                     psyData[ch].mdctScale,
                     &psyData[ch].sfbThreshold,
                     &psyData[ch].sfbEnergy,
                     &psyData[ch].sfbSpreadedEnergy,
                     psyData[ch].sfbEnergySum,
                     psyData[ch].sfbEnergySumMS,
                     SHORT_WINDOW,
                     SINE_WINDOW,
                     psyData[0].blockSwitchingControl.noOfGroups*hPsyConfShort->sfbCnt,
                     groupedSfbOffset[ch],
                     maxSfbPerGroup[ch],
                     groupedSfbMinSnr[ch],
                     psyData[ch].blockSwitchingControl.noOfGroups,
                     psyData[ch].blockSwitchingControl.groupLen,
                     &psyOutChannel[ch]);
  }

  return(0); /* no error */
}






/*****************************************************************************

    functionname: advancePsychLong
    description:  psychoacoustic for long blocks

*****************************************************************************/

static Word16 advancePsychLong(PSY_DATA* psyData,
                               TNS_DATA* tnsData,
                               PSY_CONFIGURATION_LONG *hPsyConfLong,
                               PSY_OUT_CHANNEL* psyOutChannel,
                               Word32 *pScratchTns,
                               const TNS_DATA* tnsData2,
                               const Word16 ch,
                               Word32 lambda,
                               Word16 verbose)
{
  Word16 i;
  Word16 normEnergyShift = shl(add(psyData->mdctScale,1), 1); /* in reference code, mdct spectrum must be multipied with 2, so +1 */
  Word32 clipEnergy = L_shr(hPsyConfLong->clipEnergy, normEnergyShift);

  /* low pass */
  for(i=hPsyConfLong->lowpassLine; i<FRAME_LEN_LONG; i++) {
    psyData->mdctSpectrum[i] = 0;                               
  }

  /* Calc sfb-bandwise mdct-energies for left and right channel */
  CalcBandEnergy( psyData->mdctSpectrum,
                  hPsyConfLong->sfbOffset,
                  hPsyConfLong->sfbActive,
                  psyData->sfbEnergy.sfbLong,
                  &psyData->sfbEnergySum.sfbLong);

  /*
    TNS
  */
  TnsDetect(tnsData,
            hPsyConfLong->tnsConf,
            pScratchTns,
            (const Word16*)hPsyConfLong->sfbOffset,
            psyData->mdctSpectrum,
            0,
            psyData->blockSwitchingControl.windowSequence,
            psyData->sfbEnergy.sfbLong,
            lambda,
            verbose);

  /*  TnsSync */
  
  if (sub(ch,1) == 0) {
    TnsSync(tnsData,
            tnsData2,
            hPsyConfLong->tnsConf,
            0,
            psyData->blockSwitchingControl.windowSequence);
  }

  TnsEncode(&psyOutChannel->tnsInfo,
            tnsData,
            hPsyConfLong->sfbCnt,
            hPsyConfLong->tnsConf,
            hPsyConfLong->lowpassLine,
            psyData->mdctSpectrum,
            0,
            psyData->blockSwitchingControl.windowSequence);

  /* first part of threshold calculation */
  for (i=0; i<hPsyConfLong->sfbCnt; i++) {
    Word16 ratio = GetMaskingRatio(psyData->mdctSpectrum,
                                   hPsyConfLong->sfbOffset[i],
                                   hPsyConfLong->sfbOffset[i+1],
                                   psyData->sfbEnergy.sfbLong[i],
                                   i);
    psyData->sfbThreshold.sfbLong[i] = fixmul_32x16b(psyData->sfbEnergy.sfbLong[i], ratio);
    psyData->sfbThreshold.sfbLong[i] = L_min(psyData->sfbThreshold.sfbLong[i], clipEnergy);
  }

  /* Calc sfb-bandwise mdct-energies for left and right channel again */
  
  if (tnsData->dataRaw.tnsLong.subBlockInfo.tnsActive!=0) {
    Word16 tnsStartBand = hPsyConfLong->tnsConf.tnsStartBand;                           
    CalcBandEnergy( psyData->mdctSpectrum,
                    hPsyConfLong->sfbOffset+tnsStartBand,
                    sub(hPsyConfLong->sfbActive, tnsStartBand),
                    psyData->sfbEnergy.sfbLong+tnsStartBand,
                    &psyData->sfbEnergySum.sfbLong);
    for (i=0; i<tnsStartBand; i++)
      psyData->sfbEnergySum.sfbLong = L_add(psyData->sfbEnergySum.sfbLong, psyData->sfbEnergy.sfbLong[i]);
  }


  /* spreading */
  SpreadingMax(hPsyConfLong->sfbCnt,
               hPsyConfLong->sfbMaskLowFactor,
               hPsyConfLong->sfbMaskHighFactor,
               psyData->sfbThreshold.sfbLong);

  /* threshold in quiet */
  for (i=0; i<hPsyConfLong->sfbCnt; i++)
    psyData->sfbThreshold.sfbLong[i] = L_max(psyData->sfbThreshold.sfbLong[i],
                                             L_shr(hPsyConfLong->sfbThresholdQuiet[i], normEnergyShift));

  /* preecho control */
  
  if (sub(psyData->blockSwitchingControl.windowSequence, STOP_WINDOW) == 0) {
    for (i=0; i<hPsyConfLong->sfbCnt;i++) {
      psyData->sfbThresholdnm1[i] = MAX_32;                             
    }
    psyData->mdctScalenm1 = 0;                                          
  }

  PreEchoControl( psyData->sfbThresholdnm1,
                  hPsyConfLong->sfbCnt,
                  hPsyConfLong->maxAllowedIncreaseFactor,
                  hPsyConfLong->minRemainingThresholdFactor,
                  psyData->sfbThreshold.sfbLong,
                  psyData->mdctScale,
                  psyData->mdctScalenm1);
  psyData->mdctScalenm1 = psyData->mdctScale;                           

  
  if (sub(psyData->blockSwitchingControl.windowSequence, START_WINDOW) == 0) {
    for (i=0; i<hPsyConfLong->sfbCnt; i++) {
      psyData->sfbThresholdnm1[i] = MAX_32;                             
    }
    psyData->mdctScalenm1 = 0;                                          
  }

  /* apply tns mult table on cb thresholds */
  ApplyTnsMultTableToRatios(hPsyConfLong->tnsConf.tnsRatioPatchLowestCb,
                            hPsyConfLong->tnsConf.tnsStartBand,
                            tnsData->dataRaw.tnsLong.subBlockInfo,
                            psyData->sfbThreshold.sfbLong);


  /* spreaded energy */
  for (i=0; i<hPsyConfLong->sfbCnt; i++) {
    psyData->sfbSpreadedEnergy.sfbLong[i] = psyData->sfbEnergy.sfbLong[i];      
  }
  SpreadingMax(hPsyConfLong->sfbCnt,
               hPsyConfLong->sfbMaskLowFactorSprEn, 
               hPsyConfLong->sfbMaskHighFactorSprEn,
               psyData->sfbSpreadedEnergy.sfbLong);

  return 0;
}


static Word16 advancePsychLongMS (PSY_DATA psyData[MAX_CHANNELS],
                                  const PSY_CONFIGURATION_LONG *hPsyConfLong)
{
  CalcBandEnergyMS(psyData[0].mdctSpectrum,
                   psyData[1].mdctSpectrum,
                   hPsyConfLong->sfbOffset,
                   hPsyConfLong->sfbActive,
                   psyData[0].sfbEnergyMS.sfbLong,
                   &psyData[0].sfbEnergySumMS.sfbLong,
                   psyData[1].sfbEnergyMS.sfbLong,
                   &psyData[1].sfbEnergySumMS.sfbLong);

  return 0;
}


/*****************************************************************************

    functionname: advancePsychShort
    description:  psychoacoustic for short blocks

*****************************************************************************/

static Word16 advancePsychShort(PSY_DATA* psyData,
                                TNS_DATA* tnsData,
                                const PSY_CONFIGURATION_SHORT *hPsyConfShort,
                                PSY_OUT_CHANNEL* psyOutChannel,
                                Word32 *pScratchTns,
                                const TNS_DATA *tnsData2,
                                const Word16 ch,
                                Word32 lambda,
                                Word16 verbose)
{
  Word16 w;
  Word16 normEnergyShift = shl(add(psyData->mdctScale,1), 1); /* in reference code, mdct spectrum must be multipied with 2, so +1 */
  Word32 clipEnergy = L_shr(hPsyConfShort->clipEnergy, normEnergyShift);
  Word16 wOffset = 0;                                                           

  for(w = 0; w < TRANS_FAC; w++) {
    Word16 i;

    /* low pass */
    for(i=hPsyConfShort->lowpassLine; i<FRAME_LEN_SHORT; i++){
      psyData->mdctSpectrum[i+wOffset] = 0;                                     
    }

    /* Calc sfb-bandwise mdct-energies for left and right channel */
    CalcBandEnergy( psyData->mdctSpectrum+wOffset,
                    hPsyConfShort->sfbOffset,
                    hPsyConfShort->sfbActive,
                    psyData->sfbEnergy.sfbShort[w],
                    &psyData->sfbEnergySum.sfbShort[w]);

    /*
       TNS
    */
    TnsDetect(tnsData,
              hPsyConfShort->tnsConf,
              pScratchTns,
              (const Word16*)hPsyConfShort->sfbOffset,
              psyData->mdctSpectrum+wOffset,
              w,
              psyData->blockSwitchingControl.windowSequence,
              psyData->sfbEnergy.sfbShort[w],
              lambda,
              verbose);

    /*  TnsSync */
    if (sub(ch,1) == 0) {
      TnsSync(tnsData,
              tnsData2,
              hPsyConfShort->tnsConf,
              w,
              psyData->blockSwitchingControl.windowSequence);
    }

    TnsEncode(&psyOutChannel->tnsInfo,
              tnsData,
              hPsyConfShort->sfbCnt,
              hPsyConfShort->tnsConf,
              hPsyConfShort->lowpassLine,
              psyData->mdctSpectrum+wOffset,
              w,
              psyData->blockSwitchingControl.windowSequence);

    /* first part of threshold calculation */
    for (i=0; i<hPsyConfShort->sfbCnt; i++) {
      Word16 ratio = GetMaskingRatio(psyData->mdctSpectrum+wOffset,
                                     hPsyConfShort->sfbOffset[i],
                                     hPsyConfShort->sfbOffset[i+1],
                                     psyData->sfbEnergy.sfbShort[w][i],
                                     i);
      psyData->sfbThreshold.sfbShort[w][i] = fixmul_32x16b(psyData->sfbEnergy.sfbShort[w][i], ratio);
      psyData->sfbThreshold.sfbShort[w][i] = L_min(psyData->sfbThreshold.sfbShort[w][i], clipEnergy);
    }

    /* Calc sfb-bandwise mdct-energies for left and right channel again */
    
    if (tnsData->dataRaw.tnsShort.subBlockInfo[w].tnsActive != 0) {
      Word16 tnsStartBand = hPsyConfShort->tnsConf.tnsStartBand;                           
      CalcBandEnergy( psyData->mdctSpectrum+wOffset,
                      hPsyConfShort->sfbOffset+tnsStartBand,
                      sub(hPsyConfShort->sfbActive, tnsStartBand),
                      psyData->sfbEnergy.sfbShort[w]+tnsStartBand,
                      &psyData->sfbEnergySum.sfbShort[w]);
      for (i=0; i<tnsStartBand; i++)
        psyData->sfbEnergySum.sfbShort[w] = L_add(psyData->sfbEnergySum.sfbShort[w],
                                                  psyData->sfbEnergy.sfbShort[w][i]);
    }

    /* spreading */
    SpreadingMax(hPsyConfShort->sfbCnt,
                 hPsyConfShort->sfbMaskLowFactor,
                 hPsyConfShort->sfbMaskHighFactor,
                 psyData->sfbThreshold.sfbShort[w]);


    /* threshold in quiet */
    for (i=0; i<hPsyConfShort->sfbCnt; i++)
      psyData->sfbThreshold.sfbShort[w][i] = L_max(psyData->sfbThreshold.sfbShort[w][i],
                                                   L_shr(hPsyConfShort->sfbThresholdQuiet[i], normEnergyShift));

    /* preecho */
    
    PreEchoControl( psyData->sfbThresholdnm1,
                    hPsyConfShort->sfbCnt,
                    hPsyConfShort->maxAllowedIncreaseFactor,
                    hPsyConfShort->minRemainingThresholdFactor,
                    psyData->sfbThreshold.sfbShort[w],
                    psyData->mdctScale,
                    w==0 ? psyData->mdctScalenm1 : psyData->mdctScale);

    /* apply tns mult table on cb thresholds */
    ApplyTnsMultTableToRatios( hPsyConfShort->tnsConf.tnsRatioPatchLowestCb,
                               hPsyConfShort->tnsConf.tnsStartBand,
                               tnsData->dataRaw.tnsShort.subBlockInfo[w],
                               psyData->sfbThreshold.sfbShort[w]);

    /* spreaded energy */
    for (i=0; i<hPsyConfShort->sfbCnt; i++) {
      psyData->sfbSpreadedEnergy.sfbShort[w][i] = psyData->sfbEnergy.sfbShort[w][i];    
    }
    SpreadingMax(hPsyConfShort->sfbCnt,
                 hPsyConfShort->sfbMaskLowFactorSprEn, 
                 hPsyConfShort->sfbMaskHighFactorSprEn,
                 psyData->sfbSpreadedEnergy.sfbShort[w]);

    wOffset = add(wOffset, FRAME_LEN_SHORT);
  } /* for TRANS_FAC */

  psyData->mdctScalenm1 = psyData->mdctScale;             

  return 0;
}


static Word16 advancePsychShortMS (PSY_DATA psyData[MAX_CHANNELS],
                                   const PSY_CONFIGURATION_SHORT *hPsyConfShort)
{
  Word16 w, wOffset;
  wOffset = 0;                                  
  for(w=0; w<TRANS_FAC; w++) {
    CalcBandEnergyMS(psyData[0].mdctSpectrum+wOffset,
                     psyData[1].mdctSpectrum+wOffset,
                     hPsyConfShort->sfbOffset,
                     hPsyConfShort->sfbActive,
                     psyData[0].sfbEnergyMS.sfbShort[w],
                     &psyData[0].sfbEnergySumMS.sfbShort[w],
                     psyData[1].sfbEnergyMS.sfbShort[w],
                     &psyData[1].sfbEnergySumMS.sfbShort[w]);
    wOffset = add(wOffset, FRAME_LEN_SHORT);
  }

  return 0;
}
