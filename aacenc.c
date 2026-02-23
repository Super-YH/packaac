/*
   aac coder functions
 */
#include <stdlib.h>
#include <string.h>
#include <assert.h>

#include "aacenc.h"
#include "bitenc.h"

#include "psy_configuration.h"
#include "psy_main.h"
#include "qc_main.h"
#include "psy_main.h"
#include "channel_map.h"
#include "stprepro.h"
#include "lookahead.h"
#include "count.h"

#define GetBitsAvail(hB) ((hB)->cntBits)


struct AAC_ENCODER {

  AACENC_CONFIG config;     /* Word16 size: 8 */

  ELEMENT_INFO elInfo;      /* Word16 size: 4 */

  QC_STATE qcKernel;        /* Word16 size: 6 + 5(PADDING) + 7(ELEMENT_BITS) + 54(ADJ_THR_STATE) = 72 */
  QC_OUT   qcOut;           /* Word16 size: MAX_CHANNELS*920(QC_OUT_CHANNEL) + 5(QC_OUT_ELEMENT) + 7 = 932 / 1852 */

  PSY_OUT    psyOut;        /* Word16 size: MAX_CHANNELS*186 + 2 = 188 / 374 */
  PSY_KERNEL psyKernel;     /* Word16 size:  2587 / 4491 */

  struct BITSTREAMENCODER_INIT bseInit; /* Word16 size: 6 */
#ifndef MONO_ONLY
  struct STEREO_PREPRO stereoPrePro;    /* Word16 size: 32 */
#endif
  struct BIT_BUF  bitStream;            /* Word16 size: 8 */
  HANDLE_BIT_BUF  hBitStream;
  Word16 lastSyncedBandwidth;
  Word16 bandwidthHoldCounter;

  LOOKAHEAD_STATE lookahead;

}; /* Word16 size: 3809 / 6851 */


static struct AAC_ENCODER aacEncoder;



/*-----------------------------------------------------------------------------

functionname: AacInitDefaultConfig
description:  gives reasonable default configuration
returns:      ---

------------------------------------------------------------------------------*/
void AacInitDefaultConfig(AACENC_CONFIG *config)
{
  /* make the pre initialization of the structs flexible */
  memset(config, 0, sizeof(AACENC_CONFIG));

  /* default configurations */
  config->bitRate         = 128000;                     
  config->bandWidth       = 0;                          
  config->tnsMode         = 3;                          
  config->verbose         = 0;
  config->errorDiffusion   = 1;
  config->pnsLevel         = 5;  /* default: moderate PNS */
}

/*---------------------------------------------------------------------------

functionname: AacEncOpen
description:  allocate and initialize a new encoder instance
returns:      0 if success

---------------------------------------------------------------------------*/

Word16  AacEncOpen(  struct AAC_ENCODER**     phAacEnc,        /* pointer to an encoder handle, initialized on return */
                     const  AACENC_CONFIG     config           /* pre-initialized config struct */
                     )
{
  Word16 error = 0;
  Word16 profile = 1;
  ELEMENT_INFO *elInfo = NULL;
  struct AAC_ENCODER *hAacEnc ;
   
    
  hAacEnc = &aacEncoder;

  
  if (phAacEnc==0) {
    error=1;                                    
  }

  
  if (!error) {
    /* sanity checks on config structure */
     
     
     
      
    
    error = (&config == 0            || phAacEnc == 0             ||
             sub(config.nChannelsIn, 1) < 0  || sub(config.nChannelsIn, MAX_CHANNELS) > 0  ||
             sub(config.nChannelsOut, 1) < 0 || sub(config.nChannelsOut, MAX_CHANNELS) > 0 ||
             (config.bitRate!=0 && (L_sub(ffr_divideWord32(config.bitRate, config.nChannelsOut), 8000) < 0      ||
                                    L_sub(ffr_divideWord32(config.bitRate, config.nChannelsOut), 576000) > 0)));
  }

  /* check sample rate */
  
  if (!error) {
    
    switch (config.sampleRate) {
      case 16000: case 22050: case 24000:
      case 32000: case 44100: case 48000:
        break;
      default:
        error = 1;                              
        break;
    }
  }

  /* check if bit rate is not too high for sample rate */
  
  if (!error) {
    if (L_sub(config.bitRate, (ffr_Integer_Mult(config.sampleRate, ffr_Integer_Mult16x16(12,config.nChannelsOut)))) > 0) {
      error=1;                                          
    }
  }

    
  
  if (!error) {
    hAacEnc->config = config;
    hAacEnc->lastSyncedBandwidth = config.bandWidth;                             
    hAacEnc->bandwidthHoldCounter = 0;                                           
  }

  
  if (!error) {
    error = InitElementInfo (config.nChannelsOut,
                             &hAacEnc->elInfo);
  }
  
  if (!error) {
    elInfo = &hAacEnc->elInfo;
  }


  /* allocate the Psy aud Psy Out structure */
  
  if (!error) {
    error = (PsyNew(&hAacEnc->psyKernel, elInfo->nChannelsInEl) ||
             PsyOutNew(&hAacEnc->psyOut));
  }
  
  if (!error) {

    error = psyMainInit(&hAacEnc->psyKernel,
                        config.sampleRate,
                        config.bitRate,
                        elInfo->nChannelsInEl,
                        config.tnsMode,
                        hAacEnc->config.bandWidth);
  }


  /* allocate the Q&C Out structure */
  
  if (!error) {
    error = QCOutNew(&hAacEnc->qcOut,
                     elInfo->nChannelsInEl);
  }

  /* allocate the Q&C kernel */
  
  if (!error) {
    error = QCNew(&hAacEnc->qcKernel);
  }
  
  if (!error) {
    struct QC_INIT qcInit;

    /*qcInit.channelMapping = &hAacEnc->channelMapping;*/
    qcInit.elInfo = &hAacEnc->elInfo;

    qcInit.maxBits = (Word16) ffr_Integer_Mult16x16(6144, elInfo->nChannelsInEl);
    qcInit.bitRes = qcInit.maxBits;                                             
    qcInit.averageBits = (Word16) ffr_divideWord32(ffr_Integer_Mult(config.bitRate, FRAME_LEN_LONG), config.sampleRate);

    qcInit.padding.paddingRest = config.sampleRate;                             

    qcInit.meanPe = (Word16) ffr_divideWord32(ffr_Integer_Mult16x16(10 * FRAME_LEN_LONG, hAacEnc->config.bandWidth),
                                              L_shr(config.sampleRate,1));
    
    qcInit.maxBitFac = (Word16) ffr_divideWord32(ffr_Integer_Mult(100, (ffr_Integer_Mult16x16(6144-744, elInfo->nChannelsInEl))),
                                                 qcInit.averageBits?qcInit.averageBits:1);

    qcInit.bitrate = config.bitRate;                                            
    qcInit.lambda = config.lambda;                                              
    qcInit.noIntensityStereo = config.noIntensityStereo;
    qcInit.sampleRate = config.sampleRate;
    qcInit.errorDiffusion = config.errorDiffusion;
    qcInit.pnsLevel = config.pnsLevel;
    hAacEnc->qcKernel.verbose = config.verbose;
    hAacEnc->qcKernel.noIntensityStereo = config.noIntensityStereo;
    hAacEnc->qcKernel.errorDiffusion = config.errorDiffusion;
    hAacEnc->qcKernel.pnsLevel = config.pnsLevel;

    error = QCInit(&hAacEnc->qcKernel, &qcInit);
    LookaheadInit(&hAacEnc->lookahead);
  }

  /* init bitstream encoder */
  
  if (!error) {
    hAacEnc->bseInit.nChannels   = elInfo->nChannelsInEl;                         
    hAacEnc->bseInit.bitrate     = config.bitRate;                                
    hAacEnc->bseInit.sampleRate  = config.sampleRate;                             
    hAacEnc->bseInit.profile     = profile;                                       
  }

#ifndef MONO_ONLY
  
  if (!error) {
      
    if (sub(elInfo->elType, ID_CPE) == 0 &&
        (L_sub(config.sampleRate, 24000) <= 0 &&
         L_sub(L_shl(ffr_divideWord32(config.bitRate,elInfo->nChannelsInEl),1), 60000) < 0)) {
      Word16 scfUsedRatio = (Word16) ffr_divideWord32(ffr_Integer_Mult16x16(hAacEnc->psyKernel.psyConfLong.sfbActive, 100),
                                                      hAacEnc->psyKernel.psyConfLong.sfbCnt);

      error = InitStereoPreProcessing(&(hAacEnc->stereoPrePro),
                                      elInfo->nChannelsInEl, 
                                      config.bitRate, 
                                      config.sampleRate,
                                      scfUsedRatio);
    }
  }
#endif

  
  if (error) {
    AacEncClose(hAacEnc);
    hAacEnc=0;
  }

  *phAacEnc = hAacEnc;

  return error;
}


Word16 AacEncEncode(struct AAC_ENCODER *aacEnc, /*!< an encoder handle */
                    Word16 *timeSignal,         /*!< BLOCKSIZE*nChannels audio samples, interleaved */
                    const UWord8 *ancBytes,     /*!< pointer to ancillary data bytes */
                    Word16 *numAncBytes,       /*!< number of ancillary Data Bytes */
                    UWord8 *outBytes,           /*!< pointer to output buffer (must be 6144/8*MAX_CHANNELS bytes large) */
                    Word32 *numOutBytes         /*!< number of bytes in output buffer after processing */
                    )
{
  ELEMENT_INFO *elInfo = &aacEnc->elInfo;
  Word16 i;
  Word16 globUsedBits;
  Word16 ancDataBytes, ancDataBytesLeft;
  
  ancDataBytes = ancDataBytesLeft = *numAncBytes;                        

  aacEnc->hBitStream = CreateBitBuffer(&aacEnc->bitStream, outBytes, 6144*MAX_CHANNELS/8);

  /* Energy and Attack look-ahead analysis */
  LookaheadProcess(&aacEnc->lookahead, timeSignal, elInfo->nChannelsInEl, elInfo->nChannelsInEl);
  for (i=0; i<elInfo->nChannelsInEl; i++) {
    aacEnc->qcKernel.lookaheadData[i] = aacEnc->lookahead.data[i];
  }

#ifndef MONO_ONLY
  /* advance psychoacoustic */
  
  if (sub(elInfo->elType, ID_CPE) == 0) {
      ApplyStereoPreProcess(&aacEnc->stereoPrePro,
                            MAX_CHANNELS,
                            elInfo,
                            timeSignal,
                            FRAME_LEN_LONG);
  }
#endif

  psyMain(elInfo->nChannelsInEl,    
          elInfo,
          timeSignal,
          &aacEnc->psyKernel.psyData[elInfo->ChannelIndex[0]],
          &aacEnc->psyKernel.tnsData[elInfo->ChannelIndex[0]],
          &aacEnc->psyKernel.psyConfLong,
          &aacEnc->psyKernel.psyConfShort,
          &aacEnc->psyOut.psyOutChannel[elInfo->ChannelIndex[0]],
          &aacEnc->psyOut.psyOutElement,
          aacEnc->psyKernel.pScratchTns,
          aacEnc->qcKernel.lambda,
          aacEnc->qcKernel.verbose);

  AdjustBitrate(&aacEnc->qcKernel,
                aacEnc->config.bitRate,
                aacEnc->config.sampleRate);
    
  QCMain(&aacEnc->qcKernel,
         elInfo->nChannelsInEl,
         &aacEnc->qcKernel.elementBits,
         &aacEnc->qcKernel.adjThr.adjThrStateElem,
         &aacEnc->psyOut.psyOutChannel[elInfo->ChannelIndex[0]],
         &aacEnc->psyOut.psyOutElement,
         &aacEnc->qcOut.qcChannel[elInfo->ChannelIndex[0]],
         &aacEnc->qcOut.qcElement,
         S_min(ancDataBytesLeft,ancDataBytes),
         aacEnc->qcKernel.lookaheadData);

#ifndef MONO_ONLY
  UpdateStereoPreProcess(&aacEnc->psyOut.psyOutChannel[elInfo->ChannelIndex[0]],
                         &aacEnc->qcOut.qcElement,
                         &aacEnc->stereoPrePro,
                         aacEnc->psyOut.psyOutElement.weightMsLrPeRatio);
#endif

  ancDataBytesLeft = sub(ancDataBytesLeft, ancDataBytes);

  FinalizeBitConsumption(&aacEnc->qcKernel,
                         &aacEnc->qcOut);

  WriteBitstream(aacEnc->hBitStream,
                 *elInfo,
                 &aacEnc->qcOut,
                 &aacEnc->psyOut,
                 &globUsedBits,
                 ancBytes);

  updateBitres(&aacEnc->qcKernel,
               &aacEnc->qcOut);

  /* write out the bitstream */
  *numOutBytes = shr(GetBitsAvail(aacEnc->hBitStream), 3);

  /* assert this frame is not too large */
  assert(*numOutBytes*8 <= 6144*elInfo->nChannelsInEl);

  return 0;
}

void AacEncUpdateBandwidth(struct AAC_ENCODER *hAacEnc, Word32 newBandwidth)
{
  
  if (hAacEnc != NULL) {
    Word16 currBw = hAacEnc->config.bandWidth;
    Word16 targetBw = (Word16)newBandwidth;
    Word16 diff = abs_s(sub(targetBw, currBw));
    Word16 limitedTarget = targetBw;

    /*
      Smooth core bandwidth updates to prevent frame-wise psychoacoustic remap
      thrashing. This improves AAC-LC/SBR transition stability at low bitrate.
    */
     sub(1, 1);
    if (hAacEnc->bandwidthHoldCounter > 0) {
      hAacEnc->bandwidthHoldCounter = sub(hAacEnc->bandwidthHoldCounter, 1);      
      return;
    }

    /* deadband: ignore tiny fluctuations */
     sub(1, 1);
    if (diff < 120) {
      return;
    }

    /* slew-rate limit to avoid large one-frame jumps in low bitrate use-cases */
     sub(1, 1);
    if (diff > 900) {
      if (targetBw > currBw) {
        limitedTarget = add(currBw, 900);                                          
      } else {
        limitedTarget = sub(currBw, 900);                                          
      }
    }

    if (limitedTarget != hAacEnc->config.bandWidth) {
      hAacEnc->config.bandWidth = limitedTarget;                                   
      hAacEnc->lastSyncedBandwidth = limitedTarget;                                
      hAacEnc->bandwidthHoldCounter = 4;                                           
      
      /* Re-initialize long and short psych parameter mappings to respect the new bandwidth */
      InitPsyConfigurationLong(ffr_divideWord32(hAacEnc->config.bitRate, hAacEnc->elInfo.nChannelsInEl),
                               hAacEnc->config.sampleRate,
                               limitedTarget,
                               &hAacEnc->psyKernel.psyConfLong);

      InitPsyConfigurationShort(ffr_divideWord32(hAacEnc->config.bitRate, hAacEnc->elInfo.nChannelsInEl),
                                hAacEnc->config.sampleRate,
                                limitedTarget,
                                &hAacEnc->psyKernel.psyConfShort);
    }
  }
}


/*---------------------------------------------------------------------------

functionname:AacEncClose
description: deallocate an encoder instance

---------------------------------------------------------------------------*/

void AacEncClose (struct AAC_ENCODER* hAacEnc)
{
  if (hAacEnc) {  
    QCDelete(&hAacEnc->qcKernel);

    QCOutDelete(&hAacEnc->qcOut);

    PsyDelete(&hAacEnc->psyKernel);

    PsyOutDelete(&hAacEnc->psyOut);

    DeleteBitBuffer(&hAacEnc->hBitStream);

    hAacEnc=0;
  }
}
