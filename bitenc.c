/*
   Bitstream encoder
 */
#include <stdio.h>
#include <stdlib.h>

#include "bitenc.h"
#include "bit_cnt.h"
#include "dyn_bits.h"
#include "qc_data.h"
#include "interface.h"
#include "count.h"


#define GetBitsAvail(hB) (hB->cntBits)

static const  Word16 globalGainOffset = 100;
static const  Word16 icsReservedBit   = 0;


/*****************************************************************************

    functionname: encodeSpectralData
    description:  encode spectral data
    returns:      none
    input:
    output:

*****************************************************************************/
static Word32 encodeSpectralData(Word16             *sfbOffset,
                                 SECTION_DATA       *sectionData,
                                 Word16             *quantSpectrum,
                                 HANDLE_BIT_BUF      hBitStream)
{
  Word16 i,sfb;
  Word16 dbgVal;

  dbgVal = GetBitsAvail(hBitStream);                                    

  for(i=0; i<sectionData->noOfSections; i++) {
    /*
       huffencode spectral data for this section
    */
    for(sfb=sectionData->sectionInfo[i].sfbStart;
        sfb<sectionData->sectionInfo[i].sfbStart+sectionData->sectionInfo[i].sfbCnt;
        sfb++) {
      codeValues(quantSpectrum+sfbOffset[sfb],
                 sub(sfbOffset[sfb+1],sfbOffset[sfb]),
                 sectionData->sectionInfo[i].codeBook,
                 hBitStream);
    }
  }

  return(sub(GetBitsAvail(hBitStream),dbgVal));
}

/*****************************************************************************

    functionname:encodeGlobalGain
    description: encodes Global Gain (common scale factor)
    returns:     none
    input:
    output:

*****************************************************************************/
static void encodeGlobalGain(Word16 transmittedGlobalGain,
                             HANDLE_BIT_BUF hBitStream)
{
  WriteBits(hBitStream, transmittedGlobalGain, 8);
}


/*****************************************************************************

    functionname:encodeIcsInfo
    description: encodes Ics Info
    returns:     none
    input:
    output:

*****************************************************************************/

static void encodeIcsInfo(Word16 blockType,
                          Word16 windowShape,
                          Word16 groupingMask,
                          SECTION_DATA *sectionData,
                          HANDLE_BIT_BUF  hBitStream)
{
  WriteBits(hBitStream,icsReservedBit,1);
  WriteBits(hBitStream,blockType,2);
  WriteBits(hBitStream,windowShape,1);

  
  switch(blockType){
    case LONG_WINDOW:
    case START_WINDOW:
    case STOP_WINDOW:
      WriteBits(hBitStream,sectionData->maxSfbPerGroup,6);

      /* No predictor data present */
      WriteBits(hBitStream, 0, 1);
      break;

    case SHORT_WINDOW:
      WriteBits(hBitStream,sectionData->maxSfbPerGroup,4);

      /*
      Write grouping bits
      */
      WriteBits(hBitStream,groupingMask,TRANS_FAC-1);
      break;
  }
}

/*****************************************************************************

    functionname: encodeSectionData
    description:  encode section data (common Huffman codebooks for adjacent
                  SFB's)
    returns:      none
    input:
    output:

*****************************************************************************/
static Word32 encodeSectionData(SECTION_DATA *sectionData,
                                HANDLE_BIT_BUF hBitStream)
{
  Word16 sectEscapeVal=0,sectLenBits=0;
  Word16 sectLen;
  Word16 i;
  Word16 dbgVal=GetBitsAvail(hBitStream);
    

  
  switch(sectionData->blockType)
  {
    case LONG_WINDOW:
    case START_WINDOW:
    case STOP_WINDOW:
      sectEscapeVal = SECT_ESC_VAL_LONG;                
      sectLenBits   = SECT_BITS_LONG;                   
      break;

    case SHORT_WINDOW:
      sectEscapeVal = SECT_ESC_VAL_SHORT;               
      sectLenBits   = SECT_BITS_SHORT;                  
      break;
  }

  for(i=0;i<sectionData->noOfSections;i++) {
    WriteBits(hBitStream,sectionData->sectionInfo[i].codeBook,4);
    sectLen = sectionData->sectionInfo[i].sfbCnt;       

    while(sub(sectLen, sectEscapeVal) >= 0) {
      
      WriteBits(hBitStream,sectEscapeVal,sectLenBits);
      sectLen = sub(sectLen, sectEscapeVal);
    }
    WriteBits(hBitStream,sectLen,sectLenBits);
  }
  return(sub(GetBitsAvail(hBitStream),dbgVal));
}

/*****************************************************************************

    functionname: encodeScaleFactorData
    description:  encode DPCM coded scale factors
    returns:      none
    input:
    output:

*****************************************************************************/
static Word32 encodeScaleFactorData(UWord16        *maxValueInSfb,
                                    SECTION_DATA   *sectionData,
                                    Word16         *scalefac,
                                    HANDLE_BIT_BUF  hBitStream,
                                    Word16          transmittedGlobalGain)
{
  Word16 i,j,lastValScf,lastValIs,lastValPns,deltaScf;
  Word16 initPns = 1;
  Word16 dbgVal = GetBitsAvail(hBitStream);
  

  if (sectionData->noOfSections > 0) {
    lastValScf = scalefac[sectionData->firstScf];
  } else {
    lastValScf = 0;
  }
  lastValIs=0;
  lastValPns=0;

  for(i=0;i<sectionData->noOfSections;i++){
    Word16 cb = sectionData->sectionInfo[i].codeBook;
    if (sub(cb, CODE_BOOK_ZERO_NO) != 0){
      Word16 is_is = (sub(cb, CODE_BOOK_14_NO) == 0 || sub(cb, CODE_BOOK_15_NO) == 0);
      Word16 is_pns = (sub(cb, CODE_BOOK_PNS_NO) == 0);
      for (j=sectionData->sectionInfo[i].sfbStart;
           j<add(sectionData->sectionInfo[i].sfbStart,sectionData->sectionInfo[i].sfbCnt);
           j++){
        
        if(maxValueInSfb[j] == 0 && !is_is && !is_pns) {
          deltaScf = 0;                                         
        }
        else {
          if (is_is) {
            deltaScf = sub(lastValIs, scalefac[j]);
            lastValIs = scalefac[j];
          } else if (is_pns) {
            if (initPns) {
              /* Align with FAAC: V = pnsScf - G_trans + 90 + 256 */
              /* Note: scalefac[j] for PNS bands is absolute pnsScf from sf_estim.c */
              Word16 lastpns = sub(transmittedGlobalGain, 90);
              Word16 v = add(sub(scalefac[j], lastpns), 256);
              WriteBits(hBitStream, v, 9);
              initPns = 0;
              lastValPns = scalefac[j];
              continue; /* Skip Huffman encoding for the first PNS sf */
            } else {
              /* Standard DPCM for subsequent PNS: current - last */
              deltaScf = sub(scalefac[j], lastValPns);
              lastValPns = scalefac[j];
            }
          } else {
            deltaScf = sub(lastValScf, scalefac[j]);
            lastValScf = scalefac[j];                             
          }
        }
        
        if(codeScalefactorDelta(deltaScf,hBitStream)){
          return(1);
        }
      }
    }

  }
  return(sub(GetBitsAvail(hBitStream),dbgVal));
}

/*****************************************************************************

    functionname:encodeMsInfo
    description: encodes MS-Stereo Info
    returns:     none
    input:
    output:

*****************************************************************************/
static void encodeMSInfo(Word16          sfbCnt,
                         Word16          grpSfb,
                         Word16          maxSfb,
                         Word16          msDigest,
                         Word16         *jsFlags,
                         HANDLE_BIT_BUF  hBitStream)
{
  Word16 sfb, sfbOff;

  
  switch(msDigest)
  {
    case MS_NONE:
      WriteBits(hBitStream,SI_MS_MASK_NONE,2);
      break;

    case MS_ALL:
      WriteBits(hBitStream,SI_MS_MASK_ALL,2);
      break;

    case MS_SOME:
      WriteBits(hBitStream,SI_MS_MASK_SOME,2);
      for(sfbOff = 0; sfbOff < sfbCnt; sfbOff+=grpSfb) {
        for(sfb=0; sfb<maxSfb; sfb++) {
           
          if(jsFlags[sfbOff+sfb] & MS_ON) {
            WriteBits(hBitStream,1,1);
          }
          else{
            WriteBits(hBitStream,0,1);
          }
        }
      }
      break;
  }

}

/*****************************************************************************

    functionname: encodeTnsData
    description:  encode TNS data (filter order, coeffs, ..)
    returns:      none
    input:
    output:

*****************************************************************************/
static void encodeTnsData(TNS_INFO tnsInfo,
                          Word16 blockType,
                          HANDLE_BIT_BUF hBitStream) {
  Word16 i,k;
  Flag tnsPresent;
  Word16 numOfWindows;
  Word16 coefBits;
  Flag isShort;

    
  if (sub(blockType,2) == 0) {
    isShort = 1;
    numOfWindows = TRANS_FAC;
  }
  else {
    isShort = 0;
    numOfWindows = 1;
  }

  tnsPresent=0;                                                 
  for (i=0; i<numOfWindows; i++) {
    
    if (tnsInfo.tnsActive[i]) {
      tnsPresent=1;                                             
    }
  }
  
  if (tnsPresent==0) {
    WriteBits(hBitStream,0,1);
  }
  else{ /* there is data to be written*/
    WriteBits(hBitStream,1,1); /*data_present */
    for (i=0; i<numOfWindows; i++) {
      
      WriteBits(hBitStream,tnsInfo.tnsActive[i],(isShort?1:2));
      
      if (tnsInfo.tnsActive[i]) {
        
        WriteBits(hBitStream,(sub(tnsInfo.coefRes[i],4)==0?1:0),1);
        
        WriteBits(hBitStream,tnsInfo.length[i],(isShort?4:6));
        
        WriteBits(hBitStream,tnsInfo.order[i],(isShort?3:5));
        
        if (tnsInfo.order[i]){
          WriteBits(hBitStream, FILTER_DIRECTION, 1);
          
          if(sub(tnsInfo.coefRes[i], 4) == 0) {
            coefBits = 3;                                               
            for(k=0; k<tnsInfo.order[i]; k++) {
               
              if (sub(tnsInfo.coef[i*TNS_MAX_ORDER_SHORT+k], 3) > 0 ||
                  sub(tnsInfo.coef[i*TNS_MAX_ORDER_SHORT+k], -4) < 0) {
                coefBits = 4;                                           
                break;
              }
            }
          }
          else {
            coefBits = 2;                                               
            for(k=0; k<tnsInfo.order[i]; k++) {
               
              if (sub(tnsInfo.coef[i*TNS_MAX_ORDER_SHORT+k], 1) > 0 ||
                  sub(tnsInfo.coef[i*TNS_MAX_ORDER_SHORT+k], -2) < 0) {
                coefBits = 3;                                           
                break;
              }
            }
          }
          WriteBits(hBitStream,sub(tnsInfo.coefRes[i], coefBits),1); /*coef_compres*/
          for (k=0; k<tnsInfo.order[i]; k++ ) {
            static const Word16 rmask[] = {0,1,3,7,15};
            
            WriteBits(hBitStream,tnsInfo.coef[i*TNS_MAX_ORDER_SHORT+k] & rmask[coefBits],coefBits);
          }
        }
      }
    }
  }

}

/*****************************************************************************

    functionname: encodeGainControlData
    description:  unsupported
    returns:      none
    input:
    output:

*****************************************************************************/
static void encodeGainControlData(HANDLE_BIT_BUF hBitStream)
{
  WriteBits(hBitStream,0,1);
}

/*****************************************************************************

    functionname: encodePulseData
    description:  not supported yet (dummy)
    returns:      none
    input:
    output:

*****************************************************************************/
static void encodePulseData(HANDLE_BIT_BUF hBitStream)
{
  WriteBits(hBitStream,0,1);
}


/*****************************************************************************

    functionname: WriteIndividualChannelStream
    description:  management of write process of individual channel stream
    returns:      none
    input:
    output:

*****************************************************************************/
static void
writeIndividualChannelStream(Flag   commonWindow,
                             Word16 mdctScale,
                             Word16 windowShape,
                             Word16 groupingMask,
                             Word16 *sfbOffset,
                             Word16 scf[],
                             UWord16 *maxValueInSfb,
                             Word16 globalGain,
                             Word16 quantSpec[],
                             SECTION_DATA *sectionData,
                             HANDLE_BIT_BUF hBitStream,
                             TNS_INFO tnsInfo)
{
  Word16 logNorm;
  Word16 transmittedGlobalGain;

  logNorm = sub(LOG_NORM_PCM, add(mdctScale,1));

  {
    Word16 firstScfVal = 0;
    if (sectionData->noOfSections > 0) {
      /* If no regular scf was found, dyn_bits.c set firstScf=0 and lastValScf=0.
         We use firstScfVal=0 in that case to avoid using PNS absolute values. */
      Word16 cb = sectionData->sectionInfo[0].codeBook; /* Approximate check */
      /* Note: We rely on the fix in dyn_bits.c where firstScf is only set for regular bands.
         If firstScf is 0, we check if the first section is actually regular. */
      firstScfVal = scf[sectionData->firstScf];
      
      /* If the band at firstScf is actually PNS, don't use it for globalGain! */
      if (sub(cb, CODE_BOOK_PNS_NO) == 0 || sub(cb, CODE_BOOK_ZERO_NO) == 0) {
        if (sectionData->firstScf == 0) firstScfVal = 0;
      }
    }

    transmittedGlobalGain = add(sub(globalGain, firstScfVal), sub(globalGainOffset, shl(logNorm, 2)));
  }

  /* Clip to 8-bit IndividualChannelStream() IndividualChannelStream() IndividualChannelStream() IndividualChannelStream() IndividualChannelStream() IndividualChannelStream() IndividualChannelStream() IndividualChannelStream() IndividualChannelStream() IndividualChannelStream() IndividualChannelStream() IndividualChannelStream() IndividualChannelStream() IndividualChannelStream() IndividualChannelStream() global_gain range [0, 255] */
  if (transmittedGlobalGain < 0) transmittedGlobalGain = 0;
  if (transmittedGlobalGain > 255) transmittedGlobalGain = 255;
  
  encodeGlobalGain(transmittedGlobalGain, hBitStream);

  
  if(!commonWindow) {
    encodeIcsInfo(sectionData->blockType, windowShape, groupingMask, sectionData, hBitStream);
  }

  encodeSectionData(sectionData, hBitStream);

  encodeScaleFactorData(maxValueInSfb,
                        sectionData,
                        scf,
                        hBitStream,
                        transmittedGlobalGain);

  encodePulseData(hBitStream);

  encodeTnsData(tnsInfo, sectionData->blockType, hBitStream);

  encodeGainControlData(hBitStream);

  encodeSpectralData(sfbOffset,
                     sectionData,
                     quantSpec,
                     hBitStream);

}

/*****************************************************************************

    functionname: writeSingleChannelElement
    description:  write single channel element to bitstream
    returns:      none
    input:
    output:

*****************************************************************************/
static Word16 writeSingleChannelElement(Word16 instanceTag,
                                        Word16 *sfbOffset,
                                        QC_OUT_CHANNEL* qcOutChannel,
                                        HANDLE_BIT_BUF hBitStream,
                                        TNS_INFO tnsInfo)
{
  WriteBits(hBitStream,ID_SCE,3);
  WriteBits(hBitStream,instanceTag,4);
  writeIndividualChannelStream(0,
                               qcOutChannel->mdctScale,
                               qcOutChannel->windowShape,
                               qcOutChannel->groupingMask,
                               sfbOffset,
                               qcOutChannel->scf,
                               qcOutChannel->maxValueInSfb,
                               qcOutChannel->globalGain,
                               qcOutChannel->quantSpec,
                               &(qcOutChannel->sectionData),
                               hBitStream,
                               tnsInfo
                               );
  return(0);
}



/*****************************************************************************

    functionname: writeChannelPairElement
    description:
    returns:      none
    input:
    output:

*****************************************************************************/
static Word16 writeChannelPairElement(Word16 instanceTag,
                                      Word16 msDigest,
                                      Word16 msFlags[MAX_GROUPED_SFB],
                                      Word16 *sfbOffset[2],
                                      QC_OUT_CHANNEL qcOutChannel[2],
                                      HANDLE_BIT_BUF hBitStream,
                                      TNS_INFO tnsInfo[2])
{
  WriteBits(hBitStream,ID_CPE,3);
  WriteBits(hBitStream,instanceTag,4);
  WriteBits(hBitStream,1,1); /* common window */

  encodeIcsInfo(qcOutChannel[0].sectionData.blockType,
                qcOutChannel[0].windowShape,
                qcOutChannel[0].groupingMask,
                &(qcOutChannel[0].sectionData),
                hBitStream);

  encodeMSInfo(qcOutChannel[0].sectionData.sfbCnt,
               qcOutChannel[0].sectionData.sfbPerGroup,
               qcOutChannel[0].sectionData.maxSfbPerGroup,
               msDigest,
               msFlags,
               hBitStream);

  writeIndividualChannelStream(1,
                               qcOutChannel[0].mdctScale,
                               qcOutChannel[0].windowShape,
                               qcOutChannel[0].groupingMask,
                               sfbOffset[0],
                               qcOutChannel[0].scf,
                               qcOutChannel[0].maxValueInSfb,
                               qcOutChannel[0].globalGain,
                               qcOutChannel[0].quantSpec,
                               &(qcOutChannel[0].sectionData),
                               hBitStream,
                               tnsInfo[0]);

  writeIndividualChannelStream(1,
                               qcOutChannel[1].mdctScale,
                               qcOutChannel[1].windowShape,
                               qcOutChannel[1].groupingMask,
                               sfbOffset[1],
                               qcOutChannel[1].scf,
                               qcOutChannel[1].maxValueInSfb,
                               qcOutChannel[1].globalGain,
                               qcOutChannel[1].quantSpec,
                               &(qcOutChannel[1].sectionData),
                               hBitStream,
                               tnsInfo[1]);

  return(0);
}



/*****************************************************************************

    functionname: writeFillElement
    description:  write fill elements to bitstream
    returns:      none
    input:
    output:

*****************************************************************************/
static void writeFillElement( const UWord8 *ancBytes,
                              Word16 totFillBits,
                              HANDLE_BIT_BUF hBitStream)
{
  Word16 i;
  Word16 cnt,esc_count;

  /*
    Write fill Element(s):
    amount of a fill element can be 7+X*8 Bits, X element of [0..270]
  */
    
  while(sub(totFillBits,(3+4)) >= 0) {
    cnt = S_min( shr(sub(totFillBits,(3+4)),3), ((1<<4)-1));

    WriteBits(hBitStream,ID_FIL,3);
    WriteBits(hBitStream,cnt,4);

    totFillBits = sub(totFillBits, (3+4));

    
    if (sub(cnt,(1<<4)-1) == 0) {

      esc_count = S_min( sub(shr(totFillBits,3), ((1<<4)-1)), (1<<8)-1);
      WriteBits(hBitStream,esc_count,8);
      totFillBits = sub(totFillBits, 8);
      cnt = add(cnt, sub(esc_count,1));
    }

    for(i=0;i<cnt;i++) {
      
      if(ancBytes)
        WriteBits(hBitStream, *ancBytes++,8);
      else
        WriteBits(hBitStream,0,8);
      totFillBits = sub(totFillBits, 8);
    }
  }
}

/*****************************************************************************

    functionname: WriteBitStream
    description:  main function of write process
    returns:
    input:
    output:

*****************************************************************************/
Word16 WriteBitstream (HANDLE_BIT_BUF hBitStream,
                       ELEMENT_INFO elInfo,
                       QC_OUT *qcOut,
                       PSY_OUT *psyOut,
                       Word16 *globUsedBits,
                       const UWord8 *ancBytes
                       ) /* returns error code */
{
  Word16 bitMarkUp;
  Word16 elementUsedBits;
  Word16 frameBits=0;
  

  /*   struct bitbuffer bsWriteCopy; */

  bitMarkUp = GetBitsAvail(hBitStream);                         

  *globUsedBits=0;                                              

  {

    Word16 *sfbOffset[2];
    TNS_INFO tnsInfo[2];
    elementUsedBits = 0;                                        

    switch (elInfo.elType) {

      case ID_SCE:      /* single channel */
        sfbOffset[0] = psyOut->psyOutChannel[elInfo.ChannelIndex[0]].sfbOffsets;
        tnsInfo[0] = psyOut->psyOutChannel[elInfo.ChannelIndex[0]].tnsInfo;

        writeSingleChannelElement(elInfo.instanceTag,
                                  sfbOffset[0],
                                  &qcOut->qcChannel[elInfo.ChannelIndex[0]],
                                  hBitStream,
                                  tnsInfo[0]);
        break;

      case ID_CPE:     /* channel pair */
        {
          Word16 msDigest;
          Word16 *msFlags = psyOut->psyOutElement.toolsInfo.msMask;
          msDigest = psyOut->psyOutElement.toolsInfo.msDigest;                       
          sfbOffset[0] =
            psyOut->psyOutChannel[elInfo.ChannelIndex[0]].sfbOffsets;
          sfbOffset[1] =
            psyOut->psyOutChannel[elInfo.ChannelIndex[1]].sfbOffsets;

          tnsInfo[0]=
            psyOut->psyOutChannel[elInfo.ChannelIndex[0]].tnsInfo;
          tnsInfo[1]=
            psyOut->psyOutChannel[elInfo.ChannelIndex[1]].tnsInfo;
          writeChannelPairElement(elInfo.instanceTag,
                                  msDigest,
                                  msFlags,
                                  sfbOffset,
                                  &qcOut->qcChannel[elInfo.ChannelIndex[0]],
                                  hBitStream,
                                  tnsInfo);
        }
        break;

      default:
        return(1);

      }   /* switch */

    elementUsedBits = sub(elementUsedBits, bitMarkUp);
    bitMarkUp = GetBitsAvail(hBitStream);
    frameBits = add(frameBits, add(elementUsedBits, bitMarkUp));

  }

  /*
    ancillary data
  */
  writeFillElement(ancBytes,
                   qcOut->totAncBitsUsed, 
                   hBitStream);
  

  writeFillElement(NULL,
                   qcOut->totFillBits, 
                   hBitStream);

  WriteBits(hBitStream,ID_END,3);

  /* byte alignement */

  WriteBits(hBitStream,0, sub(8, (hBitStream->cntBits & 7)) & 7);        
  
  *globUsedBits = sub(*globUsedBits, bitMarkUp);
  bitMarkUp = GetBitsAvail(hBitStream);                                 
  *globUsedBits = add(*globUsedBits, bitMarkUp);
  frameBits = add(frameBits, *globUsedBits);

  
  if (sub(frameBits, add(add(qcOut->totStaticBitsUsed+qcOut->totDynBitsUsed, qcOut->totAncBitsUsed),
                      add(qcOut->totFillBits,qcOut->alignBits))) != 0) {
    return(-1);
  }
  return(0);
}