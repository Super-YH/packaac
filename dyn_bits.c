/*
   Noiseless coder module
 */
#include <stdlib.h>
#include <limits.h>
#include "aac_ram.h"
#include "dyn_bits.h"
#include "bit_cnt.h"
#include "psy_const.h"
#include "count.h"




static Word16
calcSideInfoBits(Word16 sfbCnt,
                 Word16 blockType)
{
  Word16 seg_len_bits;
  Word16 escape_val;
  Word16 sideInfoBits, tmp;

    
  if (sub(blockType, SHORT_WINDOW) == 0) {
    seg_len_bits = 3;
    escape_val = 7;
  }
  else {
    seg_len_bits = 5;
    escape_val = 31;
  }

  sideInfoBits = CODE_BOOK_BITS;        
  tmp = sfbCnt;                         

  
  while (tmp >= 0) {
    sideInfoBits = add(sideInfoBits, seg_len_bits);
    tmp = sub(tmp, escape_val);
  }

  return (sideInfoBits);
}



/*
  count bits using all possible tables
*/

static void
buildBitLookUp(const Word16 *quantSpectrum,
               const Word16 maxSfb,
               const Word16 *sfbOffset,
               const UWord16 *sfbMax,
               Word16 bitLookUp[MAX_SFB_LONG][CODE_BOOK_ESC_NDX + 1],
               SECTION_INFO * sectionInfo)
{
  Word16 i;

  for (i=0; i<maxSfb; i++) {
    Word16 sfbWidth, maxVal;

    sectionInfo[i].sfbCnt = 1;                                  
    sectionInfo[i].sfbStart = i;                                
    sectionInfo[i].sectionBits = INVALID_BITCOUNT;              
    sectionInfo[i].codeBook = -1;                               
    sfbWidth = sub(sfbOffset[i + 1], sfbOffset[i]);             
    maxVal = sfbMax[i];                                         
    bitCount(quantSpectrum + sfbOffset[i], sfbWidth, maxVal, bitLookUp[i]);
  }
}

/*
  essential helper functions
*/

static Word16
findBestBook(const Word16 *bc, Word16 *book)
{
  Word16 minBits, j;
  minBits = INVALID_BITCOUNT;                                   

  for (j=0; j<=CODE_BOOK_ESC_NDX; j++) {
    
    if (sub(bc[j], minBits) < 0) {
      minBits = bc[j];                                          
      *book = j;                                                
    }
  }
  return (minBits);
}

static void
mergeBitLookUp(Word16 *bc1, const Word16 *bc2)
{
  Word16 j;

  for (j=0; j<=CODE_BOOK_ESC_NDX; j++) {
    bc1[j] = S_min(add(bc1[j], bc2[j]), INVALID_BITCOUNT);
  }
}

static void
AAC_TrellisSectioning(SECTION_INFO * sectionInfo,
                      Word16 bitLookUp[MAX_SFB_LONG][CODE_BOOK_ESC_NDX + 1],
                      const Word16 maxSfb,
                      const Word16 *sideInfoTab,
                      const Word16 blockType)
{
  Word16 i, cb, prev_cb;
  Word32 cost[MAX_SFB_LONG][CODE_BOOK_ESC_NDX + 1];
  Word16 path[MAX_SFB_LONG][CODE_BOOK_ESC_NDX + 1];
  Word16 seg_len_bits;
  
  
  if (sub(blockType, SHORT_WINDOW) == 0) {
    seg_len_bits = 3;                                           
  } else {
    seg_len_bits = 5;                                           
  }
  
  for (cb = 0; cb <= CODE_BOOK_ESC_NDX; cb++) {
    
    if (sub(bitLookUp[0][cb], INVALID_BITCOUNT) >= 0) {
      cost[0][cb] = 1000000;                                    
    } else {
      cost[0][cb] = bitLookUp[0][cb];                           
    }
    path[0][cb] = cb;                                           
  }
  
  for (i = 1; i < maxSfb; i++) {
    for (cb = 0; cb <= CODE_BOOK_ESC_NDX; cb++) {
      Word32 min_cost;
      Word16 best_prev;
      
      min_cost = 1000000;                                       
      best_prev = 0;                                            
      
      
      if (sub(bitLookUp[i][cb], INVALID_BITCOUNT) >= 0) {
        cost[i][cb] = 1000000;                                  
        continue;
      }
      
      for (prev_cb = 0; prev_cb <= CODE_BOOK_ESC_NDX; prev_cb++) {
        Word32 c = cost[i-1][prev_cb];                          
        
         L_sub(1,1);
        if (c >= 1000000) continue;
        
        
        if (sub(cb, prev_cb) != 0) {
          c = L_add(c, seg_len_bits);
        }
        
         L_sub(1,1);
        if (c < min_cost) {
          min_cost = c;                                         
          best_prev = prev_cb;                                  
        }
      }
      
      cost[i][cb] = L_add(min_cost, bitLookUp[i][cb]);          
      path[i][cb] = best_prev;                                  
    }
  }
  
  {
    Word32 min_cost = 1000000;                                  
    Word16 best_cb = 0;                                         
    Word16 start;
    
    for (cb = 0; cb <= CODE_BOOK_ESC_NDX; cb++) {
       L_sub(1,1);
      if (cost[maxSfb-1][cb] < min_cost) {
        min_cost = cost[maxSfb-1][cb];                          
        best_cb = cb;                                           
      }
    }
    
    for (i = sub(maxSfb, 1); i >= 0; i--) {
      sectionInfo[i].codeBook = best_cb;                        
      best_cb = path[i][best_cb];                               
    }
    
    start = 0;                                                  
    
    while (sub(start, maxSfb) < 0) {
      Word16 end = add(start, 1);
      sectionInfo[start].sfbCnt = 1;                            
      
       
      while (sub(end, maxSfb) < 0 && sub(sectionInfo[end].codeBook, sectionInfo[start].codeBook) == 0) {
        sectionInfo[start].sfbCnt = add(sectionInfo[start].sfbCnt, 1);
        mergeBitLookUp(bitLookUp[start], bitLookUp[end]);
        end = add(end, 1);
      }
      
      sectionInfo[start].sectionBits = add(bitLookUp[start][sectionInfo[start].codeBook], sideInfoTab[sectionInfo[start].sfbCnt]);
      
      for (i = add(start, 1); i < end; i++) {
        sectionInfo[i].sfbStart = sectionInfo[start].sfbStart;  
      }
      start = end;                                              
    }
  }
}

/*
  count bits used by the noiseless coder
*/
static void
noiselessCounter(SECTION_DATA *sectionData,
                 Word16 mergeGainLookUp[MAX_SFB_LONG],
                 Word16 bitLookUp[MAX_SFB_LONG][CODE_BOOK_ESC_NDX + 1],
                 const Word16 *quantSpectrum,
                 const UWord16 *maxValueInSfb,
                 const Word16 *sfbOffset,
                 const Word32 blockType,
                 const Word16 ch,
                 const Word16 *isMask,
                 const Word16 *pnsMask)
{
  Word16 grpNdx, i;
  Word16 *sideInfoTab = NULL;
  SECTION_INFO *sectionInfo;

  /*
    use appropriate side info table
  */

  
  switch (blockType)
  {
    case LONG_WINDOW:
    case START_WINDOW:
    case STOP_WINDOW:
      sideInfoTab = sideInfoTabLong;
      break;
    case SHORT_WINDOW:
      sideInfoTab = sideInfoTabShort;
      break;
  }


  sectionData->noOfSections = 0;                                        
  sectionData->huffmanBits = 0;                                         
  sectionData->sideInfoBits = 0;                                        

  
  if (sectionData->maxSfbPerGroup == 0)
    return;

  /*
    loop trough groups
  */
  for (grpNdx=0; grpNdx<sectionData->sfbCnt; grpNdx+=sectionData->sfbPerGroup) {

    sectionInfo = sectionData->sectionInfo + sectionData->noOfSections;

    buildBitLookUp(quantSpectrum,
                   sectionData->maxSfbPerGroup,
                   sfbOffset + grpNdx,
                   maxValueInSfb + grpNdx,
                   bitLookUp,
                   sectionInfo);

    /* For IS bands: mark as zero codebook for trellis (no spectral bits).
       They will get proper IS codebooks assigned after sectioning. */
    if (ch == 1 && isMask) {
      for (i = 0; i < sectionData->maxSfbPerGroup; i++) {
        if (isMask[grpNdx + i]) {
          Word16 cb;
          for (cb = 0; cb <= CODE_BOOK_ESC_NDX; cb++) {
            bitLookUp[i][cb] = INVALID_BITCOUNT;
          }
          bitLookUp[i][CODE_BOOK_ZERO_NDX] = 0;
        }
      }
    }

    /* For PNS bands: also mark as codebook 0 for trellis; they get CB_PNS_NO after. */
    if (pnsMask) {
      for (i = 0; i < sectionData->maxSfbPerGroup; i++) {
        if (pnsMask[grpNdx + i]) {
          Word16 cb;
          for (cb = 0; cb <= CODE_BOOK_ESC_NDX; cb++) {
            bitLookUp[i][cb] = INVALID_BITCOUNT;
          }
          bitLookUp[i][CODE_BOOK_ZERO_NDX] = 0;
        }
      }
    }

    /*
       Trellis Based RDO Sectioning
    */
    AAC_TrellisSectioning(sectionInfo, bitLookUp, sectionData->maxSfbPerGroup, sideInfoTab, blockType);


    /*
       Post-trellis: Re-section to split IS/PNS/non-IS boundaries and assign correct codebooks.
    */
    if ((ch == 1 && isMask) || pnsMask) {
      /* Re-do sectioning from scratch for this group, respecting IS/PNS boundaries */
      SECTION_INFO tempSections[MAX_GROUPED_SFB];
      Word16 tempBitLookUp[MAX_GROUPED_SFB][CODE_BOOK_ESC_NDX + 1];
      Word16 numTemp = 0;
      Word16 pos = 0;

      /* Rebuild bitLookUp for non-IS/non-PNS bands */
      buildBitLookUp(quantSpectrum,
                     sectionData->maxSfbPerGroup,
                     sfbOffset + grpNdx,
                     maxValueInSfb + grpNdx,
                     tempBitLookUp,
                     tempSections);

      while (pos < sectionData->maxSfbPerGroup) {
        Word16 isIS  = (ch == 1 && isMask  && isMask[grpNdx + pos])  ? 1 : 0;
        Word16 isPNS = (pnsMask && pnsMask[grpNdx + pos]) ? 1 : 0;

        if (isIS) {
          /* IS band: each IS band is its own section */
          tempSections[numTemp].sfbStart = pos;
          tempSections[numTemp].sfbCnt = 1;
          tempSections[numTemp].codeBook = isMask[grpNdx + pos]; /* 14 or 15 */
          tempSections[numTemp].sectionBits = sideInfoTab[1]; /* side info only, 0 spectral bits */
          numTemp++;
          pos++;
        } else if (isPNS) {
          /* PNS band: group consecutive PNS bands into one section */
          Word16 start = pos;
          Word16 end = pos + 1;
          while (end < sectionData->maxSfbPerGroup && pnsMask && pnsMask[grpNdx + end]) {
            end++;
          }
          tempSections[numTemp].sfbStart = start;
          tempSections[numTemp].sfbCnt = sub(end, start);
          tempSections[numTemp].codeBook = CODE_BOOK_PNS_NO; /* 13 */
          tempSections[numTemp].sectionBits = sideInfoTab[tempSections[numTemp].sfbCnt]; /* side info only */
          numTemp++;
          pos = end;
        } else {
          /* Normal band: gather consecutive non-IS/non-PNS bands */
          Word16 start = pos;
          Word16 end = pos + 1;
          findBestBook(tempBitLookUp[start], &tempSections[numTemp].codeBook);
          tempSections[numTemp].sfbStart = start;
          tempSections[numTemp].sfbCnt = 1;

          while (end < sectionData->maxSfbPerGroup) {
            Word16 endIS  = (ch == 1 && isMask  && isMask[grpNdx + end])  ? 1 : 0;
            Word16 endPNS = (pnsMask && pnsMask[grpNdx + end]) ? 1 : 0;
            Word16 nextBook = 0;
            if (endIS || endPNS) break;
            findBestBook(tempBitLookUp[end], &nextBook);
            if (nextBook == tempSections[numTemp].codeBook) {
              tempSections[numTemp].sfbCnt++;
              mergeBitLookUp(tempBitLookUp[start], tempBitLookUp[end]);
              end++;
            } else {
              break;
            }
          }
          tempSections[numTemp].sectionBits = add(tempBitLookUp[start][tempSections[numTemp].codeBook],
                                                   sideInfoTab[tempSections[numTemp].sfbCnt]);
          numTemp++;
          pos = end;
        }
      }

      /* Copy resectioned data back to sectionInfo */
      for (i = 0; i < numTemp; i++) {
        sectionInfo[i] = tempSections[i];
      }

      /* Fix sfbStarts to be group-relative indices then compute output */
      for (i = 0; i < numTemp; i++) {
        sectionInfo[i].sfbStart = add(sectionInfo[i].sfbStart, grpNdx);

        if (sectionInfo[i].codeBook == CODE_BOOK_14_NO || sectionInfo[i].codeBook == CODE_BOOK_15_NO ||
            sectionInfo[i].codeBook == CODE_BOOK_PNS_NO) {
          /* IS/PNS sections: no huffman bits, only side info */
          sectionData->sideInfoBits = add(sectionData->sideInfoBits, sideInfoTab[sectionInfo[i].sfbCnt]);
        } else {
          sectionData->huffmanBits = add(sectionData->huffmanBits,
                                         sub(sectionInfo[i].sectionBits, sideInfoTab[sectionInfo[i].sfbCnt]));
          sectionData->sideInfoBits = add(sectionData->sideInfoBits, sideInfoTab[sectionInfo[i].sfbCnt]);
        }
        sectionData->sectionInfo[sectionData->noOfSections] = sectionInfo[i];             memop16(4);
        sectionData->noOfSections = add(sectionData->noOfSections, 1);
      }
    } else {
      /*
         Normal (non-IS/non-PNS) path: compress output, calculate total huff and side bits
      */
      for (i=0; i<sectionData->maxSfbPerGroup; i+=sectionInfo[i].sfbCnt) {
        findBestBook(bitLookUp[i], &(sectionInfo[i].codeBook));
        sectionInfo[i].sfbStart = add(sectionInfo[i].sfbStart, grpNdx);

        sectionData->huffmanBits = add(sectionData->huffmanBits,
                                       sub(sectionInfo[i].sectionBits, sideInfoTab[sectionInfo[i].sfbCnt]));
        sectionData->sideInfoBits = add(sectionData->sideInfoBits, sideInfoTab[sectionInfo[i].sfbCnt]);
        sectionData->sectionInfo[sectionData->noOfSections] = sectionInfo[i];             memop16(4);
        sectionData->noOfSections = add(sectionData->noOfSections, 1);
      }
    }
  }
}


/*******************************************************************************

     functionname: scfCount
     returns     : ---
     description : count bits used by scalefactors.

********************************************************************************/
static void scfCount(const Word16 *scalefacGain,
                     const UWord16 *maxValueInSfb,
                     SECTION_DATA * sectionData)

{
  /* counter */
  Word16 i = 0; /* section counter */
  Word16 j = 0; /* sfb counter */
  Word16 k = 0; /* current section auxiliary counter */
  Word16 m = 0; /* other section auxiliary counter */
  Word16 n = 0; /* other sfb auxiliary counter */

  /* further variables */
  Word16 lastValScf     = 0;
  Word16 lastValIs      = 0;
  Word16 deltaScf       = 0;
  Flag found            = 0;
  Word16 scfSkipCounter = 0;
  Word16 isSkipCounter  = 0;

      
     

  sectionData->scalefacBits = 0;                                

  
  if (scalefacGain == NULL) {
    return;
  }

  lastValScf = 0;                                               
  lastValIs = 0;
  sectionData->firstScf = -1;                                   

  for (i=0; i<sectionData->noOfSections; i++) {
    Word16 cb = sectionData->sectionInfo[i].codeBook;
    if (sub(cb, CODE_BOOK_ZERO_NO) != 0 &&
        sub(cb, CODE_BOOK_PNS_NO) != 0 &&
        sub(cb, CODE_BOOK_14_NO) != 0 &&
        sub(cb, CODE_BOOK_15_NO) != 0) {
      sectionData->firstScf = sectionData->sectionInfo[i].sfbStart;     
      lastValScf = scalefacGain[sectionData->firstScf];                 
      break;
    }
  }

  if (sectionData->firstScf == -1) {
    sectionData->firstScf = 0;
    lastValScf = 0;
  }

  for (i=0; i<sectionData->noOfSections; i++) {
     
    Word16 cb = sectionData->sectionInfo[i].codeBook;
    if (sub(cb, CODE_BOOK_ZERO_NO) != 0
        && sub(cb, CODE_BOOK_PNS_NO) != 0) {
      Word16 is_is = (sub(cb, CODE_BOOK_14_NO) == 0 || sub(cb, CODE_BOOK_15_NO) == 0);
      for (j = sectionData->sectionInfo[i].sfbStart;
           j < add(sectionData->sectionInfo[i].sfbStart, sectionData->sectionInfo[i].sfbCnt);
           j++) {
        /* check if we can repeat the last value to save bits */
        
        if (maxValueInSfb[j] == 0 && !is_is) {
          found = 0;                                                    
          
          if (scfSkipCounter == 0) {
            /* end of section */
            
            if (sub(j, sub(add(sectionData->sectionInfo[i].sfbStart, sectionData->sectionInfo[i].sfbCnt), 1)) == 0) {
              found = 0;                                                
            }
            else {
              for (k = add(j,1); k < add(sectionData->sectionInfo[i].sfbStart, sectionData->sectionInfo[i].sfbCnt); k++) {
                
                if (maxValueInSfb[k] != 0) {
                  found = 1;                                            
                  
                  if ( sub(abs(sub(scalefacGain[k], lastValScf)), CODE_BOOK_SCF_LAV) < 0) {
                    /* save bits */
                    deltaScf = 0;                                       
                  }
                  else {
                    /* do not save bits */
                    deltaScf = sub(lastValScf, scalefacGain[j]);
                    lastValScf = scalefacGain[j];                       
                    scfSkipCounter = 0;                                 
                  }
                  break;
                }
                /* count scalefactor skip */
                scfSkipCounter = add(scfSkipCounter, 1);
              }
            }

            /* search for the next maxValueInSfb[] != 0 in all other sections */
            for (m = add(i,1); (m < sectionData->noOfSections) && (found == 0); m++) {
               
              if (sub(sectionData->sectionInfo[m].codeBook, CODE_BOOK_ZERO_NO) != 0 &&
                  sub(sectionData->sectionInfo[m].codeBook, CODE_BOOK_PNS_NO) != 0) {
                for (n = sectionData->sectionInfo[m].sfbStart;
                     n < add(sectionData->sectionInfo[m].sfbStart, sectionData->sectionInfo[m].sfbCnt);
                     n++) {
                  
                  if (maxValueInSfb[n] != 0) {
                    found = 1;                                          
                    
                    if ( sub(abs(sub(scalefacGain[n], lastValScf)), CODE_BOOK_SCF_LAV) < 0) {
                      deltaScf = 0;                                     
                    }
                    else {
                      deltaScf = sub(lastValScf, scalefacGain[j]);
                      lastValScf = scalefacGain[j];                     
                      scfSkipCounter = 0;                               
                    }
                    break;
                  }
                  /* count scalefactor skip */
                  scfSkipCounter = add(scfSkipCounter, 1);
                }
              }
            }

            
            if (found == 0) {
              deltaScf = 0;                                             
              scfSkipCounter = 0;                                       
            }
          }
          else {
            deltaScf = 0;                                               
            scfSkipCounter = sub(scfSkipCounter, 1);
          }
        }
        else {
          if (is_is) {
            deltaScf = sub(lastValIs, scalefacGain[j]);
            lastValIs = scalefacGain[j];
          } else {
            deltaScf = sub(lastValScf, scalefacGain[j]);
            lastValScf = scalefacGain[j];                                 
          }
        }
        sectionData->scalefacBits = add(sectionData->scalefacBits, bitCountScalefactorDelta(deltaScf));
      }
    }
  }
}


typedef Word16 (*lookUpTable)[CODE_BOOK_ESC_NDX + 1];


Word16
dynBitCount(const Word16  *quantSpectrum,
            const UWord16 *maxValueInSfb,
            const Word16  *scalefac,
            const Word16   blockType,
            const Word16   sfbCnt,
            const Word16   maxSfbPerGroup,
            const Word16   sfbPerGroup,
            const Word16  *sfbOffset,
            SECTION_DATA  *sectionData,
            const Word16 ch,
            const Word16 *isMask,
            const Word16 *pnsMask)
{
  sectionData->blockType      = blockType;                      
  sectionData->sfbCnt         = sfbCnt;                         
  sectionData->sfbPerGroup    = sfbPerGroup;                    
  sectionData->noOfGroups     = ffr_Short_Div(sfbCnt, sfbPerGroup);
  sectionData->maxSfbPerGroup = maxSfbPerGroup;                 

  noiselessCounter(sectionData,
                   sectionData->mergeGainLookUp,
                   (lookUpTable)sectionData->bitLookUp,
                   quantSpectrum,
                   maxValueInSfb,
                   sfbOffset,
                   blockType,
                   ch,
                   isMask,
                   pnsMask);

  scfCount(scalefac,
           maxValueInSfb,
           sectionData);

  /* Add PNS scalefactor bit cost:
     First PNS sf: 9 bits absolute (FAAC: diff + 256, 9-bit code).
     Subsequent PNS sfs: standard DPCM (same as regular scf).
     We estimate this as 9 bits per PNS band (conservative).
     The actual encoding in bitenc.c follows FAAC's writesf(). */
  if (pnsMask) {
    Word16 sfbOffs, sfb2;
    Word16 initPns = 1;
    Word16 lastPns = 0; /* last PNS sf value used for DPCM */
    for (sfbOffs = 0; sfbOffs < sfbCnt; sfbOffs += sfbPerGroup) {
      for (sfb2 = 0; sfb2 < maxSfbPerGroup; sfb2++) {
        Word16 idx = sfbOffs + sfb2;
        if (pnsMask[idx]) {
          Word16 pnsBits;
          if (initPns) {
            pnsBits = 9; /* first PNS sf: 9-bit absolute value */
            initPns = 0;
            lastPns = scalefac[idx];
          } else {
            Word16 diff = sub(scalefac[idx], lastPns);
            pnsBits = bitCountScalefactorDelta(diff);
            lastPns = scalefac[idx];
          }
          sectionData->scalefacBits = add(sectionData->scalefacBits, pnsBits);
        }
      }
    }
  }

  return (add(add(sectionData->huffmanBits,
                  sectionData->sideInfoBits),
                  sectionData->scalefacBits));
}


Word16 RecalcSectionInfo(SECTION_DATA  *sectionData,
                         const UWord16 *maxValueInSfb,
                         const Word16  *scalefac,
                         const Word16   blockType)
{
  Word16 i;
  sectionData->huffmanBits = 0;                                 
  sectionData->sideInfoBits = 0;                                

  for (i=0; i<sectionData->noOfSections; i++) {
    Word16 siBits;
    sectionData->huffmanBits = add(sectionData->huffmanBits, sectionData->sectionInfo[i].sectionBits);
     
    if (sub(blockType, SHORT_WINDOW) != 0)
      siBits = sideInfoTabLong[sectionData->sectionInfo[i].sfbCnt];
    else
      siBits = sideInfoTabShort[sectionData->sectionInfo[i].sfbCnt];

    sectionData->sectionInfo[i].sectionBits = add(sectionData->sectionInfo[i].sectionBits, siBits);
    sectionData->sideInfoBits = add(sectionData->sideInfoBits, siBits);
  }

  scfCount(scalefac,
           maxValueInSfb,
           sectionData);

  return (sectionData->huffmanBits +
          sectionData->sideInfoBits +
          sectionData->scalefacBits);
}


Word16
BCInit(void)
{
  Word16 i;

  for (i=0; i<=MAX_SFB_LONG; i++)
    sideInfoTabLong[i] = calcSideInfoBits(i, LONG_WINDOW);
  for (i = 0; i <= MAX_SFB_SHORT; i++)
    sideInfoTabShort[i] = calcSideInfoBits(i, SHORT_WINDOW);

  return (0);
}
