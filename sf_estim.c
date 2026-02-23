/*
   Scale factor estimation
 */
#ifdef WIN32
#include <memory.h>
#else
#include <stdlib.h>
#endif
#include <limits.h>
#include <stdio.h>
#include <string.h>
#include "sf_estim.h"
#include "quantize.h"
#include "bit_cnt.h"
#include "aac_rom.h"
#include "count.h"
#include <math.h>



static const Word16 MAX_SCF_DELTA = 60;

/*
  constants reference in comments 

  C0 = 6.75f;
  C1 = -69.33295f;   -16/3*log(MAX_QUANT+0.5-logCon)/log(2) 
  C2 = 4.0f;
  C3 = 2.66666666f;

  PE_C1 = 3.0f;        log(8.0)/log(2) 
  PE_C2 = 1.3219281f;  log(2.5)/log(2) 
  PE_C3 = 0.5593573f;  1-C2/C1 

*/

#define FF_SQRT_BITS                    7
#define FF_SQRT_TABLE_SIZE              (1<<FF_SQRT_BITS - 1<<(FF_SQRT_BITS-2))

/* calculates sqrt(x)/256 */
static Word32 formfac_sqrt(Word32 x)
{
  Word32 y;
  Word16 preshift, postshift;

  
  if (x==0) return 0;
  preshift  = sub(ffr_norm32(x), INT_BITS-1-FF_SQRT_BITS);
  postshift = shr(preshift, 1);
  preshift  = shl(postshift, 1);
  postshift = add(postshift, 8); /* sqrt/256 */
  y = L_shl(x, preshift);        /* now 1/4 <= y < 1 */
  y = formfac_sqrttable[y-32];
  y = L_shr(y, postshift);

  return y;
}


static void
CalcFormFactorChannel(Word16 *logSfbFormFactor,
                      Word16 *sfbNRelevantLines,
                      Word16 *logSfbEnergy,
                      PSY_OUT_CHANNEL *psyOutChan)
{
  Word16 i, j;
  Word16 sfbOffs, sfb;

  for (sfbOffs=0; sfbOffs<psyOutChan->sfbCnt; sfbOffs+=psyOutChan->sfbPerGroup){
    for (sfb=0; sfb<psyOutChan->maxSfbPerGroup; sfb++) {
      i = sfbOffs+sfb;
      
      
      if (L_sub(psyOutChan->sfbEnergy[i], psyOutChan->sfbThreshold[i]) > 0) {
        Word32 accu, avgFormFactor,iSfbWidth;
        accu = sub(psyOutChan->sfbOffsets[i+1], psyOutChan->sfbOffsets[i]);
        accu = ffr_div32_32( 1, accu );
        iSfbWidth = ffr_sqrt((Word32)accu, INT_BITS);         
        accu = 0;                                                                       
        /* calc sum of sqrt(spec) */
        for (j=psyOutChan->sfbOffsets[i]; j<psyOutChan->sfbOffsets[i+1]; j++) {
           accu = L_add(accu, formfac_sqrt(L_abs(psyOutChan->mdctSpectrum[j])));
        }
        logSfbFormFactor[i] = ffr_iLog4(accu);
        logSfbEnergy[i] = ffr_iLog4(psyOutChan->sfbEnergy[i]);
        avgFormFactor = fixmul(ffr_sqrt(psyOutChan->sfbEnergy[i],INT_BITS), iSfbWidth);
        avgFormFactor = L_shr(ffr_sqrt((Word32)avgFormFactor,INT_BITS), 8);
        /* result is multiplied by 4 */
        sfbNRelevantLines[i] = extract_l(ffr_divideWord32(accu, L_shr(avgFormFactor,2)));
      }
      else {
        /* set number of lines to zero */
        sfbNRelevantLines[i] = 0;                                                       
      }
    }
  }

}

static Word16 improveScf(Word32 *spec, 
                         Word16  sfbWidth, 
                         Word32  thresh, 
                         Word16  scf,
                         Word16  minScf,
                         Word32 *dist, 
                         Word16 *minScfCalculated)
{
  Word16 cnt;
  Word32 sfbDist;
  Word16 scfBest;
  Word32 thresh125 = L_add(thresh, L_shr(thresh,2));

  scfBest = scf;                                                       
   
  /* calc real distortion */
  sfbDist = calcSfbDist(spec, sfbWidth, scf);
  *minScfCalculated = scf;                                             

  
  if (L_sub(sfbDist, thresh125) > 0) {
    Word16 scfEstimated;
    Word32 sfbDistBest;
    scfEstimated = scf;                                               
    sfbDistBest = sfbDist;                                            

    cnt = 0;                                                          
    while ((L_sub(sfbDist, thresh125)) > 0 && (cnt < 3)) {
       
      scf = add(scf, 1);
      sfbDist = calcSfbDist(spec, sfbWidth, scf);
      
      if (L_sub(sfbDist, sfbDistBest) < 0) {
        scfBest = scf;                                              
        sfbDistBest = sfbDist;                                      
      }
      cnt = add(cnt, 1);
    }
    cnt = 0;                                                          
    scf = scfEstimated;                                               
    sfbDist = sfbDistBest;                                            
    while ((L_sub(sfbDist, thresh125) > 0) && (cnt < 1) && (sub(scf,minScf) > 0)) {
        
      scf = sub(scf, 1);
      sfbDist = calcSfbDist(spec, sfbWidth, scf);
      
      if (L_sub(sfbDist, sfbDistBest) < 0) {
        scfBest = scf;                                              
        sfbDistBest = sfbDist;                                      
      }
      *minScfCalculated = scf;                                       
      cnt = add(cnt, 1);
    }
    *dist = sfbDistBest;                                              
  }
  else {
    Word32 sfbDistBest; 
    Word32 sfbDistAllowed;
    Word32 thresh08 = fixmul(0x66666666, thresh);
    sfbDistBest = sfbDist;                                            
     
    if (L_sub(sfbDist, thresh08) < 0)
      sfbDistAllowed = sfbDist;
    else
      sfbDistAllowed = thresh08;
    for (cnt=0; cnt<3; cnt++) {
      scf = add(scf, 1);
      sfbDist = calcSfbDist(spec, sfbWidth, scf);
      
      if (L_sub(fixmul(0x66666666,sfbDist), sfbDistAllowed) < 0) {
        *minScfCalculated = add(scfBest, 1);
        scfBest = scf;                                              
        sfbDistBest = sfbDist;                                      
      }
    }
    *dist = sfbDistBest;                                              
  }

  /* return best scalefactor */
  return scfBest;
}

static Word16 countSingleScfBits(Word16 scf, Word16 scfLeft, Word16 scfRight)
{
  Word16 scfBits;

  scfBits = add(bitCountScalefactorDelta(sub(scfLeft, scf)),
                bitCountScalefactorDelta(sub(scf, scfRight)));

  return scfBits;
}

static Word16 calcSingleSpecPe(Word16 scf, Word16 sfbConstPePart, Word16 nLines)
{
  Word16 specPe;
  Word16 ldRatio;
  Word16 scf3;

  ldRatio = shl(sfbConstPePart,3); /*  (sfbConstPePart -0.375*scf)*8 */
  scf3 = add(add(scf, scf), scf);
  ldRatio = sub(ldRatio, scf3);
  
  
  if (sub(ldRatio, 8*3) < 0) {
    /* 21 : 2*8*PE_C2, 2*PE_C3 ~ 1*/ 
    ldRatio = shr(add(ldRatio, 21), 1);
  }
  specPe = extract_l(L_mult(nLines, ldRatio));
  specPe = mult(specPe, 0x059a);

  return specPe;
}



static Word16 countScfBitsDiff(Word16 *scfOld, Word16 *scfNew, 
                               Word16 sfbCnt, Word16 startSfb, Word16 stopSfb)
{
  Word16 scfBitsDiff;
  Word16 sfb, sfbLast;
  Word16 sfbPrev, sfbNext;

  scfBitsDiff = 0;                                                      
  sfb = 0;                                                              

  /* search for first relevant sfb */
  sfbLast = startSfb;                                                   
  while (sub(sfbLast, stopSfb) < 0 && sub(scfOld[sfbLast], SHRT_MIN) == 0) {
     
    sfbLast = add(sfbLast, 1);
  }
  /* search for previous relevant sfb and count diff */
  sfbPrev = sub(startSfb, 1);
  while ((sfbPrev>=0) && sub(scfOld[sfbPrev], SHRT_MIN) == 0) {
     
    sfbPrev = sub(sfbPrev, 1);
  }
  
  if (sfbPrev>=0) {
    scfBitsDiff = add(scfBitsDiff,
                      sub(bitCountScalefactorDelta(sub(scfNew[sfbPrev], scfNew[sfbLast])),
                          bitCountScalefactorDelta(sub(scfOld[sfbPrev], scfOld[sfbLast]))));
  }
  /* now loop through all sfbs and count diffs of relevant sfbs */
  for (sfb=sfbLast+1; sfb<stopSfb; sfb++) {
    
    if (sub(scfOld[sfb], SHRT_MIN) != 0) {
      scfBitsDiff = add(scfBitsDiff,
                        sub(bitCountScalefactorDelta(sub(scfNew[sfbLast], scfNew[sfb])),
                            bitCountScalefactorDelta(sub(scfOld[sfbLast], scfOld[sfb]))));
      sfbLast = sfb;                                                    
    }
  }
  /* search for next relevant sfb and count diff */
  sfbNext = stopSfb;                                                    
  while (sub(sfbNext, sfbCnt) < 0 && sub(scfOld[sfbNext], SHRT_MIN) == 0) {
     
    sfbNext = add(sfbNext, 1);
  }
  
  if (sub(sfbNext, sfbCnt) < 0)
    scfBitsDiff = add(scfBitsDiff,
                      sub(bitCountScalefactorDelta(sub(scfNew[sfbLast], scfNew[sfbNext])),
                      bitCountScalefactorDelta(sub(scfOld[sfbLast], scfOld[sfbNext]))));

  return scfBitsDiff;
}

static Word16 calcSpecPeDiff(Word16 *scfOld,
                             Word16 *scfNew,
                             Word16 *sfbConstPePart,
                             Word16 *logSfbEnergy,
                             Word16 *logSfbFormFactor,
                             Word16 *sfbNRelevantLines,
                             Word16 startSfb, 
                             Word16 stopSfb)
{
  Word16 specPeDiff;
  Word16 sfb;

  specPeDiff = 0;                                                       

  /* loop through all sfbs and count pe difference */
  for (sfb=startSfb; sfb<stopSfb; sfb++) {

    
    if (sub(scfOld[sfb],SHRT_MIN) != 0) {
      Word16 ldRatioOld, ldRatioNew;
      Word16 scf3;

      
      if (sub(sfbConstPePart[sfb], MIN_16) == 0) {
        sfbConstPePart[sfb] = shr(add(sub(logSfbEnergy[sfb], 
                                          logSfbFormFactor[sfb]), 11-8*4+3), 2);
      }


      ldRatioOld = shl(sfbConstPePart[sfb], 3);
      scf3 = add(add(scfOld[sfb], scfOld[sfb]), scfOld[sfb]);
      ldRatioOld = sub(ldRatioOld, scf3);
      ldRatioNew = shl(sfbConstPePart[sfb], 3);
      scf3 = add(add(scfNew[sfb], scfNew[sfb]), scfNew[sfb]);
      ldRatioNew = sub(ldRatioNew, scf3);

      
      if (sub(ldRatioOld, 8*3) < 0) {
        /* 21 : 2*8*PE_C2, 2*PE_C3 ~ 1*/
        ldRatioOld = shr(add(ldRatioOld, 21), 1);
      }

      
      if (sub(ldRatioNew, 8*3) < 0) {
        /* 21 : 2*8*PE_C2, 2*PE_C3 ~ 1*/
        ldRatioNew = shr(add(ldRatioNew, 21), 1);
      }

      specPeDiff = add(specPeDiff,
                       extract_l(L_mult(sfbNRelevantLines[sfb], sub(ldRatioNew, ldRatioOld))));
    }
  }

  specPeDiff = mult(specPeDiff, 0x059a);

  return specPeDiff;
}



static void assimilateSingleScf(PSY_OUT_CHANNEL *psyOutChan,
                                Word16 *scf, 
                                Word16 *minScf,
                                Word32 *sfbDist, 
                                Word16 *sfbConstPePart,
                                Word16 *logSfbEnergy,
                                Word16 *logSfbFormFactor,
                                Word16 *sfbNRelevantLines,
                                Word16 *minScfCalculated,
                                Flag    restartOnSuccess)
{
  Word16 sfbLast, sfbAct, sfbNext;
  Word16 scfAct, *scfLast, *scfNext, scfMin;
  Word16 sfbPeOld, sfbPeNew;
  Word32 sfbDistNew;
  Word16 j;
  Flag   success;
  Word16 deltaPe, deltaPeNew, deltaPeTmp;
  Word16 prevScfLast[MAX_GROUPED_SFB], prevScfNext[MAX_GROUPED_SFB];
  Word16 deltaPeLast[MAX_GROUPED_SFB];
  Flag   updateMinScfCalculated;

  success = 0;                                                                  
  deltaPe = 0;                                                                  

  for(j=0;j<psyOutChan->sfbCnt;j++){
    prevScfLast[j] = MAX_16;                                                    
    prevScfNext[j] = MAX_16;                                                    
    deltaPeLast[j] = MAX_16;                                                    
  }

    
  sfbLast = -1;                                                                 
  sfbAct = -1;                                                                  
  sfbNext = -1;                                                                 
  scfLast = 0;
  scfNext = 0;
  scfMin = MAX_16;                                                              
  do {
    /* search for new relevant sfb */
    sfbNext = add(sfbNext, 1);
    while (sub(sfbNext,psyOutChan->sfbCnt)<0 && sub(scf[sfbNext],MIN_16)==0) {
       
      sfbNext = add(sfbNext, 1);
    }
      
    if ((sfbLast>=0) && (sfbAct>=0) && sub(sfbNext,psyOutChan->sfbCnt)<0) {
      /* relevant scfs to the left and to the right */
      scfAct  = scf[sfbAct];                                                    
      scfLast = scf + sfbLast;
      scfNext = scf + sfbNext;
      scfMin  = S_min(*scfLast, *scfNext);
    }
    else {
        
      if (sub(sfbLast,-1)==0 && (sfbAct>=0) && sub(sfbNext,psyOutChan->sfbCnt)<0) {
        /* first relevant scf */
        scfAct  = scf[sfbAct];                                                  
        scfLast = &scfAct;
        scfNext = scf + sfbNext;
        scfMin  = *scfNext;                                                     
      }
      else {
          
        if ((sfbLast>=0) && (sfbAct>=0) && sub(sfbNext,psyOutChan->sfbCnt)==0) {
          /* last relevant scf */
          scfAct  = scf[sfbAct];                                                
          scfLast = scf + sfbLast;
          scfNext = &scfAct;
          scfMin  = *scfLast;                                                   
        }
      }
    }
    
    if (sfbAct>=0)
      scfMin = S_max(scfMin, minScf[sfbAct]);

          
    if ((sfbAct >= 0) && 
        (sfbLast>=0 || sub(sfbNext,psyOutChan->sfbCnt)<0) && 
        sub(scfAct,scfMin) > 0 && 
        (sub(*scfLast,prevScfLast[sfbAct])!=0 || 
         sub(*scfNext,prevScfNext[sfbAct])!=0 || 
         sub(deltaPe,deltaPeLast[sfbAct])<0)) {
      success = 0;                                                              

      /* estimate required bits for actual scf */
      
      if (sub(sfbConstPePart[sfbAct], MIN_16) == 0) {
        sfbConstPePart[sfbAct] = add(sub(logSfbEnergy[sfbAct],
                                         logSfbFormFactor[sfbAct]), 11-8*4);
        
        if (sfbConstPePart[sfbAct] < 0)
          sfbConstPePart[sfbAct] = add(sfbConstPePart[sfbAct], 3);
        sfbConstPePart[sfbAct] = shr(sfbConstPePart[sfbAct], 2);
      }
                                  
      sfbPeOld = add(calcSingleSpecPe(scfAct, sfbConstPePart[sfbAct], 
                                      sfbNRelevantLines[sfbAct]),
                     countSingleScfBits(scfAct, *scfLast, *scfNext));
      deltaPeNew = deltaPe;                                                     
      updateMinScfCalculated = 1;                                               
      do {
        scfAct = sub(scfAct, 1);
        /* check only if the same check was not done before */
        
        if (sub(scfAct, minScfCalculated[sfbAct]) < 0) {
          sfbPeNew = add(calcSingleSpecPe(scfAct, sfbConstPePart[sfbAct], 
                                         sfbNRelevantLines[sfbAct]),
                         countSingleScfBits(scfAct, *scfLast, *scfNext));
          /* use new scf if no increase in pe and 
             quantization error is smaller */
          deltaPeTmp = add(deltaPe, sub(sfbPeNew, sfbPeOld));
          
          if (sub(deltaPeTmp, 10) < 0) {
            sfbDistNew = calcSfbDist(psyOutChan->mdctSpectrum+
                                       psyOutChan->sfbOffsets[sfbAct],
                                     sub(psyOutChan->sfbOffsets[sfbAct+1],
                                         psyOutChan->sfbOffsets[sfbAct]),
                                     scfAct);
            if (L_sub(sfbDistNew, sfbDist[sfbAct]) < 0) {
              /* success, replace scf by new one */
              scf[sfbAct] = scfAct;                                     
              sfbDist[sfbAct] = sfbDistNew;                             
              deltaPeNew = deltaPeTmp;                                  
              success = 1;                                              
            }
            /* mark as already checked */
            
            if (updateMinScfCalculated) {
              minScfCalculated[sfbAct] = scfAct;                        
            }
          }
          else {
            updateMinScfCalculated = 0;                                 
          }
        }
        
      } while (sub(scfAct, scfMin) > 0);
      deltaPe = deltaPeNew;                                             
      /* save parameters to avoid multiple computations of the same sfb */
      prevScfLast[sfbAct] = *scfLast;                                   
      prevScfNext[sfbAct] = *scfNext;                                   
      deltaPeLast[sfbAct] = deltaPe;                                    
    }
     
    if (success && restartOnSuccess) {
      /* start again at first sfb */
      sfbLast = -1;                                                     
      sfbAct  = -1;                                                     
      sfbNext = -1;                                                     
      scfLast = 0;
      scfNext = 0;
      scfMin  = MAX_16;                                                 
      success = 0;                                                      
    }
    else {
      /* shift sfbs for next band */
      sfbLast = sfbAct;                                                 
      sfbAct  = sfbNext;                                                
    }
    
  } while (sub(sfbNext, psyOutChan->sfbCnt) < 0);

}


static void assimilateMultipleScf(PSY_OUT_CHANNEL *psyOutChan,
                                  Word16 *scf, 
                                  Word16 *minScf,
                                  Word32 *sfbDist, 
                                  Word16 *sfbConstPePart,
                                  Word16 *logSfbEnergy,
                                  Word16 *logSfbFormFactor,
                                  Word16 *sfbNRelevantLines)
{
  Word16 sfb, startSfb, stopSfb;
  Word16 scfTmp[MAX_GROUPED_SFB], scfMin, scfMax, scfAct;
  Flag   possibleRegionFound;
  Word32 sfbDistNew[MAX_GROUPED_SFB];
  Word16 deltaScfBits;
  Word16 deltaSpecPe;
  Word16 deltaPe, deltaPeNew;
  Word16 sfbCnt;

  deltaPe = 0;                                                          
  sfbCnt = psyOutChan->sfbCnt;                                          

  /* calc min and max scalfactors */
  scfMin = MAX_16;                                                      
  scfMax = MIN_16;                                                      
  for (sfb=0; sfb<sfbCnt; sfb++) {
    
    if (sub(scf[sfb],MIN_16) != 0) {
      scfMin = S_min(scfMin, scf[sfb]);
      scfMax = S_max(scfMax, scf[sfb]);
    }
  }

  
  if (sub(scfMax, MIN_16) != 0) {

    scfAct = scfMax;                                                    

    do {
      scfAct = sub(scfAct,1);
      for (sfb=0; sfb<sfbCnt; sfb++) {
        scfTmp[sfb] = scf[sfb];                                         
      }
      stopSfb = 0;                                                      
      do {
        sfb = stopSfb;                                                  
          
        while (sub(sfb,sfbCnt)<0 && (sub(scf[sfb],MIN_16)==0 || sub(scf[sfb],scfAct)<=0)) {
          sfb = add(sfb, 1);
        }
        startSfb = sfb;                                                 
        sfb = add(sfb, 1);
          
        while (sub(sfb,sfbCnt)<0 && (sub(scf[sfb],MIN_16)==0 || sub(scf[sfb],scfAct)>0)) {
          sfb = add(sfb, 1);
        }
        stopSfb = sfb;                                                  

        possibleRegionFound = 0;                                        
        
        if (sub(startSfb,sfbCnt) < 0) {
          possibleRegionFound = 1;                                      
          for (sfb=startSfb; sfb<stopSfb; sfb++) {
            
            if (sub(scf[sfb],MIN_16) != 0) {
              
              if (sub(scfAct,minScf[sfb]) < 0) {
                possibleRegionFound = 0;                                
                break;
              }
            }
          }
        }

        
        if (possibleRegionFound) { /* region found */

          /* replace scfs in region by scfAct */
          for (sfb=startSfb; sfb<stopSfb; sfb++) {
            
            if (sub(scfTmp[sfb],MIN_16) != 0)
              scfTmp[sfb] = scfAct;                                     
          }

          /* estimate change in bit demand for new scfs */
          deltaScfBits = countScfBitsDiff(scf,scfTmp,sfbCnt,startSfb,stopSfb);
          deltaSpecPe = calcSpecPeDiff(scf, scfTmp, sfbConstPePart,
                                       logSfbEnergy, logSfbFormFactor, sfbNRelevantLines, 
                                       startSfb, stopSfb);
          deltaPeNew = add(deltaPe, add(deltaScfBits, deltaSpecPe));

          
          if (sub(deltaPeNew, 10) < 0) {
            Word32 distOldSum, distNewSum;

            /* quantize and calc sum of new distortion */
            distOldSum = 0;                                                     
            distNewSum = 0;                                                     
            for (sfb=startSfb; sfb<stopSfb; sfb++) {
              
              if (sub(scfTmp[sfb],MIN_16) != 0) {
                distOldSum = L_add(distOldSum, sfbDist[sfb]);

                sfbDistNew[sfb] = calcSfbDist(psyOutChan->mdctSpectrum +
                                                psyOutChan->sfbOffsets[sfb], 
                                              sub(psyOutChan->sfbOffsets[sfb+1],
                                                  psyOutChan->sfbOffsets[sfb]),
                                              scfAct);

                
                if (L_sub(sfbDistNew[sfb],psyOutChan->sfbThreshold[sfb]) > 0) {
                  distNewSum = L_shl(distOldSum, 1);
                  break;
                }
                distNewSum = L_add(distNewSum, sfbDistNew[sfb]);
              }
            }
            
            if (L_sub(distNewSum,distOldSum) < 0) {
              deltaPe = deltaPeNew;                                             
              for (sfb=startSfb; sfb<stopSfb; sfb++) {
                
                if (sub(scf[sfb],MIN_16) != 0) {
                  scf[sfb] = scfAct;                                            
                  sfbDist[sfb] = sfbDistNew[sfb];                               
                }
              }
            }

          }
        }


        
      } while (sub(stopSfb,sfbCnt) <= 0);

      
    } while (sub(scfAct,scfMin) > 0);
  }

}




static void
EstimateScaleFactorsChannel(PSY_OUT_CHANNEL *psyOutChan,
                            Word16          *scf,
                            Word16          *globalGain,
                            Word16          *logSfbEnergy,
                            Word16          *logSfbFormFactor,
                            Word16          *sfbNRelevantLines,
                            Word16          *isDisabled)
{
  Word16 i, j;
  Word32 thresh, energy;
  Word16 energyPart, thresholdPart;
  Word16 scfInt, minScf, maxScf, maxAllowedScf, lastSf;
  Word32 maxSpec;
  Word32 sfbDist[MAX_GROUPED_SFB];
  Word16 minSfMaxQuant[MAX_GROUPED_SFB];
  Word16 minScfCalculated[MAX_GROUPED_SFB];


  for (i=0; i<psyOutChan->sfbCnt; i++) {

    thresh = psyOutChan->sfbThreshold[i];                                       
    energy = psyOutChan->sfbEnergy[i];                                          

    maxSpec = 0;                                                                
    /* maximum of spectrum */
    for (j=psyOutChan->sfbOffsets[i]; j<psyOutChan->sfbOffsets[i+1]; j++ ) {
      Word32 absSpec = L_abs(psyOutChan->mdctSpectrum[j]);
      maxSpec |= absSpec;                                                       
    }

    /* scfs without energy or with thresh>energy are marked with MIN_16 */
    scf[i] = MIN_16;                                                            
    minSfMaxQuant[i] = MIN_16;                                                  

     
    if ((maxSpec > 0) && (L_sub(energy, thresh) > 0)) {
      
      energyPart = logSfbFormFactor[i];                                         
      thresholdPart = ffr_iLog4(thresh);    
      scfInt = mult(sub(sub(thresholdPart,energyPart),20), 0x5555);

      minSfMaxQuant[i] = sub(ffr_iLog4(maxSpec), 68); /* 68  -16/3*log(MAX_QUANT+0.5-logCon)/log(2) + 1 */

      
      if (sub(minSfMaxQuant[i], scfInt) > 0) {
        scfInt = minSfMaxQuant[i];                                              
      }

      /* find better scalefactor with analysis by synthesis */
      scfInt = improveScf(psyOutChan->mdctSpectrum+psyOutChan->sfbOffsets[i],
                          sub(psyOutChan->sfbOffsets[i+1], psyOutChan->sfbOffsets[i]),
                          thresh, scfInt, minSfMaxQuant[i], 
                          &sfbDist[i], &minScfCalculated[i]);

      scf[i] = scfInt;                                                          
    }
  }

  
  {
    Word16 sfbConstPePart[MAX_GROUPED_SFB];
    for(i=0;i<psyOutChan->sfbCnt;i++) {
      sfbConstPePart[i] = MIN_16;                                               
    }
     
    assimilateSingleScf(psyOutChan, scf, 
                        minSfMaxQuant, sfbDist, sfbConstPePart, logSfbEnergy,
                        logSfbFormFactor, sfbNRelevantLines, minScfCalculated, 1);

    assimilateMultipleScf(psyOutChan, scf, 
                          minSfMaxQuant, sfbDist, sfbConstPePart, logSfbEnergy,
                          logSfbFormFactor, sfbNRelevantLines);
  }

  /* get max scalefac for global gain */
  maxScf = MIN_16;                                                              
  minScf = MAX_16;                                                              
  for (i=0; i<psyOutChan->sfbCnt; i++) {
    
    if (sub(maxScf, scf[i]) < 0) {
      maxScf = scf[i];                                                          
    }
     
    if ((sub(scf[i], MIN_16) != 0) && (sub(minScf, scf[i]) > 0)) {
      minScf = scf[i];                                                          
    }
  }
  /* limit scf delta */
  maxAllowedScf = add(minScf, MAX_SCF_DELTA);
  for(i=0; i<psyOutChan->sfbCnt; i++) {
     
    if ((sub(scf[i], MIN_16) != 0) && (sub(maxAllowedScf, scf[i]) < 0)) {
      scf[i] = maxAllowedScf;                                                   
    }
  }
  /* new maxScf if any scf has been limited */
  
  if (sub(maxAllowedScf, maxScf) < 0) {
    maxScf = maxAllowedScf;                                                     
  }


  
  /* calc loop scalefactors */
  
  if (sub(maxScf, MIN_16) > 0) {
    *globalGain = maxScf;                                                       
    lastSf = 0;                                                                 

    for(i=0; i<psyOutChan->sfbCnt; i++) {
      if (sub(scf[i], MIN_16) == 0) {
        scf[i] = lastSf;
        isDisabled[i] = 1;
        /* set band explicitely to zero */
        for (j=psyOutChan->sfbOffsets[i]; j<psyOutChan->sfbOffsets[i+1]; j++) {
          psyOutChan->mdctSpectrum[j] = 0;                                      
        }
      }
      else {
        scf[i] = sub(maxScf, scf[i]);
        lastSf = scf[i];
        isDisabled[i] = 0;
      }
    }
  }
  else{
    *globalGain = 0;                                                            
    /* set spectrum explicitely to zero */
    for(i=0; i<psyOutChan->sfbCnt; i++) {
      scf[i] = 0;                                                               
      isDisabled[i] = 1;
      for (j=psyOutChan->sfbOffsets[i]; j<psyOutChan->sfbOffsets[i+1]; j++) {
        psyOutChan->mdctSpectrum[j] = 0;                                        
      }
    }
  }

}


void
CalcFormFactor(Word16 logSfbFormFactor[MAX_CHANNELS][MAX_GROUPED_SFB],
               Word16 sfbNRelevantLines[MAX_CHANNELS][MAX_GROUPED_SFB],
               Word16 logSfbEnergy[MAX_CHANNELS][MAX_GROUPED_SFB],
               PSY_OUT_CHANNEL psyOutChannel[MAX_CHANNELS],
               const Word16 nChannels)
{
  Word16 j;

  for (j=0; j<nChannels; j++) {
    CalcFormFactorChannel(logSfbFormFactor[j], sfbNRelevantLines[j], logSfbEnergy[j], &psyOutChannel[j]);
  }
}


void
EstimateScaleFactors(PSY_OUT_CHANNEL psyOutChannel[MAX_CHANNELS],
                     QC_OUT_CHANNEL  qcOutChannel[MAX_CHANNELS],
                     Word16          logSfbEnergy[MAX_CHANNELS][MAX_GROUPED_SFB],
                     Word16          logSfbFormFactor[MAX_CHANNELS][MAX_GROUPED_SFB],
                     Word16          sfbNRelevantLines[MAX_CHANNELS][MAX_GROUPED_SFB],
                     const Word16    nChannels,
                     const Word16    pnsLevel,
                     const Word32    sampleRate,
                     const Word16    verbose)
{
  Word16 j;

  for (j=0; j<nChannels; j++) {
    Word16 i, k;
    PSY_OUT_CHANNEL *psyOutChan = &psyOutChannel[j];

    Word16 isDisabled[MAX_GROUPED_SFB];
    float bandEnergies[MAX_GROUPED_SFB];

    if (sub(psyOutChan->sfbCnt, MAX_GROUPED_SFB) > 0) return;

    /* Clear PNS mask and pre-calculate energies before estimation */
    for (i = 0; i < psyOutChan->sfbCnt; i++) {
      float etot = 0.0f;
      for (k = psyOutChan->sfbOffsets[i]; k < psyOutChan->sfbOffsets[i+1]; k++) {
        float s = (float)psyOutChan->mdctSpectrum[k];
        etot += s * s;
      }
      bandEnergies[i] = etot;
      psyOutChan->pnsMask[i] = 0;
    }

    EstimateScaleFactorsChannel(psyOutChan,
                                qcOutChannel[j].scf,
                                &(qcOutChannel[j].globalGain),
                                logSfbEnergy[j],
                                logSfbFormFactor[j],
                                sfbNRelevantLines[j],
                                isDisabled);

    /*
      PNS detection (New Policy):
      - Frequencies < 20kHz that were disabled by estimator (isDisabled) -> PNS
      - Signals at or below -90dB -> PNS
    */
    if (pnsLevel > 0) {
      float hzPerBin = (float)sampleRate / 2048.0f;
      float pwr90dB = 1.0f; 

      for (i = 0; i < psyOutChan->sfbCnt; i++) {
        Word16 sfbWidth;
        float etot;
        float startHz;
        int usePNS = 0;

        /* Calculate frequency (approximate bin center) in Hz */
        startHz = (float)psyOutChan->sfbOffsets[i] * hzPerBin;

        /* Skip bands below 6kHz or above 20kHz */
        if (startHz < 6000.0f || startHz >= 20000.0f) continue;

        etot = bandEnergies[i];
        sfbWidth = sub(psyOutChan->sfbOffsets[i+1], psyOutChan->sfbOffsets[i]);
        if (sfbWidth <= 0) continue;

        if (isDisabled[i] || (etot > 0.0f && (etot / sfbWidth) <= pwr90dB)) {
            usePNS = 1;
        }

        if (usePNS) {
          Word16 pnsScf;
          float logE;

          /* PNS level: -9dB relative to original level per user request. */
          logE  = (float)log10((double)etot + 1e-10f);
          /* In 1.5dB scale factor units, -9dB is exactly -6 units. */
          pnsScf = (Word16)((logE * (0.5f * 13.28f)) + 0.5f) + qcOutChannel[j].globalGain - 6;

          /* Ensure value is within valid AAC range [0, 255] */
          if (pnsScf < 0) pnsScf = 0;
          if (pnsScf > 255) pnsScf = 255;

          qcOutChannel[j].scf[i] = pnsScf;
          psyOutChan->pnsMask[i] = 1;

          /* Zero the spectrum for this PNS band */
          for (k = psyOutChan->sfbOffsets[i]; k < psyOutChan->sfbOffsets[i+1]; k++) {
            psyOutChan->mdctSpectrum[k] = 0;
          }
        }
      }

      /* Second pass: Ensure PNS vs PNS deltas are within Huffman range [-60, 60] */
      {
        Word16 lastPnsScf = -1;
        for (i = 0; i < psyOutChan->sfbCnt; i++) {
          if (psyOutChan->pnsMask[i]) {
            if (lastPnsScf != -1) {
              Word16 delta = sub(qcOutChannel[j].scf[i], lastPnsScf);
              if (sub(delta, 60) > 0) {
                qcOutChannel[j].scf[i] = add(lastPnsScf, 60);
              } else if (sub(delta, -60) < 0) {
                qcOutChannel[j].scf[i] = sub(lastPnsScf, 60);
              }
              /* Final safety clip per channel element constraint */
              if (qcOutChannel[j].scf[i] < 0) qcOutChannel[j].scf[i] = 0;
              if (qcOutChannel[j].scf[i] > 127) qcOutChannel[j].scf[i] = 127;
            }
            lastPnsScf = qcOutChannel[j].scf[i];
          }
        }
      }
    }
  }
}
