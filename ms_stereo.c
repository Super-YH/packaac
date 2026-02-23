/*
   MS stereo processing
 */
#include <stdio.h>
#include "psy_const.h"
#include "ms_stereo.h"
#include "ffr.h"
#include "count.h"

/**************************************************************************/
/*!
  \brief  calculates 100*atan(x/100)
          based on atan approx for x > 0

  \return    100*atan(x/100)

*/
/**************************************************************************/

static Word32 atan_100(Word32 val) 
{
  Word32 temp, sqrval, val100, y; 

  
  if (val > 0) {
    val = L_min(val, 10000);
    sqrval = ffr_Integer_Mult16x16(val, val);
    val100 = ffr_Integer_Mult16x16(100, val);
    temp = L_sub(val, 100);
    
    if(temp < 0) {
      y = ffr_divideWord32(val100, 
                           L_add(100, ffr_divideWord32(sqrval, 356)));
    }
    else {
      y = L_sub(157, ffr_divideWord32(val100,
                                      L_add(28, ffr_divideWord32(sqrval,100)))); 
    }
  }
  else{
    val = L_max(val,-10000);
    sqrval = ffr_Integer_Mult16x16(val, val);
    val100 = ffr_Integer_Mult16x16(-100, val);
    temp = L_sub( val, -100 );
    
    if(temp > 0) {
      y = ffr_divideWord32(val100,
                           L_add(100, ffr_divideWord32(sqrval, 356)));
      y = L_negate(y);
    }
    else {
      y = L_add(-157, ffr_divideWord32(val100,
                                       L_add(28, ffr_divideWord32(sqrval,100)))); 
    }
  }

  return y;
}


void MsStereoProcessing(Word32       *sfbEnergyLeft,
                        Word32       *sfbEnergyRight,
                        const Word32 *sfbEnergyMid,
                        const Word32 *sfbEnergySide,
                        Word32       *mdctSpectrumLeft,
                        Word32       *mdctSpectrumRight,
                        Word32       *sfbThresholdLeft,
                        Word32       *sfbThresholdRight,
                        Word32       *sfbSpreadedEnLeft,
                        Word32       *sfbSpreadedEnRight,
                        Word16       *msDigest,
                        Word16       *msMask,
                        const Word16  sfbCnt,
                        const Word16  sfbPerGroup,
                        const Word16  maxSfbPerGroup,
                        const Word16 *sfbOffset,
                        Word16       *weightMsLrPeRatio) {
  Word32 temp;
  Word16 sfb,sfboffs, j, cnt = 0;
  Word16 msMaskTrueSomewhere = 0;
  Word16 msMaskFalseSomewhere = 0;
  Word32 sumMsLrPeRatio = 0;
                                                                                                      

  for (sfb=0; sfb<sfbCnt; sfb+=sfbPerGroup) {
    for (sfboffs=0;sfboffs<maxSfbPerGroup;sfboffs++) {

      Word32 temp;
      Word32 pnlr,pnms;
      Word32 minThreshold;
      Word32 thrL, thrR, nrgL, nrgR;
      Word16 idx;

      idx = add(sfb,sfboffs);                                                                      

      thrL = sfbThresholdLeft[idx];                                                                
      thrR = sfbThresholdRight[idx];                                                               
      nrgL = sfbEnergyLeft[idx];                                                                   
      nrgR = sfbEnergyRight[idx];                                                                  

      minThreshold = L_min(thrL, thrR);

      nrgL = L_add(L_max(nrgL,thrL), 1);
      nrgL = ffr_div32_32(thrL, nrgL);
      nrgR = L_add(L_max(nrgR,thrR), 1);
      nrgR = ffr_div32_32(thrR, nrgR);

      pnlr = fixmul(nrgL, nrgR);

      nrgL = sfbEnergyMid[idx];                                                                    
      nrgR = sfbEnergySide[idx];                                                                   

      nrgL = L_add(L_max(nrgL,minThreshold), 1);
      nrgL = ffr_div32_32(minThreshold, nrgL);

      nrgR = L_add(L_max(nrgR,minThreshold), 1);
      nrgR = ffr_div32_32(minThreshold, nrgR);

      pnms = fixmul(nrgL, nrgR);

      temp = ffr_divideWord32( L_add(pnlr,1), L_add(L_shr(pnms,8),1) );
      sumMsLrPeRatio = L_add(sumMsLrPeRatio, temp);

      cnt = add(cnt, 1);

      temp = L_sub(pnms, pnlr);                                                                    
      /* 
         MS decision is deferred to RDO in QCMain.
         Here we just set msMask to 0 and leave the spectrum untouched as L/R.
      */
      msMask[idx]  = 0;                                                                          
      msMaskFalseSomewhere = 1;
    }
  }

  if ( msMaskTrueSomewhere ) {
    
    if(msMaskFalseSomewhere ) {
      *msDigest = SI_MS_MASK_SOME;                                                               
    } else {
      *msDigest = SI_MS_MASK_ALL;                                                                
    }
  } else {
    *msDigest = SI_MS_MASK_NONE;                                                                 
  }

  cnt = S_max(1,cnt);

  temp = atan_100(L_sub(ffr_divideWord32(ffr_Integer_Mult(37,sumMsLrPeRatio),shl(cnt,8)), 241));
  
  if (temp >= 0) {
    *weightMsLrPeRatio = extract_l(ffr_divideWord32(ffr_Integer_Mult16x16(28,temp), 100));
    *weightMsLrPeRatio = add(125, *weightMsLrPeRatio);
  }
  else {
    *weightMsLrPeRatio = extract_l(ffr_divideWord32(ffr_Integer_Mult16x16(-28,temp), 100));
    *weightMsLrPeRatio = sub(125, *weightMsLrPeRatio);
  }

}
