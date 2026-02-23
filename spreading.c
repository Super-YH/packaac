/*
   Spreading of energy
 */
#include <stdlib.h>
#include <stdio.h>
#include "spreading.h"
#include "ffr.h"
#include "count.h"


void SpreadingMax(const Word16 pbCnt,
                  const Word16 *maskLowFactor,
                  const Word16 *maskHighFactor,
                  Word32       *pbSpreadedEnergy)
{
  Word16 i;

  /* slope to higher frequencies (with level-dependent adjustment) */
  for (i=1; i<pbCnt; i++) {
    Word16 factor = maskHighFactor[i];
    Word32 prevEn = pbSpreadedEnergy[i-1];
    
    if (prevEn > 0) {
      Word16 norm = ffr_norm32(prevEn);
      if (sub(norm, 12) < 0) {
        /* Level-dependent boost for high frequencies: 
           As level increases, masking slope becomes flatter (factor increases).
           Boost factor by up to ~20% of the remaining range towards 1.0. */
        Word16 boost = shl(sub(12, norm), 8); /* (12-norm)/128 in Q15 */
        factor = add(factor, mult(sub(0x7fff, factor), boost));
      }
    }

    pbSpreadedEnergy[i] = L_max(pbSpreadedEnergy[i],
                                fixmul_32x16b(prevEn, factor));
  }
  /* slope to lower frequencies */
  for (i=sub(pbCnt,2); i>=0; i--) {
    pbSpreadedEnergy[i] = L_max(pbSpreadedEnergy[i],
                                fixmul_32x16b(pbSpreadedEnergy[add(i,1)], maskLowFactor[i]));
  }
}
