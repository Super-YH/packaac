/*
   Block switching
 */
#include <stdio.h>
#include "psy_const.h"
#include "block_switch.h"
#include "ffr.h"
#include "count.h"


#define ENERGY_SHIFT 8

/**************** internal function prototypes ***********/
static Word16
IIRFilter(const Word16 in, const Word32 coeff[], Word32 states[]);

static Word32
SrchMaxWithIndex(const Word32 *in, Word16 *index, Word16 n);


Word32
CalcWindowEnergy(BLOCK_SWITCHING_CONTROL *blockSwitchingControl,
                 Word16 *timeSignal,
                 Word16 chIncrement,
                 Word16 windowLen);



/****************** Constants *****************************/


/*
  IIR high pass coeffs
*/
Word32 hiPassCoeff[BLOCK_SWITCHING_IIR_LEN] = {
  0xbec8b439, 0x609d4952
};

static const Word32 accWindowNrgFac = 0x26666666;                   /* factor for accumulating filtered window energies */
static const Word32 oneMinusAccWindowNrgFac = 0x5999999a;
static const Word32 invAttackRatioHighBr = 0x1999999a;              /* ~0.20 (ratio 5.0) instead of 0.16 (ratio 6.25) */
static const Word32 invAttackRatioLowBr =  0x0ccccccd;              /* ~0.10 (ratio 10.0) instead of 0.08 (ratio 12.5) */
static const Word32 minAttackNrg = 0x00001e84;                      /* minimum energy for attacks */


/****************** Routines ****************************/
Word16 InitBlockSwitching(BLOCK_SWITCHING_CONTROL *blockSwitchingControl,
                          const Word32 bitRate, const Word16 nChannels)
{
  /* select attackRatio */
      
  if ((sub(nChannels,1)==0 && L_sub(bitRate, 24000) > 0) || 
      (sub(nChannels,1)>0 && L_sub(bitRate, ffr_Integer_Mult16x16(nChannels, 16000)) > 0)) {
    blockSwitchingControl->invAttackRatio = invAttackRatioHighBr;
  }
  else  {
    blockSwitchingControl->invAttackRatio = invAttackRatioLowBr;
  }

  return(TRUE);
}

static Word16 suggestedGroupingTable[TRANS_FAC][MAX_NO_OF_GROUPS] = {
  /* Attack in Window 0 */ {1,  3,  3,  1},
  /* Attack in Window 1 */ {1,  1,  3,  3},
  /* Attack in Window 2 */ {2,  1,  3,  2},
  /* Attack in Window 3 */ {3,  1,  3,  1},
  /* Attack in Window 4 */ {3,  1,  1,  3},
  /* Attack in Window 5 */ {3,  2,  1,  2},
  /* Attack in Window 6 */ {3,  3,  1,  1},
  /* Attack in Window 7 */ {3,  3,  1,  1}
};

Word16 BlockSwitching(BLOCK_SWITCHING_CONTROL *blockSwitchingControl,
                      Word16 *timeSignal,
                      Word16 chIncrement)
{
  Word16 i, w;
  Word32 enM1, enMax;

  /* Reset grouping info */
  for (i=0; i<TRANS_FAC; i++) {
    blockSwitchingControl->groupLen[i] = 0;                                     
  }


  /* Search for position and amplitude of attack in last frame (1 windows delay) */
  blockSwitchingControl->maxWindowNrg = SrchMaxWithIndex( &blockSwitchingControl->windowNrg[0][BLOCK_SWITCH_WINDOWS-1],
                                                          &blockSwitchingControl->attackIndex,
                                                          BLOCK_SWITCH_WINDOWS);

  blockSwitchingControl->attackIndex = blockSwitchingControl->lastAttackIndex;  

  /* Set grouping info */
  blockSwitchingControl->noOfGroups = MAX_NO_OF_GROUPS;                         

  for (i=0; i<MAX_NO_OF_GROUPS; i++) {
    blockSwitchingControl->groupLen[i] = suggestedGroupingTable[blockSwitchingControl->attackIndex][i]; 
  }



  /* Save current window energy as last window energy */
  for (w=0; w<BLOCK_SWITCH_WINDOWS; w++) {
    blockSwitchingControl->windowNrg[0][w] = blockSwitchingControl->windowNrg[1][w];            
    blockSwitchingControl->windowNrgF[0][w] = blockSwitchingControl->windowNrgF[1][w];          
  }


  /* Calculate unfiltered and filtered energies in subwindows and combine to segments */
  CalcWindowEnergy(blockSwitchingControl, timeSignal, chIncrement, BLOCK_SWITCH_WINDOW_LEN);

  /* reset attack */
  blockSwitchingControl->attack = FALSE;                                        

  enMax = 0;                                                                    
  enM1 = blockSwitchingControl->windowNrgF[0][BLOCK_SWITCH_WINDOWS-1];          

  for (w=0; w<BLOCK_SWITCH_WINDOWS; w++) {
    Word32 enM1_Tmp, accWindowNrg_Tmp, windowNrgF_Tmp;
    Word16 enM1_Shf, accWindowNrg_Shf, windowNrgF_Shf;

    accWindowNrg_Shf = ffr_norm32(blockSwitchingControl->accWindowNrg);
    enM1_Shf = ffr_norm32(enM1);
    windowNrgF_Shf = ffr_norm32(blockSwitchingControl->windowNrgF[1][w]);

    accWindowNrg_Tmp = L_shl(blockSwitchingControl->accWindowNrg, accWindowNrg_Shf);
    enM1_Tmp = L_shl(enM1, enM1_Shf);
    windowNrgF_Tmp = L_shl(blockSwitchingControl->windowNrgF[1][w], windowNrgF_Shf);
      
    blockSwitchingControl->accWindowNrg = L_add(L_shr(fixmul(oneMinusAccWindowNrgFac, accWindowNrg_Tmp), accWindowNrg_Shf),
                                                L_shr(fixmul(accWindowNrgFac, enM1_Tmp), enM1_Shf));

    
    if (L_sub(L_shr(fixmul(windowNrgF_Tmp, blockSwitchingControl->invAttackRatio), windowNrgF_Shf),
              blockSwitchingControl->accWindowNrg) > 0) {
      blockSwitchingControl->attack = TRUE;                                     
      blockSwitchingControl->lastAttackIndex = w;                               
    }
    enM1 = blockSwitchingControl->windowNrgF[1][w];                             
    enMax = L_max(enMax, enM1);
  }
  
  if (L_sub(enMax, minAttackNrg) < 0) {
    blockSwitchingControl->attack = FALSE;                                      
  }

  /* Check if attack spreads over frame border */
   
  if ((!blockSwitchingControl->attack) && (blockSwitchingControl->lastattack)) {
    
    if (sub(blockSwitchingControl->attackIndex, TRANS_FAC-1) == 0) {
      blockSwitchingControl->attack = TRUE;                                     
    }

    blockSwitchingControl->lastattack = FALSE;                                  
  }
  else {
    blockSwitchingControl->lastattack = blockSwitchingControl->attack;          
  }

  blockSwitchingControl->windowSequence =  blockSwitchingControl->nextwindowSequence;   

   
  if (blockSwitchingControl->attack) {
    blockSwitchingControl->nextwindowSequence = SHORT_WINDOW;
  }
  else {
    blockSwitchingControl->nextwindowSequence = LONG_WINDOW;
  }

  
  if (sub(blockSwitchingControl->nextwindowSequence, SHORT_WINDOW) == 0) {
    
    if (sub(blockSwitchingControl->windowSequence, LONG_WINDOW) == 0) {
      blockSwitchingControl->windowSequence = START_WINDOW;                     
    }
    
    if (sub(blockSwitchingControl->windowSequence, STOP_WINDOW) == 0) {
      blockSwitchingControl->windowSequence = SHORT_WINDOW;                     
      blockSwitchingControl->noOfGroups = 3;                                    
      blockSwitchingControl->groupLen[0] = 3;                                   
      blockSwitchingControl->groupLen[1] = 3;                                   
      blockSwitchingControl->groupLen[2] = 2;                                   
    }
  }

  
  if (sub(blockSwitchingControl->nextwindowSequence, LONG_WINDOW) == 0) {
    
    if (sub(blockSwitchingControl->windowSequence, SHORT_WINDOW) == 0) {
      blockSwitchingControl->nextwindowSequence = STOP_WINDOW;                  
    }
  }

  return(TRUE);
}



static Word32 SrchMaxWithIndex(const Word32 in[], Word16 *index, Word16 n)
{
  Word32 max;
  Word16 i, idx;

  /* Search maximum value in array and return index and value */
  max = 0;                                                      
  idx = 0;                                                      

  for (i = 0; i < n; i++) {
    
    if (L_sub(in[i+1], max) > 0) {
      max = in[i+1];                                            
      idx = i;                                                  
    }
  }
  *index = idx;                                                 

  return(max);
}




Word32 CalcWindowEnergy(BLOCK_SWITCHING_CONTROL *blockSwitchingControl,
                        Word16 *timeSignal,
                        Word16 chIncrement,
                        Word16 windowLen)
{
  Word16 w, i, wOffset, tidx, ch;
  Word32 accuUE, accuFE;
  Word16 tempUnfiltered;
  Word16 tempFiltered;

  wOffset = 0;                                                  
  for (w=0; w < BLOCK_SWITCH_WINDOWS; w++) {

    accuUE = 0;                                                 
    accuFE = 0;                                                 

    tidx = wOffset;                                             
    for(i=0; i<windowLen; i++) {
      tempUnfiltered = timeSignal[tidx];
      tidx = add(tidx, chIncrement);
      tempFiltered = IIRFilter(tempUnfiltered, hiPassCoeff, blockSwitchingControl->iirStates);
      accuUE = L_add(accuUE, L_shr(L_mult(tempUnfiltered, tempUnfiltered), ENERGY_SHIFT));
      accuFE = L_add(accuFE, L_shr(L_mult(tempFiltered, tempFiltered), ENERGY_SHIFT));
    }

    blockSwitchingControl->windowNrg[1][w] = accuUE;            
    blockSwitchingControl->windowNrgF[1][w] = accuFE;           

    for (ch=0; ch<chIncrement; ch++)
      wOffset = add(wOffset, windowLen);
  }

  return(TRUE);
}


static Word16 IIRFilter(const Word16 in, const Word32 coeff[], Word32 states[])
{
  Word32 accu1, accu2, accu3;
  Word32 out;

  accu1 = fixmul_32x16b(coeff[1], in);
  accu3 = L_sub( accu1, states[0] );
  accu2 = fixmul( coeff[0], states[1] );
  out = L_sub( accu3, accu2 );

  states[0] = accu1;            
  states[1] = out;              

  return etsiopround(out);
}


static Word16 synchronizedBlockTypeTable[4][4] = {
  /*                 LONG_WINDOW   START_WINDOW  SHORT_WINDOW  STOP_WINDOW */
  /* LONG_WINDOW  */{LONG_WINDOW,  START_WINDOW, SHORT_WINDOW, STOP_WINDOW},
  /* START_WINDOW */{START_WINDOW, START_WINDOW, SHORT_WINDOW, SHORT_WINDOW},
  /* SHORT_WINDOW */{SHORT_WINDOW, SHORT_WINDOW, SHORT_WINDOW, SHORT_WINDOW},
  /* STOP_WINDOW  */{STOP_WINDOW,  SHORT_WINDOW, SHORT_WINDOW, STOP_WINDOW}
};

Word16 SyncBlockSwitching(BLOCK_SWITCHING_CONTROL *blockSwitchingControlLeft,
                          BLOCK_SWITCHING_CONTROL *blockSwitchingControlRight,
                          const Word16 nChannels)
{
  Word16 i;
  Word16 patchType = LONG_WINDOW;               

  
  if (sub(nChannels, 1) == 0) { /* Mono */
    if (sub(blockSwitchingControlLeft->windowSequence, SHORT_WINDOW) != 0) {
      blockSwitchingControlLeft->noOfGroups = 1;                        
      blockSwitchingControlLeft->groupLen[0] = 1;                       

      for (i=1; i<TRANS_FAC; i++) {
        blockSwitchingControlLeft->groupLen[i] = 0;                     
      }
    }
  }
  else { /* Stereo common Window */
    patchType = synchronizedBlockTypeTable[patchType][blockSwitchingControlLeft->windowSequence];       
    patchType = synchronizedBlockTypeTable[patchType][blockSwitchingControlRight->windowSequence];      

    /* Set synchronized Blocktype */
    blockSwitchingControlLeft->windowSequence = patchType;              
    blockSwitchingControlRight->windowSequence = patchType;             

    /* Synchronize grouping info */
    
    if(sub(patchType, SHORT_WINDOW) != 0) { /* Long Blocks */
      /* Set grouping info */
      blockSwitchingControlLeft->noOfGroups = 1;                        
      blockSwitchingControlRight->noOfGroups = 1;                       
      blockSwitchingControlLeft->groupLen[0] = 1;                       
      blockSwitchingControlRight->groupLen[0] = 1;                      

      for (i=1; i<TRANS_FAC; i++) {
        blockSwitchingControlLeft->groupLen[i] = 0;                     
        blockSwitchingControlRight->groupLen[i] = 0;                    
      }
    }
    else {
      
      if (L_sub(blockSwitchingControlLeft->maxWindowNrg, blockSwitchingControlRight->maxWindowNrg) > 0) {
        /* Left Channel wins */
        blockSwitchingControlRight->noOfGroups = blockSwitchingControlLeft->noOfGroups;         
        for (i=0; i<TRANS_FAC; i++) {
          blockSwitchingControlRight->groupLen[i] = blockSwitchingControlLeft->groupLen[i];     
        }
      }
      else {
        /* Right Channel wins */
        blockSwitchingControlLeft->noOfGroups = blockSwitchingControlRight->noOfGroups;         
        for (i=0; i<TRANS_FAC; i++) {
          blockSwitchingControlLeft->groupLen[i] = blockSwitchingControlRight->groupLen[i];     
        }
      }
    }
  } /*endif Mono or Stereo */

  return(TRUE);
}
