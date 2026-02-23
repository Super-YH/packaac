/*
   Quantization
 */
#include <math.h>
#include "bit_cnt.h"

#include <assert.h>
#include <stdlib.h>
#include <stdio.h>
#include "quantize.h"
#include "ffr.h"
#include "aac_rom.h"
#include "count.h"

#define MANT_DIGITS 9
#define MANT_SIZE   (1<<MANT_DIGITS)

static const Word32 k = 0x33e425af; /* final rounding constant */

/*! calculate $x^{\frac{3}{4}}, for 0.5 < x < 1.0$.  */
static Word32 pow34(Word32 x)
{
  /* index table using MANT_DIGITS bits, but mask out the sign bit and the MSB
     which is always one */
  
  return mTab_3_4[L_shr(x, (INT_BITS-2-MANT_DIGITS)) & (MANT_SIZE-1)];
}


static Word16 quantizeSingleLine(const Word16 gain, const Word32 absSpectrum)
{
  Word16 e, minusFinalExp, finalShift;
  Word32 x;
  Word16 qua = 0;                       

  
  if (absSpectrum) {
    e = ffr_norm32(absSpectrum);
    x = pow34(L_shl(absSpectrum, e));

    /* calculate the final fractional exponent times 16 (was 3*(4*e + gain) + (INT_BITS-1)*16) */
    minusFinalExp = add(shl(e,2), gain);
    minusFinalExp = add(shl(minusFinalExp,1), minusFinalExp);
    minusFinalExp = add(minusFinalExp, shl(INT_BITS-1,4));

    /* separate the exponent into a shift, and a multiply */
    finalShift = shr(minusFinalExp, 4) ;

    
    if (sub(finalShift, INT_BITS) < 0) {
      x = L_shr(fixmul_32x16b(x, pow2tominusNover16[minusFinalExp & 15]), 1);

      x = L_add(x, L_shr(k, sub(INT_BITS,finalShift)));

      /* shift and quantize */
      qua = extract_l(L_shr(x, sub(finalShift,1)));
    }
  }

  return qua;
}

/*****************************************************************************

    functionname:quantizeLines 
    description: quantizes spectrum lines  
                 quaSpectrum = mdctSpectrum^3/4*2^(-(3/16)*gain)    
    input: global gain, number of lines to process, spectral data         
    output: quantized spectrum

*****************************************************************************/
static void quantizeLines(const Word16 gain,
                          const Word16 noOfLines,
                          const Word32 *mdctSpectrum,
                          Word16 *quaSpectrum)
{
  Word16 line;
  Word16 m = gain&3;
  Word16 g = add(shr(gain,2), 4);
   /* gain&3 */

  for (line=0; line<noOfLines; line++) {
    Word16 qua;
    qua = 0;                                                    
    
    if (mdctSpectrum[line]) {
      Word32 sa;
      Word16 saShft;

      sa = L_abs(mdctSpectrum[line]);
      saShft = etsiopround(L_shr(sa, g));

      
      if (sub(saShft, quantBorders[0][m]) > 0) {
        
        if (sub(saShft, quantBorders[1][m]) < 0) {
           
          qua = mdctSpectrum[line]>0 ? 1 : -1;
        }
        else {
          
          if (sub(saShft, quantBorders[2][m]) < 0) {
             
            qua = mdctSpectrum[line]>0 ? 2 : -2;
          }
          else {
            
            if (sub(saShft, quantBorders[3][m]) < 0) {
               
              qua = mdctSpectrum[line]>0 ? 3 : -3;
            }
            else {
              qua = quantizeSingleLine(gain, sa);
              /* adjust the sign. Since 0 < qua < 1, this cannot overflow. */
              
              if (mdctSpectrum[line] < 0)
                qua = negate(qua);
            }
          }
        }
      }
    }

    quaSpectrum[line] = qua ;                                   
  }

}


/*****************************************************************************

    functionname:iquantizeLines 
    description: iquantizes spectrum lines without sign
                 mdctSpectrum = iquaSpectrum^4/3 *2^(0.25*gain) 
    input: global gain, number of lines to process,quantized spectrum        
    output: spectral data

*****************************************************************************/
static void iquantizeLines(const Word16 gain,
                           const Word16 noOfLines,
                           const Word16 *quantSpectrum,
                           Word32 *mdctSpectrum)
{
  Word16   iquantizermod;
  Word16   iquantizershift;
  Word16   line;

  iquantizermod = gain & 3;                             
  iquantizershift = shr(gain,2);

  for (line=0; line<noOfLines; line++) {
    
    if( quantSpectrum[line] != 0 ) {
      Word32 accu;
      Word16 ex;
      Word32 tabIndex;
      Word16 specExp;
      Word32 s,t;
      Word16 sign = 1;

      accu = quantSpectrum[line];
      if (accu < 0) {
        sign = -1;
        accu = L_negate(accu);
      }

      ex = ffr_norm32(accu);
      accu = L_shl(accu, ex);
      specExp = sub(INT_BITS-1, ex);

      tabIndex = L_shr(accu, (INT_BITS-2-MANT_DIGITS)) & (~MANT_SIZE);       

      /* calculate "mantissa" ^4/3 */
      s = mTab_4_3[tabIndex];                                                   

      /* get approperiate exponent multiplier for specExp^3/4 combined with scfMod */
      t = specExpMantTableComb_enc[iquantizermod][specExp];                     

      /* multiply "mantissa" ^4/3 with exponent multiplier */
      accu = fixmul(s, t);

      /* get approperiate exponent shifter */
      specExp = specExpTableComb_enc[iquantizermod][specExp];                   

      accu = L_shl(accu, add(iquantizershift, specExp));
      if (sign < 0) accu = L_negate(accu);
      mdctSpectrum[line] = accu;
    }
    else {
      mdctSpectrum[line] = 0;                                                   
    }
  }
}

/*****************************************************************************

    functionname:quantizeLinesWithNoiseShaping
    description: quantizes spectrum lines with error diffusion (noise shaping)
    input: global gain, number of lines to process, spectral data
    output: quantized spectrum

*****************************************************************************/
static void quantizeLinesWithNoiseShaping(const Word16 gain,
                                          const Word16 noOfLines,
                                          const Word32 *mdctSpectrum,
                                          Word16 *quaSpectrum)
{
  Word16 line;
  Word32 error = 0;
  Word16 m = gain&3;
  Word16 g = add(shr(gain,2), 4);

  for (line=0; line<noOfLines; line++) {
    Word32 x_tilde;
    Word16 qua;
    Word32 sa;
    Word16 saShft;
    Word32 iqval;
    Word32 raw_error;
    Word32 max_error;
    Word32 signal_level;

    /* Measure 1: Error Clipping
       Limit previous error to 0.5 * current coefficient magnitude to prevent oscillation.
    */
    signal_level = L_abs(mdctSpectrum[line]);
    max_error = L_shr(signal_level, 1);
    if (error > max_error) error = max_error;
    if (error < -max_error) error = -max_error;

    x_tilde = L_add(mdctSpectrum[line], error);
    sa = L_abs(x_tilde);
    qua = 0;

    if (sa) {
      saShft = etsiopround(L_shr(sa, g));
      if (sub(saShft, quantBorders[0][m]) > 0) {
        if (sub(saShft, quantBorders[1][m]) < 0) {
          qua = 1;
        } else if (sub(saShft, quantBorders[2][m]) < 0) {
          qua = 2;
        } else if (sub(saShft, quantBorders[3][m]) < 0) {
          qua = 3;
        } else {
          qua = quantizeSingleLine(gain, sa);
        }
      }
    }

    if (x_tilde < 0)
      qua = negate(qua);

    quaSpectrum[line] = qua;

    iqval = 0;
    if (qua != 0) {
      iquantizeLines(gain, 1, &qua, &iqval);
    }
    
    raw_error = L_sub(x_tilde, iqval);
    
    /* Measure 2: Adaptive Alpha
       The error feedback weight (alpha) is dynamically reduced as the total error becomes 
       large relative to the signal level.
       alpha = min(0.8, 1.0 / (1.0 + (error/signal)^2))
    */
    if (signal_level > 0) {
        Word32 abs_err = L_abs(raw_error);
        Word32 alpha;
        
        if (abs_err > signal_level) {
            /* (error/signal) > 1 => alpha < 0.5. Using ~0.2 as a safe floor. */
            alpha = 429496730; /* 0.2 in Q31 */
        } else if (abs_err > (signal_level >> 1)) {
            /* 1 > (error/signal) > 0.5 => alpha < 0.8. Using 0.5. */
            alpha = 1073741824; /* 0.5 in Q31 */
        } else {
            /* (error/signal) < 0.5 => alpha is near high limit 0.8. */
            alpha = 1717986918; /* 0.8 in Q31 */
        }
        error = fixmul(raw_error, alpha);
    } else {
        error = 0;
    }
  }
}


/*****************************************************************************

    functionname: QuantizeSpectrum
    description: quantizes the entire spectrum
    returns:
    input: number of scalefactor bands to be quantized, ...
    output: quantized spectrum

*****************************************************************************/
static Word16 getEstimateBits(Word16 v1, Word16 v2)
{
    Word16 a1 = abs_s(v1);
    Word16 a2 = abs_s(v2);
    Word16 bits = 0;
    if (a1 >= 16 || a2 >= 16) {
        /* ESC bits approximation: 
           11-bit escape prefix + sign + ESC length (typically 15-20 bits) */
        if (a1 >= 16) bits += 18;
        if (a2 >= 16) bits += 18;
        return bits + 11;
    }
    bits = huff_ltab11[a1][a2];
    if (v1) bits++;
    if (v2) bits++;
    return bits;
}

static void quantizeLinesRDO(const Word16 gain,
                             const Word16 noOfLines,
                             const Word32 *mdctSpectrum,
                             Word16 *quaSpectrum,
                             Word32 lambda_q16)
{
    Word16 line;
    float lambda = (float)lambda_q16 / 65536.0f;
    
    for (line = 0; line < noOfLines; line += 2) {
        Word16 i;
        Word16 best_q[2] = {0, 0};
        float min_cost = 1e30f;
        
        Word32 spec[2];
        spec[0] = mdctSpectrum[line];
        spec[1] = (line + 1 < noOfLines) ? mdctSpectrum[line+1] : 0;
        
        /* Calculate ideal floating point quantized values */
        float q_ideal[2];
        for (i = 0; i < 2; i++) {
            Word32 sa = L_abs(spec[i]);
            if (sa == 0) {
                q_ideal[i] = 0.0f;
            } else {
                /* Approximate |x|^3/4 * 2^(-3/16*gain) */
                Word16 e = ffr_norm32(sa);
                Word32 x = pow34(L_shl(sa, e));
                Word16 minusFinalExp = add(shl(e, 2), gain);
                minusFinalExp = add(shl(minusFinalExp, 1), minusFinalExp);
                minusFinalExp = add(minusFinalExp, shl(INT_BITS - 1, 4));
                Word16 finalShift = shr(minusFinalExp, 4);
                
                if (finalShift < INT_BITS) {
                    Word32 res = L_shr(fixmul_32x16b(x, pow2tominusNover16[minusFinalExp & 15]), 1);
                    float val = (float)res / (float)(1 << (sub(finalShift, 1)));
                    q_ideal[i] = val;
                } else {
                    q_ideal[i] = 0.0f;
                }
            }
        }
        
        int q_floor[2], q_ceil[2];
        for (i = 0; i < 2; i++) {
            q_floor[i] = (int)floorf(q_ideal[i]);
            q_ceil[i] = q_floor[i] + 1;
            if (q_ceil[i] > MAX_QUANT) q_ceil[i] = MAX_QUANT;
        }
        
        /* Try all 4 combinations for the pair */
        int c0, c1;
        for (c0 = 0; c0 < 2; c0++) {
            for (c1 = 0; c1 < 2; c1++) {
                Word16 test_q[2];
                test_q[0] = (c0 == 0) ? q_floor[0] : q_ceil[0];
                test_q[1] = (c1 == 0) ? q_floor[1] : q_ceil[1];
                
                float dist = 0;
                for (i = 0; i < 2; i++) {
                    float f_spec = (float)spec[i];
                    if (test_q[i] == 0) {
                        dist += f_spec * f_spec;
                    } else {
                        Word32 iq;
                        Word16 tq = test_q[i];
                        iquantizeLines(gain, 1, &tq, &iq);
                        float f_iq = (float)iq;
                        if (f_spec < 0) f_iq = -f_iq;
                        float diff = f_spec - f_iq;
                        dist += diff * diff;
                    }
                }
                
                Word16 bits = getEstimateBits((spec[0] < 0) ? -test_q[0] : test_q[0], 
                                              (spec[1] < 0) ? -test_q[1] : test_q[1]);
                float cost = dist + lambda * (float)bits;
                
                if (cost < min_cost) {
                    min_cost = cost;
                    best_q[0] = test_q[0];
                    best_q[1] = test_q[1];
                }
            }
        }
        
        quaSpectrum[line] = (spec[0] < 0) ? -best_q[0] : best_q[0];
        if (line + 1 < noOfLines)
            quaSpectrum[line+1] = (spec[1] < 0) ? -best_q[1] : best_q[1];
    }
}

void QuantizeSpectrum(Word16 sfbCnt,
                      Word16 maxSfbPerGroup,
                      Word16 sfbPerGroup,
                      Word16 *sfbOffset,
                      Word32 *mdctSpectrum,
                      Word16 globalGain,
                      Word16 *scalefactors,
                      Word16 *quantizedSpectrum,
                      Word16 errorDiffusion,
                      Word32 lambda_q16,
                      Word16 *pnsMask,
                      Word16 *isMask,
                      Word32 *sfbEnergy,
                      Word32 *sfbThreshold)
{
  Word16 sfbOffs, sfb;

  for(sfbOffs=0;sfbOffs<sfbCnt;sfbOffs+=sfbPerGroup) {
    Word16 sfbNext ;
    for (sfb = 0; sfb < maxSfbPerGroup; sfb = sfbNext) {
      Word16 scalefactor = scalefactors[sfbOffs+sfb];                         
      
      /* coalesce sfbs with the same scalefactor */
      for (sfbNext = sfb+1;
           sfbNext < maxSfbPerGroup && scalefactor == scalefactors[sfbOffs+sfbNext];
           sfbNext++) ;

      Word16 gain = sub(globalGain, scalefactor);
      Word16 width = sub(sfbOffset[sfbOffs+sfbNext], sfbOffset[sfbOffs+sfb]);
      Word32 *spec = mdctSpectrum + sfbOffset[sfbOffs+sfb];
      Word16 *qua = quantizedSpectrum + sfbOffset[sfbOffs+sfb];
      Word16 idx = sfbOffs + sfb;

      if ((pnsMask && pnsMask[idx]) || (isMask && isMask[idx])) {
        /* Skip quantization for PNS/IS bands. Their quantizedSpectrum should be 0 or fixed. */
        /* They are handled in noiselessCounter/encodeScaleFactorData. */
      } else {
        if (lambda_q16 > 0) {
          quantizeLinesRDO(gain, width, spec, qua, lambda_q16);
        } else if (errorDiffusion) {
          quantizeLinesWithNoiseShaping(gain, width, spec, qua);
        } else {
          quantizeLines(gain, width, spec, qua);
        }

        /* 
           Noise Gate: 
           If the quantized result has very few non-zero coefficients ("dots") 
           and the energy is below the masking threshold, zero it out completely.
           This reduces clicking artifacts and saves bits in nearly silent regions.
        */
        if (sfbEnergy && sfbThreshold) {
          int n_nz = 0, j;
          for (j = 0; j < width; j++) {
            if (qua[j] != 0) n_nz++;
          }
          if (n_nz > 0 && n_nz <= 2) {
            /* Energy below threshold indicates it should be masked anyway. */
            if (sfbEnergy[idx] < sfbThreshold[idx]) {
              for (j = 0; j < width; j++) qua[j] = 0;
            }
          }
        }
      }
    }
  }
}


/*****************************************************************************

    functionname:calcSfbDist 
    description: quantizes and requantizes lines to calculate distortion
    input:  number of lines to be quantized, ...
    output: distortion

*****************************************************************************/
Word32 calcSfbDist(const Word32 *spec,
                   Word16  sfbWidth,
                   Word16  gain)
{
  Word16 line;
  Word32 dist;
  Word16 m = gain&3;
  Word16 g = add(shr(gain,2), 4);
   /* gain&3 */


  dist = 0;                                     
  for(line=0; line<sfbWidth; line++) {
    
    if (spec[line]) {

      Word16 diff;
      Word32 distSingle;
      Word32 sa;
      Word16 saShft;
      sa = L_abs(spec[line]);
      saShft = etsiopround(L_shr(sa, g));

      
      if (sub(saShft, quantBorders[0][m]) < 0) {
        distSingle = L_shl(L_mult(saShft, saShft), shl(g,1));
      }
      else {
        
        if (sub(saShft, quantBorders[1][m]) < 0) {
          diff = sub(saShft, quantRecon[0][m]);
          distSingle = L_shl(L_mult(diff, diff), shl(g,1));
        }
        else {
          
          if (sub(saShft, quantBorders[2][m]) < 0) {
            diff = sub(saShft, quantRecon[1][m]);
            distSingle = L_shl(L_mult(diff, diff), shl(g,1));
          }
          else {
            
            if (sub(saShft, quantBorders[3][m]) < 0) {
              diff = sub(saShft, quantRecon[2][m]);
              distSingle = L_shl(L_mult(diff, diff), shl(g,1));
            }
            else {
              Word16 qua = quantizeSingleLine(gain, sa);
              Word32 iqval, diff32;
              /* now that we have quantized x, re-quantize it. */
              iquantizeLines(gain, 1, &qua, &iqval);
              diff32 = L_sub(sa, iqval);
              distSingle = fixmul(diff32, diff32);
            }
          }
        }
      }
      dist = L_add(dist, distSingle);
    }
  }

  return dist;
}

#define TRELLIS_STATES 121
#define MAX_GROUPED_SFB_ALLOC 128

/*
   Use static arrays to avoid stack overflow.
   The original code placed ~120KB+ on the stack per call which caused
   intermittent corruption on platforms with limited stack size,
   manifesting as silence or extreme distortion.
*/
static float  trellis_cost[MAX_GROUPED_SFB_ALLOC][TRELLIS_STATES];
static int    trellis_prev[MAX_GROUPED_SFB_ALLOC][TRELLIS_STATES];
static short  trellis_state_scf[MAX_GROUPED_SFB_ALLOC][TRELLIS_STATES];
static float  trellis_D_state[MAX_GROUPED_SFB_ALLOC][TRELLIS_STATES];
static short  trellis_R_state[MAX_GROUPED_SFB_ALLOC][TRELLIS_STATES];
static int    trellis_state_nz[MAX_GROUPED_SFB_ALLOC][TRELLIS_STATES];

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
    Word32 inputLambda,
    Word16 ch,
    Word16 *isMask,
    Word16 *pnsMask,
    Word16 verbose,
    Word32 sampleRate
)
{
    int i, j, sfb, sfbOffs, st;
    Word16 blockIsShort = (sfbPerGroup != sfbCnt) ? 1 : 0;
    Word32 targetLine = ffr_divideWord32(ffr_Integer_Mult(9000, (blockIsShort ? 256 : 2048)), sampleRate);

    int active_sfb_idx[MAX_GROUPED_SFB_ALLOC];
    int num_active = 0;
    
    for(sfbOffs = 0; sfbOffs < sfbCnt; sfbOffs += sfbPerGroup) {
        for (sfb = 0; sfb < maxSfbPerGroup; sfb++) {
            int idx = sfbOffs + sfb;
            if (ch == 1 && isMask && isMask[idx]) {
                continue; /* IS bands have fixed scalefactors (pan values) and independent sf chain */
            }
            if (pnsMask && pnsMask[idx]) {
                continue; /* PNS bands have fixed scalefactors (noise levels) and independent sf chain */
            }
            active_sfb_idx[num_active++] = idx;
        }
    }

    if (num_active == 0) return;
    
    int abs_scf_in[MAX_GROUPED_SFB_ALLOC];
    int scf_best[MAX_GROUPED_SFB_ALLOC];
    
    Word16 gg = *globalGain;
    int min_g = 32767;
    int max_g = -32767;
    for (i = 0; i < num_active; i++) {
        int idx = active_sfb_idx[i];
        int g = gg - scf[idx];
        abs_scf_in[i] = g;
        if (g < min_g) min_g = g;
        if (g > max_g) max_g = g;
    }
    if (min_g > max_g) { min_g = 0; max_g = 0; }
    int range = max_g - min_g;
    int padding = (TRELLIS_STATES - range) / 2;
    if (padding < 0) padding = 0;
    int grid_min = min_g - padding;
    int num_states = range + 2 * padding;
    if (num_states > TRELLIS_STATES) num_states = TRELLIS_STATES;
    if (num_states < 1) num_states = 1;

    float lambda = (inputLambda > 0) ? (float)inputLambda / 65536.0f : 1.0f;
    float lambda_min = 0.0f;
    float lambda_max = 100000.0f;
    
    /* Pre-compute distortion and rate for each (band, state) */
    for (i = 0; i < num_active; i++) {
        int idx = active_sfb_idx[i];
        int width = sfbOffset[idx + 1] - sfbOffset[idx];
        Word32 *spec = mdctSpectrum + sfbOffset[idx];
        Word32 thr = sfbThreshold[idx];
        float thr_f = (thr > 0) ? (float)thr : 1e-6f;
        
        for (st = 0; st < num_states; st++) {
            int test_scf = grid_min + st;
            trellis_state_scf[i][st] = test_scf;
            
            Word16 qua[128];
            quantizeLines(test_scf, width, spec, qua);
            float dist_weight = 1.0f;
            if (idx < 10) dist_weight = 0.95f;
            else if (idx < 25) dist_weight = 1.25f;
            else if (idx > 40) dist_weight = 0.85f;

            Word32 dist = calcSfbDist(spec, width, test_scf);
            float nmr = (float)dist / thr_f * dist_weight;
            
            Word16 maxVal = 0;
            for(j=0; j<width; j++) {
                Word16 av = abs_s(qua[j]);
                if (av > maxVal) maxVal = av;
            }

            /* Strengthened cost function:
               1. Penalize audible distortion (NMR > 1) more heavily than linearly.
               2. Add a penalty for 'spectral holes' - bands quantized to zero that have
                  significant energy relative to the masking threshold. */
            if (nmr > 1.0f) {
                nmr = 1.0f + (nmr - 1.0f) * 1.5f;
            }
            
            if (maxVal == 0) {
                /* Potential spectral hole: check if energy is high enough to be missed */
                Word32 energy = 0;
                for(j=0; j<width; j++) {
                    Word32 s = spec[j];
                    energy = L_add(energy, fixmul(s, s));
                }
                float e_ratio = (float)energy / thr_f;
                if (e_ratio > 1.1f) {
                    /* Variable penalty: deeper hole = higher cost */
                    nmr += 0.25f + 0.15f * e_ratio; 
                }
            }
            
            trellis_D_state[i][st] = nmr;
            
            if (maxVal > MAX_QUANT) {
                trellis_R_state[i][st] = 32767;
                trellis_state_nz[i][st] = 1;
            } else if (maxVal == 0) {
                trellis_R_state[i][st] = 0;
                trellis_state_nz[i][st] = 0;
            } else {
                Word16 bc[12];
                bitCount(qua, width, maxVal, bc);
                Word16 min_b = 32767;
                for(j=1; j<=11; j++) {
                    if (bc[j] != INVALID_BITCOUNT && bc[j] < min_b) {
                        min_b = bc[j];
                    }
                }
                if (min_b == 32767) min_b = 8191;
                trellis_R_state[i][st] = min_b;
                trellis_state_nz[i][st] = 1;
            }
        }
    }

    int iter;
    Word16 best_total_bits = 0;
    int converged = 0;
    int path_found = 0;
    
    for (iter = 0; iter < 12; iter++) {
        if (inputLambda > 0 && iter > 0) break;
        
        for (st = 0; st < num_states; st++) {
            if (trellis_R_state[0][st] == 32767) {
                trellis_cost[0][st] = 1e30f;
            } else {
                trellis_cost[0][st] = trellis_D_state[0][st] + lambda * trellis_R_state[0][st];
            }
            trellis_prev[0][st] = -1;
        }
        
        for (i = 1; i < num_active; i++) {
            for (st = 0; st < num_states; st++) {
                float min_cost = 1e30f;
                int best_p = 0;
                
                if (trellis_R_state[i][st] == 32767) {
                    trellis_cost[i][st] = 1e30f;
                    trellis_prev[i][st] = 0;
                    continue;
                }
                
                for (j = 0; j < num_states; j++) {
                    float p_cost = trellis_cost[i-1][j];
                    if (p_cost >= 1e29f) continue;
                    
                    int delta = trellis_state_scf[i][st] - trellis_state_scf[i-1][j];
                    int r_delta = 0;
                    
                    if (trellis_state_nz[i][st]) {
                        /* Current band is non-zero */
                        if (abs(delta) <= CODE_BOOK_SCF_LAV) {
                            r_delta = bitCountScalefactorDelta(delta);
                        } else {
                            continue;
                        }
                    } else {
                        /* Current band quantizes to zero.
                           The bitstream encoder skips its scalefactor.
                           Bind to same state so subsequent non-zero bands
                           compute delta against the correct predecessor. */
                        if (delta != 0) {
                            continue;
                        } else {
                            r_delta = 0;
                        }
                    }
                    
                    float trans_cost = p_cost + trellis_D_state[i][st] + lambda * ((float)trellis_R_state[i][st] + (float)r_delta);
                    if (trans_cost < min_cost) {
                        min_cost = trans_cost;
                        best_p = j;
                    }
                }
                trellis_cost[i][st] = min_cost;
                trellis_prev[i][st] = best_p;
            }
        }
        
        float min_final_cost = 1e30f;
        int best_st = 0;
        
        for (st = 0; st < num_states; st++) {
            if (trellis_cost[num_active-1][st] < min_final_cost) {
                min_final_cost = trellis_cost[num_active-1][st];
                best_st = st;
            }
        }
        
        /* Traceback: if no valid path found, keep original scf */
        if (min_final_cost >= 1e29f) {
            break;
        }
        
        path_found = 1;
        
        int curr_sfb_idx = num_active - 1;
        int curr_st = best_st;
        while (curr_sfb_idx >= 0) {
            scf_best[curr_sfb_idx] = trellis_state_scf[curr_sfb_idx][curr_st];
            curr_st = trellis_prev[curr_sfb_idx][curr_st];
            curr_sfb_idx--;
        }
        
        int total_spec_bits = 0;
        int total_scf_bits = 0;
        int prev_nz_sf = -1;
        
        for (i = 0; i < num_active; i++) {
            int nz = 0;
            for (st = 0; st < num_states; st++) {
                if (trellis_state_scf[i][st] == scf_best[i]) {
                    total_spec_bits += trellis_R_state[i][st];
                    nz = trellis_state_nz[i][st];
                    break;
                }
            }
            if (nz) {
                if (prev_nz_sf != -1) {
                    int delta = scf_best[i] - prev_nz_sf;
                    if (abs(delta) <= CODE_BOOK_SCF_LAV) {
                        total_scf_bits += bitCountScalefactorDelta(delta);
                    } else {
                        total_scf_bits += 32767;
                    }
                }
                prev_nz_sf = scf_best[i];
            }
        }
        
        Word16 total_bits = total_spec_bits + total_scf_bits;
        best_total_bits = total_bits;
        
        int target = targetBits;
        if (target > 100) target -= 50; /* leave room for side info */
        
        if (total_bits > target) {
            lambda_min = lambda;
            lambda = (lambda + lambda_max) * 0.5f;
            if (lambda > 90000.0f) break;
        } else if (total_bits < target - 20) {
            lambda_max = lambda;
            lambda = (lambda + lambda_min) * 0.5f;
        } else {
            /* close enough to target */
            converged = 1;
            break;
        }
    }
    
    if (!path_found) {
        return;
    }
    
    Word16 max_scf = MIN_16;
    for (i = 0; i < num_active; i++) {
        Word16 sv = scf_best[i];
        if (sv > max_scf) max_scf = sv;
    }
    
    /*
       Safety: clamp the globalGain change to prevent extreme jumps.
       If the trellis wants to move globalGain by more than 40 from
       the input value, something went wrong  Efall back to original.
    */
    if (max_scf != MIN_16) {
        int gain_delta = max_scf - (int)gg;
        if (gain_delta > 40 || gain_delta < -40) {
            /* Trellis diverged  Ekeep the original scalefactors */
            return;
        }
        *globalGain = max_scf;
    } else {
        /* No valid solution found  Ekeep original */
        return;
    }
    
    for (i = 0; i < num_active; i++) {
        int idx = active_sfb_idx[i];
        Word16 new_scf = max_scf - scf_best[i];
        /* Clamp scf to valid range [0, 255] */
        if (new_scf < 0) new_scf = 0;
        if (new_scf > 255) new_scf = 255;

        scf[idx] = new_scf;
    }

    if (verbose) {
        fprintf(stderr, "Ch %d: Trellis RDO: GG %3d, Bits %5d (target %5d), Lambda %.2f\n", 
                ch, *globalGain, best_total_bits, targetBits, lambda);
    }
}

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
)
{
    int sfbOffs, sfb;
    float lambda = (inputLambda > 0) ? (float)inputLambda / 65536.0f : 1.0f;
    Word16 msMaskTrueSomewhere = 0;
    Word16 msMaskFalseSomewhere = 0;

    /* Determine minimum SFB for IS (protect low frequencies from IS artifacts).
       Enforce IS only for frequencies above 9.0 kHz as requested. */
    Word16 blockIsShort = (sfbPerGroup != sfbCnt) ? 1 : 0;
    Word32 targetLine = ffr_divideWord32(ffr_Integer_Mult(12000, (blockIsShort ? 256 : 2048)), sampleRate);
    Word16 sfmin_is = 0;

    while (sfmin_is < maxSfbPerGroup && (Word32)sfbOffset[sfmin_is] < targetLine) {
        sfmin_is++;
    }

    for(sfbOffs = 0; sfbOffs < sfbCnt; sfbOffs += sfbPerGroup) {
        for (sfb = 0; sfb < maxSfbPerGroup; sfb++) {
            isMask[sfbOffs + sfb] = 0;
        }
    }

    for(sfbOffs = 0; sfbOffs < sfbCnt; sfbOffs += sfbPerGroup) {
        for (sfb = 0; sfb < maxSfbPerGroup; sfb++) {
            int idx = sfbOffs + sfb;

            /* Skip bands where PNS is active on either channel from MS/IS decision */
            if ((pnsMaskLeft && pnsMaskLeft[idx]) || (pnsMaskRight && pnsMaskRight[idx])) {
                msMask[idx] = 0;
                continue;
            }

            int width = sfbOffset[idx + 1] - sfbOffset[idx];
            int j;
            Word32 *specL = mdctSpectrumLeft + sfbOffset[idx];
            Word32 *specR = mdctSpectrumRight + sfbOffset[idx];
            Word32 thrL = sfbThresholdLeft[idx];
            Word32 thrR = sfbThresholdRight[idx];
            float thrL_f = (thrL > 0) ? (float)thrL : 1e-6f;
            float thrR_f = (thrR > 0) ? (float)thrR : 1e-6f;

            /* Absolute gain for L and R */
            Word16 gainL = globalGainLeft - scfLeft[idx];
            Word16 gainR = globalGainRight - scfRight[idx];
            
            Word16 quaL[128];
            Word16 quaR[128];
            quantizeLines(gainL, width, specL, quaL);
            quantizeLines(gainR, width, specR, quaR);
            
            Word32 distL = calcSfbDist(specL, width, gainL);
            Word32 distR = calcSfbDist(specR, width, gainR);
            
            Word16 maxValL = 0, maxValR = 0;
            for(j=0; j<width; j++) {
                if (abs_s(quaL[j]) > maxValL) maxValL = abs_s(quaL[j]);
                if (abs_s(quaR[j]) > maxValR) maxValR = abs_s(quaR[j]);
            }
            
            float distL_f = (float)distL / thrL_f;
            float distR_f = (float)distR / thrR_f;
            if (distL_f > 1.0f) distL_f = 1.0f + (distL_f - 1.0f) * 1.5f;
            if (distR_f > 1.0f) distR_f = 1.0f + (distR_f - 1.0f) * 1.5f;

            float f_weight = 1.0f;
            if (idx < 10) f_weight = 0.95f;
            else if (idx < 28) f_weight = 1.20f;
            else if (idx > 42) f_weight = 0.80f;
            
            /* Increase distortion weight for short windows to combat pre-echo */
            if (blockIsShort) f_weight *= 1.1f;

            float costLR = (distL_f + distR_f) * f_weight;
            Word16 bcL[12], bcR[12];
            int bitsL = 0, bitsR = 0;
            if (maxValL > MAX_QUANT || maxValR > MAX_QUANT) {
                costLR += 1e30f;
            } else {
                if (maxValL > 0) {
                    bitCount(quaL, width, maxValL, bcL);
                    int minB = 32767;
                    for(j=1; j<=11; j++) if (bcL[j] != INVALID_BITCOUNT && bcL[j] < minB) minB = bcL[j];
                    if (minB == 32767) minB = 8191;
                    bitsL = minB;
                } else if (thrL_f < 100000.0f) {
                    /* Spectral hole check for LR */
                    Word32 en = 0;
                    for(j=0; j<width; j++) en = L_add(en, fixmul(specL[j], specL[j]));
                    float erat = (float)en / thrL_f;
                    if (erat > 1.1f) costLR += (0.2f + 0.1f * erat) * f_weight;
                }
                if (maxValR > 0) {
                    bitCount(quaR, width, maxValR, bcR);
                    int minB = 32767;
                    for(j=1; j<=11; j++) if (bcR[j] != INVALID_BITCOUNT && bcR[j] < minB) minB = bcR[j];
                    if (minB == 32767) minB = 8191;
                    bitsR = minB;
                } else if (thrR_f < 100000.0f) {
                    Word32 en = 0;
                    for(j=0; j<width; j++) en = L_add(en, fixmul(specR[j], specR[j]));
                    float erat = (float)en / thrR_f;
                    if (erat > 1.1f) costLR += (0.2f + 0.1f * erat) * f_weight;
                }
                costLR += lambda * (float)(bitsL + bitsR);
            }
            
            /* M and S */
            Word32 specM[128], specS[128];
            for(j=0; j<width; j++) {
                Word32 l = L_shr(specL[j], 1);
                Word32 r = L_shr(specR[j], 1);
                specM[j] = L_add(l, r);
                specS[j] = L_sub(l, r);
            }
            
            Word16 gainM = (gainL > gainR) ? gainL : gainR;
            Word16 gainS = (gainL > gainR) ? gainL : gainR;
            Word32 minThr = (thrL < thrR) ? thrL : thrR;
            float minThr_f = (minThr > 0) ? (float)minThr : 1e-6f;
            
            Word16 quaM[128];
            Word16 quaS[128];
            quantizeLines(gainM, width, specM, quaM);
            quantizeLines(gainS, width, specS, quaS);
            
            Word32 distM = calcSfbDist(specM, width, gainM);
            Word32 distS = calcSfbDist(specS, width, gainS);
            
            Word16 maxValM = 0, maxValS = 0;
            for(j=0; j<width; j++) {
                if (abs_s(quaM[j]) > maxValM) maxValM = abs_s(quaM[j]);
                if (abs_s(quaS[j]) > maxValS) maxValS = abs_s(quaS[j]);
            }
            
            float distM_f = (float)distM / minThr_f;
            float distS_f = (float)distS / minThr_f;
            if (distM_f > 1.0f) distM_f = 1.0f + (distM_f - 1.0f) * 1.5f;
            if (distS_f > 1.0f) distS_f = 1.0f + (distS_f - 1.0f) * 1.5f;

            float costMS = (distM_f + distS_f) * f_weight;
            int bitsM = 0, bitsS = 0;
            if (maxValM > MAX_QUANT || maxValS > MAX_QUANT) {
                costMS += 1e30f;
            } else {
                if (maxValM > 0) {
                    bitCount(quaM, width, maxValM, bcL);
                    int minB = 32767;
                    for(j=1; j<=11; j++) if (bcL[j] != INVALID_BITCOUNT && bcL[j] < minB) minB = bcL[j];
                    if (minB == 32767) minB = 8191;
                    bitsM = minB;
                } else {
                    Word32 en = 0;
                    for(j=0; j<width; j++) en = L_add(en, fixmul(specM[j], specM[j]));
                    float erat = (float)en / minThr_f;
                    if (erat > 1.1f) costMS += (0.2f + 0.1f * erat) * f_weight;
                }
                if (maxValS > 0) {
                    bitCount(quaS, width, maxValS, bcR);
                    int minB = 32767;
                    for(j=1; j<=11; j++) if (bcR[j] != INVALID_BITCOUNT && bcR[j] < minB) minB = bcR[j];
                    if (minB == 32767) minB = 8191;
                    bitsS = minB;
                } else {
                    Word32 en = 0;
                    for(j=0; j<width; j++) en = L_add(en, fixmul(specS[j], specS[j]));
                    float erat = (float)en / minThr_f;
                    if (erat > 1.1f) costMS += (0.2f + 0.1f * erat) * f_weight;
                }
                costMS += lambda * (float)(bitsM + bitsS);
            }
            
            /* IS Mode Evaluation - only for SFBs above sfmin_is (protect low freq) */
            float costIS = 1e30f;
            int is_hcb = 0;
            int is_pan = 0;
            Word32 specIS[128];

            /* sfb here is the SFB index within the group (0-based) */
            if (sfb >= sfmin_is && !noIntensityStereo) {
                float enrgl=0, enrgr=0, enrgs=0, enrgd=0;
                for(j=0; j<width; j++) {
                    float lx = (float)specL[j];
                    float rx = (float)specR[j];
                    float sum = lx + rx;
                    float diff = lx - rx;
                    enrgl += lx*lx;
                    enrgr += rx*rx;
                    enrgs += sum*sum;
                    enrgd += diff*diff;
                }
                float efix = enrgl + enrgr;
                float vfix = 0;

                if (efix > 0) {
                    /* libfaac isthr calculation: phthr = 1.0 / isthr where isthr = 0.18/(q*q)+1
                       For quality=1.0: isthr ~= 1.18, phthr ~= 0.847
                       ethr = (sqrt(enrgl)+sqrt(enrgr))^2 * phthr */
                    float ethr = (float)(sqrt(enrgl) + sqrt(enrgr));
                    ethr *= ethr;
                    ethr *= 0.847f; /* phthr for quality=1.0 */

                    if (enrgs >= ethr) {
                        is_hcb = 15; /* HCB_INTENSITY (in-phase) */
                        vfix = (float)sqrt(efix / enrgs);
                    } else if (enrgd >= ethr) {
                        is_hcb = 14; /* HCB_INTENSITY2 (out-of-phase) */
                        vfix = (float)sqrt(efix / enrgd);
                    }

                    if (is_hcb) {
                        const float step = 10.0f / 1.50515f;
                        int is_sf = (int)lrintf((float)(log10(enrgl / efix) * step));
                        is_pan = (int)lrintf((float)(log10(enrgr / efix) * step)) - is_sf;

                        if (is_pan > 30 || is_pan < -30) {
                            is_hcb = 0; /* out of range, can't use IS */
                        }
                    }

                    if (is_hcb) {
                        for(j=0; j<width; j++) {
                            float s = (is_hcb == 15) ? ((float)specL[j] + (float)specR[j])
                                                     : ((float)specL[j] - (float)specR[j]);
                            specIS[j] = (Word32)(s * vfix);
                        }
                        
                        Word16 gainIS = gainM; 
                        Word16 quaIS[128];
                        quantizeLines(gainIS, width, specIS, quaIS);
                        Word32 distIS_val = calcSfbDist(specIS, width, gainIS); 
                        float nmrIS = (float)distIS_val / minThr_f;
                        if (nmrIS > 1.0f) nmrIS = 1.0f + (nmrIS - 1.0f) * 1.5f;
                        
                        costIS = nmrIS * f_weight; 
                        
                        Word16 maxValIS = 0;
                        for(j=0; j<width; j++) if(abs_s(quaIS[j]) > maxValIS) maxValIS = abs_s(quaIS[j]);
                        int bitsIS = 0;
                        if (maxValIS > 0 && maxValIS <= MAX_QUANT) {
                            Word16 bc[12];
                            bitCount(quaIS, width, maxValIS, bc);
                            int minB = 32767;
                            for(j=1; j<=11; j++) if (bc[j]!=INVALID_BITCOUNT && bc[j]<minB) minB = bc[j];
                            if(minB == 32767) minB = 8191;
                            bitsIS = minB;
                        } else if (maxValIS == 0) {
                            Word32 en = 0;
                            for(j=0; j<width; j++) en = L_add(en, fixmul(specIS[j], specIS[j]));
                            float erat = (float)en / minThr_f;
                            if (erat > 1.1f) costIS += (0.2f + 0.1f * erat) * f_weight;
                        } else if (maxValIS > MAX_QUANT) {
                            costIS = 1e30f;
                        }
                        /* IS saves all right-channel spectral bits, only costs IS sf delta */
                        bitsIS += 9; /* approximate IS scalefactor overhead */
                        costIS += lambda * (float)bitsIS;
                        costIS += 0.05f; /* Small bias against IS to preserve stereo width */
                    }
                }
            }
            
            if (is_hcb && costIS < costLR && costIS < costMS) {
                isMask[idx] = is_hcb;
                msMask[idx] = 0;
                msMaskFalseSomewhere = 1;
                /* Replace left channel with IS combined signal */
                for(j=0; j<width; j++) {
                    specL[j] = specIS[j];
                    specR[j] = 0;
                }
                sfbThresholdLeft[idx] = minThr;
                sfbThresholdRight[idx] = minThr; 
                /* Left channel scalefactor: normal quantization scf */
                scfLeft[idx] = globalGainLeft - gainM;
                if (scfLeft[idx] < 0) scfLeft[idx] = 0;
                if (scfLeft[idx] > 255) scfLeft[idx] = 255;
                /* Right channel scalefactor: raw IS position value (-pan).
                   This matches libfaac's cr->sf[sfcnt] = -pan convention.
                   The encoder's IS sf chain (lastValIs=0) computes deltas from these. */
                scfRight[idx] = -is_pan;
            }
            else if (costMS < costLR) {
                isMask[idx] = 0;
                msMask[idx] = 1;
                msMaskTrueSomewhere = 1;
                for(j=0; j<width; j++) {
                    specL[j] = specM[j];
                    specR[j] = specS[j];
                }
                sfbThresholdLeft[idx] = minThr;
                sfbThresholdRight[idx] = minThr;
                
                scfLeft[idx] = globalGainLeft - gainM;
                scfRight[idx] = globalGainRight - gainS;
                
                if (scfLeft[idx] < 0) scfLeft[idx] = 0;
                if (scfLeft[idx] > 255) scfLeft[idx] = 255;
                if (scfRight[idx] < 0) scfRight[idx] = 0;
                if (scfRight[idx] > 255) scfRight[idx] = 255;
            } else {
                isMask[idx] = 0;
                msMask[idx] = 0;
                msMaskFalseSomewhere = 1;
            }
        }
    }
    
    if ( msMaskTrueSomewhere ) {
        if(msMaskFalseSomewhere ) {
            *msDigest = 1; /* SI_MS_MASK_SOME */
        } else {
            *msDigest = 2; /* SI_MS_MASK_ALL */
        }
    } else {
        *msDigest = 0;     /* SI_MS_MASK_NONE */
    }

    if (verbose) {
        int nMS = 0, nIS = 0;
        int idx;
        for(sfbOffs = 0; sfbOffs < sfbCnt; sfbOffs += sfbPerGroup) {
            for (sfb = 0; sfb < maxSfbPerGroup; sfb++) {
                idx = sfbOffs + sfb;
                if (msMask[idx]) nMS++;
                if (isMask[idx]) nIS++;
            }
        }
        fprintf(stderr, "Stereo RDO: MS bands %2d, IS bands %2d, Digest %d\n", nMS, nIS, *msDigest);
    }
}

