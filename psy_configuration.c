/*
   Psychoacoustic configuration
   改良版: 高域マスキング改善、MinSNR高域緩和、拡散関数チューニング
*/
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include "psy_configuration.h"
#include "adj_thr.h"
#include "aac_rom.h"
#include "count.h"

#define BARC_SCALE 100

static const Word16 ABS_LEV = 20;

/* 高域（20kHz付近）の静寂閾値を緩和
 * 元: ...20, 30
 * 改: ...20, 25  ← 最高域を少し緩める */
static const Word16 BARC_THR_QUIET[] = {15, 10,  7,  2,  0,  0,  0,  0,  0,  0,
                                         0,  0,  0,  0,  0,  0,  0,  0,  0,  0,
                                         3,  5, 10, 20, 25};

static const Word16 max_bark = 24;
static const Word16 maskLow  = 30;
static const Word16 maskHigh = 15;
static const Word16 c_ratio  = 0x0029;

static const Word16 maskLowSprEnLong         = 30;
static const Word16 maskHighSprEnLong        = 20;
static const Word16 maskHighSprEnLongLowBr   = 15;
static const Word16 maskLowSprEnShort        = 20;
static const Word16 maskHighSprEnShort       = 15;

/* 高域SFBインデックス閾値（44.1kHz時のおよその対応）
 * sfb ~35 : 14kHz付近
 * sfb ~40 : 17kHz付近
 * sfb ~45 : 20kHz付近 */
#define HIGH_FREQ_SFB_START  35
#define HIGH_FREQ_SFB_MID    40
#define HIGH_FREQ_SFB_TOP    45

static Word16 initSfbTable(Word32 sampleRate, Word16 blockType,
                           Word16 *sfbOffset, Word16 *sfbCnt)
{
    const Word16 *sfbParam = 0;
    UWord16 i;
    Word16 specStartOffset, specLines = 0;

    for (i = 0; srInfo[i].samp_rate != -1; i++) {
        if (L_sub(srInfo[i].samp_rate, sampleRate) == 0) {
            switch (blockType) {
            case LONG_WINDOW:
            case START_WINDOW:
            case STOP_WINDOW:
                sfbParam  = srInfo[i].sblim;
                specLines = FRAME_LEN_LONG;
                break;
            case SHORT_WINDOW:
                sfbParam  = srInfo[i].sbs;
                specLines = FRAME_LEN_SHORT;
                break;
            }
            break;
        }
    }

    if (sfbParam == 0) return 1;

    *sfbCnt = 0;
    specStartOffset = 0;

    do {
        sfbOffset[*sfbCnt] = specStartOffset;
        specStartOffset = add(specStartOffset, sfbParam[*sfbCnt]);
        *sfbCnt = add(*sfbCnt, 1);
    } while (sub(specStartOffset, specLines) < 0);

    sfbOffset[*sfbCnt] = specStartOffset;
    return 0;
}

static Word16 atan_1000(Word32 val)
{
    Word32 y;
    if (L_sub(val, 1000) < 0) {
        y = extract_l(ffr_divideWord32(
                ffr_Integer_Mult(1000, val),
                L_add(1000, ffr_divideWord32(
                        ffr_Integer_Mult(val, val), 3560))));
    } else {
        y = L_sub(1571, ffr_divideWord32(
                ffr_Integer_Mult(1000, val),
                L_add(281, ffr_divideWord32(
                        ffr_Integer_Mult(val, val), 1000))));
    }
    return extract_l(y);
}

static Word16 BarcLineValue(Word16 noOfLines, Word16 fftLine,
                            Word32 samplingFreq)
{
    Word32 center_freq, temp, bvalFFTLine;

    center_freq = ffr_divideWord32(
            ffr_Integer_Mult(fftLine, samplingFreq),
            shl(noOfLines, 1));
    temp = atan_1000(ffr_divideWord32(
            L_shl(center_freq, 2), (3 * 10)));
    bvalFFTLine = ffr_divideWord32(
            L_add(ffr_Integer_Mult(
                      26600,
                      atan_1000(ffr_divideWord32(
                              ffr_Integer_Mult(center_freq, 76), 100))),
                  ffr_Integer_Mult(7, ffr_Integer_Mult16x16(temp, temp))),
            ffr_divideWord32(2 * 1000 * 1000, BARC_SCALE));

    return extract_l(bvalFFTLine);
}

static void initThrQuiet(Word16  numPb,
                         Word16 *pbOffset,
                         Word16 *pbBarcVal,
                         Word32 *pbThresholdQuiet)
{
    Word16 i;
    Word16 barcThrQuiet;

    for (i = 0; i < numPb; i++) {
        Word16 bv1, bv2;

        if (i > 0)
            bv1 = shr(add(pbBarcVal[i], pbBarcVal[i - 1]), 1);
        else
            bv1 = shr(pbBarcVal[i], 1);

        if (sub(i, sub(numPb, 1)) < 0)
            bv2 = shr(add(pbBarcVal[i], pbBarcVal[i + 1]), 1);
        else
            bv2 = pbBarcVal[i];

        bv1 = S_min(ffr_Short_Div(bv1, BARC_SCALE), max_bark);
        bv2 = S_min(ffr_Short_Div(bv2, BARC_SCALE), max_bark);

        barcThrQuiet = S_min(BARC_THR_QUIET[bv1], BARC_THR_QUIET[bv2]);

        pbThresholdQuiet[i] = ffr_Integer_Mult(
                ffr_pow2_xy(
                        L_add(ffr_Integer_Mult16x16(
                                      sub(barcThrQuiet, ABS_LEV), 100),
                              301 * (14 + 2 * LOG_NORM_PCM)),
                        301),
                sub(pbOffset[i + 1], pbOffset[i]));
    }
}

static void initSpreading(Word16  numPb,
                          Word16 *pbBarcValue,
                          Word16 *pbMaskLoFactor,
                          Word16 *pbMaskHiFactor,
                          Word16 *pbMaskLoFactorSprEn,
                          Word16 *pbMaskHiFactorSprEn,
                          const Word32 bitrate,
                          const Word16 blockType)
{
    Word16 i;
    Word16 maskLowSprEn, maskHighSprEn;

    if (sub(blockType, SHORT_WINDOW) != 0) {
        maskLowSprEn = maskLowSprEnLong;
        if (L_sub(bitrate, 22000) > 0)
            maskHighSprEn = maskHighSprEnLong;
        else
            maskHighSprEn = maskHighSprEnLongLowBr;
    } else {
        maskLowSprEn  = maskLowSprEnShort;
        maskHighSprEn = maskHighSprEnShort;
    }

    for (i = 0; i < numPb; i++) {
        if (i > 0) {
            Word32 dbVal;
            Word16 dbark = sub(pbBarcValue[i], pbBarcValue[i - 1]);

            /* 高域では上方拡散を強める
             * maskHighを高域で小さくすることで
             * 隣接帯域へのマスキングが強くなり
             * 高域ノイズが聞こえにくくなる */
            Word16 effectiveMaskHigh = maskHigh;
            Word16 effectiveMaskHighSprEn = maskHighSprEn;

            if (sub(i, HIGH_FREQ_SFB_START) > 0) {
                /* 14kHz以上：上方拡散を段階的に強める */
                Word16 freqBoost = S_min(
                    shr(sub(i, HIGH_FREQ_SFB_START), 1), 5);
                effectiveMaskHigh    = sub(maskHigh,    freqBoost);
                effectiveMaskHighSprEn = sub(maskHighSprEn, freqBoost);
                /* 下限クリップ */
                if (effectiveMaskHigh < 8)    effectiveMaskHigh = 8;
                if (effectiveMaskHighSprEn < 8) effectiveMaskHighSprEn = 8;
            }

            dbVal = ffr_Integer_Mult16x16(effectiveMaskHigh, dbark);
            pbMaskHiFactor[i] = etsiopround(
                    ffr_pow2_xy(L_negate(dbVal),
                                (Word32)(10 * BARC_SCALE / 3.3219)));

            dbVal = ffr_Integer_Mult16x16(maskLow, dbark);
            pbMaskLoFactor[i - 1] = etsiopround(
                    ffr_pow2_xy(L_negate(dbVal),
                                (Word32)(10 * BARC_SCALE / 3.3219)));

            dbVal = ffr_Integer_Mult16x16(effectiveMaskHighSprEn, dbark);
            pbMaskHiFactorSprEn[i] = etsiopround(
                    ffr_pow2_xy(L_negate(dbVal),
                                (Word32)(10 * BARC_SCALE / 3.3219)));

            dbVal = ffr_Integer_Mult16x16(maskLowSprEn, dbark);
            pbMaskLoFactorSprEn[i - 1] = etsiopround(
                    ffr_pow2_xy(L_negate(dbVal),
                                (Word32)(10 * BARC_SCALE / 3.3219)));
        } else {
            pbMaskHiFactor[i]      = 0;
            pbMaskLoFactor[numPb - 1] = 0;
            pbMaskHiFactorSprEn[i]    = 0;
            pbMaskLoFactorSprEn[numPb - 1] = 0;
        }
    }
}

static void initBarcValues(Word16  numPb,
                           Word16 *pbOffset,
                           Word16  numLines,
                           Word32  samplingFrequency,
                           Word16 *pbBval)
{
    Word16 i;
    Word16 pbBval0 = 0, pbBval1;

    for (i = 0; i < numPb; i++) {
        pbBval1   = BarcLineValue(numLines, pbOffset[i + 1], samplingFrequency);
        pbBval[i] = shr(add(pbBval0, pbBval1), 1);
        pbBval0   = pbBval1;
    }
}

static void initMinSnr(const Word32  bitrate,
                       const Word32  samplerate,
                       const Word16  numLines,
                       const Word16 *sfbOffset,
                       const Word16 *pbBarcVal,
                       const Word16  sfbActive,
                       Word16       *sfbMinSnr)
{
    Word16 sfb;
    Word16 barcWidth;
    Word16 pePerWindow;
    Word32 pePart;
    Word32 snr;
    Word16 pbVal0 = 0, pbVal1;

    pePerWindow = bits2pe(extract_l(
            ffr_divideWord32(
                    ffr_Integer_Mult(bitrate, numLines),
                    samplerate)));

    for (sfb = 0; sfb < sfbActive; sfb++) {

        pbVal1    = sub(shl(pbBarcVal[sfb], 1), pbVal0);
        barcWidth = sub(pbVal1, pbVal0);
        pbVal0    = pbVal1;

        pePart = ffr_divideWord32(
                ffr_Integer_Mult(
                        ffr_Integer_Mult16x16(pePerWindow, 24),
                        ffr_Integer_Mult16x16(max_bark, barcWidth)),
                ffr_Integer_Mult16x16(
                        pbBarcVal[sfbActive - 1],
                        sub(sfbOffset[sfb + 1], sfbOffset[sfb])));

        pePart = L_min(pePart, 8400);
        pePart = L_max(pePart, 1400);

        snr = L_sub(ffr_pow2_xy(L_sub(pePart, 16 * 1000), 1000),
                    0x0000c000);
        snr = ffr_div32_32(0x00008000, snr);

        /* 上限: -1dB（元と同じ） */
        snr = L_min(snr, 0x66666666);

        /* 下限: 高域ほど緩和
         * 元:  -25dB (0x00624dd3) 全帯域一律
         * 改:  低域  -25dB
         *      14kHz -20dB
         *      17kHz -15dB
         *      20kHz -10dB */
        {
            Word32 snrFloor;
            if (sub(sfb, HIGH_FREQ_SFB_TOP) > 0)
                snrFloor = 0x0287A26C; /* -10dB */
            else if (sub(sfb, HIGH_FREQ_SFB_MID) > 0)
                snrFloor = 0x00F9DC96; /* -15dB */
            else if (sub(sfb, HIGH_FREQ_SFB_START) > 0)
                snrFloor = 0x0099999A; /* -20dB */
            else
                snrFloor = 0x00624dd3; /* -25dB (元の値) */

            snr = L_max(snr, snrFloor);
        }

        sfbMinSnr[sfb] = etsiopround(snr);
    }
}

Word16 InitPsyConfigurationLong(Word32 bitrate,
                                Word32 samplerate,
                                Word16 bandwidth,
                                PSY_CONFIGURATION_LONG *psyConf)
{
    Word16 sfb;
    Word16 sfbBarcVal[MAX_SFB_LONG];

    if (initSfbTable(samplerate, LONG_WINDOW,
                     psyConf->sfbOffset, &(psyConf->sfbCnt)))
        return 1;

    initBarcValues(psyConf->sfbCnt, psyConf->sfbOffset,
                   psyConf->sfbOffset[psyConf->sfbCnt],
                   samplerate, sfbBarcVal);

    initThrQuiet(psyConf->sfbCnt, psyConf->sfbOffset,
                 sfbBarcVal, psyConf->sfbThresholdQuiet);

    initSpreading(psyConf->sfbCnt, sfbBarcVal,
                  psyConf->sfbMaskLowFactor,
                  psyConf->sfbMaskHighFactor,
                  psyConf->sfbMaskLowFactorSprEn,
                  psyConf->sfbMaskHighFactorSprEn,
                  bitrate, LONG_WINDOW);

    psyConf->ratio = c_ratio;
    psyConf->maxAllowedIncreaseFactor   = 22938; /* 1.4 Q14 */
    psyConf->minRemainingThresholdFactor = 0x2000;
    psyConf->clipEnergy = 0x77359400;

    psyConf->lowpassLine = extract_l(ffr_divideWord32(
            ffr_Integer_Mult(bandwidth, L_shl(FRAME_LEN_LONG, 1)),
            samplerate));

    for (sfb = 0; sfb < psyConf->sfbCnt; sfb++) {
        if (sub(psyConf->sfbOffset[sfb], psyConf->lowpassLine) >= 0)
            break;
    }
    psyConf->sfbActive = sfb;

    initMinSnr(bitrate, samplerate,
               psyConf->sfbOffset[psyConf->sfbCnt],
               psyConf->sfbOffset, sfbBarcVal,
               psyConf->sfbActive, psyConf->sfbMinSnr);

    return 0;
}

Word16 InitPsyConfigurationShort(Word32 bitrate,
                                 Word32 samplerate,
                                 Word16 bandwidth,
                                 PSY_CONFIGURATION_SHORT *psyConf)
{
    Word16 sfb;
    Word16 sfbBarcVal[MAX_SFB_SHORT];

    if (initSfbTable(samplerate, SHORT_WINDOW,
                     psyConf->sfbOffset, &(psyConf->sfbCnt)))
        return 1;

    initBarcValues(psyConf->sfbCnt, psyConf->sfbOffset,
                   psyConf->sfbOffset[psyConf->sfbCnt],
                   samplerate, sfbBarcVal);

    initThrQuiet(psyConf->sfbCnt, psyConf->sfbOffset,
                 sfbBarcVal, psyConf->sfbThresholdQuiet);

    initSpreading(psyConf->sfbCnt, sfbBarcVal,
                  psyConf->sfbMaskLowFactor,
                  psyConf->sfbMaskHighFactor,
                  psyConf->sfbMaskLowFactorSprEn,
                  psyConf->sfbMaskHighFactorSprEn,
                  bitrate, SHORT_WINDOW);

    psyConf->ratio = c_ratio;
    psyConf->maxAllowedIncreaseFactor   = 22938; /* 1.4 Q14 */
    psyConf->minRemainingThresholdFactor = 0x2000;
    psyConf->clipEnergy = 0x01dcd650;

    psyConf->lowpassLine = extract_l(ffr_divideWord32(
            ffr_Integer_Mult(bandwidth, L_shl(FRAME_LEN_SHORT, 1)),
            samplerate));

    for (sfb = 0; sfb < psyConf->sfbCnt; sfb++) {
        if (sub(psyConf->sfbOffset[sfb], psyConf->lowpassLine) >= 0)
            break;
    }
    psyConf->sfbActive = sfb;

    initMinSnr(bitrate, samplerate,
               psyConf->sfbOffset[psyConf->sfbCnt],
               psyConf->sfbOffset, sfbBarcVal,
               psyConf->sfbActive, psyConf->sfbMinSnr);

    return 0;
}