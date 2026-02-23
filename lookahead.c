/*
   Look-ahead analysis for energy and attack prediction
   改良版: サブバンドエネルギー分析、ヒステリシス、多段検出
*/
#include "lookahead.h"
#include "ffr.h"
#include "count.h"

/* アタック検出パラメータ */
#define ATTACK_ENERGY_THRESH     1000
#define ATTACK_PEAK_RATIO_SHIFT  2      /* peak^2 > energy << 2 (4倍) */
#define ATTACK_HP_RATIO_SHIFT    1      /* hpEnergy > energy << 1 (2倍) */

/* サブバンド分割数 */
#define NUM_SUBBANDS             4

/* サブバンドエネルギー比閾値 (Q15)
 * 特定サブバンドが全体の60%以上を占めたらアタック */
#define SUBBAND_ATTACK_THRESH    0x4CCC  /* 0.6 Q15 */

/* ヒステリシス：アタック後Nフレームは維持 */
#define ATTACK_HOLD_FRAMES       2

/* エネルギー上昇比閾値 (Q15)
 * 前フレーム比で8倍以上のエネルギー上昇でアタック */
#define ENERGY_RISE_THRESH_SHIFT 3      /* << 3 = 8倍 */

void LookaheadInit(LOOKAHEAD_STATE *hLook)
{
    Word32 i, ch;

    hLook->active = 0;

    for (ch = 0; ch < MAX_CHANNELS; ch++) {
        hLook->data[ch].energy     = 0;
        hLook->data[ch].attack     = 0;
        hLook->data[ch].prevEnergy = 0;
        hLook->data[ch].holdCount  = 0;

        for (i = 0; i < NUM_SUBBANDS; i++)
            hLook->data[ch].subbandEnergy[i] = 0;

        for (i = 0; i < FRAME_LEN_LONG; i++)
            hLook->lookaheadSamples[ch][i] = 0;
    }
}

/*****************************************************************************
    サブバンドエネルギー計算
    FRAME_LEN_LONG をNUM_SUBBANDS等分して各帯域のエネルギーを計算
*****************************************************************************/
static void CalcSubbandEnergy(const Word16 *samples,
                              Word16        chIncrement,
                              Word16        ch,
                              Word32       *subbandEnergy)
{
    Word16 sb, i;
    Word16 sbLen = FRAME_LEN_LONG / NUM_SUBBANDS;

    for (sb = 0; sb < NUM_SUBBANDS; sb++) {
        Word32 energy = 0;
        Word16 start  = sb * sbLen;
        Word16 end    = start + sbLen;

        for (i = start; i < end; i++) {
            Word16 s = samples[i * chIncrement + ch];
            energy = L_add(energy, L_shr(L_mult(s, s), 8));
        }
        subbandEnergy[sb] = energy;
    }
}

/*****************************************************************************
    アタック検出
    複数の条件を組み合わせて検出精度を向上
*****************************************************************************/
static Word16 DetectAttack(LOOKAHEAD_CHANNEL_DATA *data,
                           Word32                  energy,
                           Word32                  hpEnergy,
                           Word16                  maxVal,
                           Word32                 *subbandEnergy)
{
    Word16 sb;
    Word16 attackDetected = 0;

    /* ① エネルギーが十分ある場合のみ判定 */
    if (L_sub(energy, ATTACK_ENERGY_THRESH) <= 0)
        goto update_hold;

    /* ② ピーク対平均比による検出
     *    maxVal^2 > energy * 4 */
    if (L_sub(L_mult(maxVal, maxVal),
              L_shl(energy, ATTACK_PEAK_RATIO_SHIFT)) > 0) {
        attackDetected = 1;
    }

    /* ③ 高域エネルギー比による検出
     *    hpEnergy > energy * 2 */
    if (L_sub(hpEnergy, L_shl(energy, ATTACK_HP_RATIO_SHIFT)) > 0) {
        attackDetected = 1;
    }

    /* ④ 前フレームからのエネルギー急上昇による検出
     *    energy > prevEnergy * 8 */
    if (data->prevEnergy > 0) {
        if (L_sub(energy,
                  L_shl(data->prevEnergy, ENERGY_RISE_THRESH_SHIFT)) > 0) {
            attackDetected = 1;
        }
    }

    /* ⑤ サブバンドエネルギー集中による検出
     *    特定サブバンドへのエネルギー集中はアタックの特徴 */
    if (energy > 0) {
        for (sb = 0; sb < NUM_SUBBANDS; sb++) {
            /* subbandEnergy[sb] / energy > SUBBAND_ATTACK_THRESH (Q15) */
            Word32 ratio = ffr_divideWord32(
                    L_shl(subbandEnergy[sb], 15), energy);
            if (L_sub(ratio, SUBBAND_ATTACK_THRESH) > 0) {
                attackDetected = 1;
                break;
            }
        }
    }

update_hold:
    /* ヒステリシス処理 */
    if (attackDetected) {
        data->holdCount = ATTACK_HOLD_FRAMES;
        return 1;
    }

    if (data->holdCount > 0) {
        data->holdCount = sub(data->holdCount, 1);
        return 1;  /* ホールド中はアタックとして維持 */
    }

    return 0;
}

void LookaheadProcess(LOOKAHEAD_STATE *hLook,
                      Word16          *timeSignal,
                      Word16           nChannels,
                      Word16           chIncrement)
{
    Word32 i, ch;

    for (ch = 0; ch < nChannels; ch++) {
        Word32 energy    = 0;
        Word32 hpEnergy  = 0;
        Word16 maxVal    = 0;
        Word16 prevSample = 0;
        Word32 subbandEnergy[NUM_SUBBANDS];

        /* --- 全体エネルギー・HP・ピーク計算 --- */
        for (i = 0; i < FRAME_LEN_LONG; i++) {
            Word16 sample = timeSignal[i * chIncrement + ch];
            Word16 absVal = abs_s(sample);

            /* 2次高域フィルタ（より急峻なアタック検出に） */
            Word16 hp = sub(sample, prevSample);
            prevSample = sample;

            energy    = L_add(energy,   L_shr(L_mult(sample, sample), 8));
            hpEnergy  = L_add(hpEnergy, L_shr(L_mult(hp, hp), 8));

            if (sub(absVal, maxVal) > 0) maxVal = absVal;
        }

        /* --- サブバンドエネルギー計算 --- */
        CalcSubbandEnergy(timeSignal, chIncrement,
                          (Word16)ch, subbandEnergy);

        /* --- アタック検出 --- */
        hLook->data[ch].attack = DetectAttack(
                &hLook->data[ch],
                energy, hpEnergy, maxVal, subbandEnergy);

        /* --- 状態更新 --- */
        for (i = 0; i < NUM_SUBBANDS; i++)
            hLook->data[ch].subbandEnergy[i] = subbandEnergy[i];

        hLook->data[ch].prevEnergy = energy;
        hLook->data[ch].energy     = energy;
    }
}