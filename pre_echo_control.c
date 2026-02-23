#include "pre_echo_control.h"
#include "count.h"

/* フォワードマスキング時定数 (Q15)
 * 約2ms時定数に相当 */
#define FORWARD_MASKING_DECAY   0x6000  /* 0.75 Q15 */

/* 高域帯域インデックス閾値 */
#define HIGH_FREQ_PB_START      16

void InitPreEchoControl(Word32 *pbThresholdNm1,
                        Word16  numPb,
                        Word32 *pbThresholdQuiet)
{
    Word16 pb;
    for (pb = 0; pb < numPb; pb++) {
        pbThresholdNm1[pb] = pbThresholdQuiet[pb];
    }
}

void PreEchoControl(Word32 *pbThresholdNm1,
                    Word16  numPb,
                    Word32  maxAllowedIncreaseFactor,
                    Word16  minRemainingThresholdFactor,
                    Word32 *pbThreshold,
                    Word16  mdctScale,
                    Word16  mdctScalenm1)
{
    Word32 i;
    Word32 tmpThreshold1, tmpThreshold2, tmpThreshold3;
    Word16 scaling;
    Word16 allowedIncreaseFactor;

    /* maxAllowedIncreaseFactor を実際に使用 */
    allowedIncreaseFactor = extract_l(maxAllowedIncreaseFactor);

    scaling = shl(sub(mdctScale, mdctScalenm1), 1);

    if (scaling > 0) {
        /* エネルギー上昇フレーム：アタック検出領域 */
        for (i = 0; i < numPb; i++) {

            if (allowedIncreaseFactor < 16) {
                /* 古い整数ロジック (2^n倍) */
                tmpThreshold1 = L_shr(pbThresholdNm1[i],
                                      sub(scaling,
                                          extract_l(
                                              L_min(
                                                  L_deposit_l(scaling - 1),
                                                  L_deposit_l(allowedIncreaseFactor - 1)
                                              )
                                          )
                                      )
                );
            } else {
                /* 新しいQ14ロジック (1.4倍など) */
                /* maxAllowedIncreaseFactorをQ14とみなす (1.4 = 22938 = 0x599a) */
                tmpThreshold1 = L_shr(pbThresholdNm1[i], scaling);
                tmpThreshold1 = L_shl(fixmul_32x16b(tmpThreshold1, (Word16)allowedIncreaseFactor), 1);
            }

            /* pbThresholdNm1[i] = pbThresholdNm1[i] * 0.75 (フォワードマスキング) */
            tmpThreshold2 = fixmul_32x16b(
                L_shr(pbThresholdNm1[i], scaling),
                minRemainingThresholdFactor);

            /* 高域は最小残留閾値を緩和
             * 高域のプリエコーは知覚されにくいため */
            if (i >= HIGH_FREQ_PB_START) {
                tmpThreshold2 = L_shr(tmpThreshold2, 1);
            }

            /* フォワードマスキング：前フレーム閾値の減衰値 */
            tmpThreshold3 = fixmul_32x16b(
                L_shr(pbThresholdNm1[i], scaling),
                FORWARD_MASKING_DECAY);

            /* 内部メモリ更新 */
            pbThresholdNm1[i] = pbThreshold[i];

            /* 上昇制限 */
            if (L_sub(pbThreshold[i], tmpThreshold1) > 0) {
                pbThreshold[i] = tmpThreshold1;
            }

            /* 最小残留閾値適用 */
            if (L_sub(tmpThreshold2, pbThreshold[i]) > 0) {
                pbThreshold[i] = tmpThreshold2;
            }

            /* フォワードマスキング適用 */
            if (L_sub(tmpThreshold3, pbThreshold[i]) > 0) {
                pbThreshold[i] = tmpThreshold3;
            }
        }
    }
    else {
        /* エネルギー下降フレーム：定常部またはリリース */
        scaling = negate(scaling);

        for (i = 0; i < numPb; i++) {

            /* 上昇許可量（allowedIncreaseFactorぶん） */
            tmpThreshold1 = L_shl(pbThresholdNm1[i],
                                  extract_l(
                                      L_min(
                                          L_deposit_l(allowedIncreaseFactor),
                                          L_deposit_l(2)
                                      )
                                  )
                            );

            /* 最小残留閾値 */
            tmpThreshold2 = fixmul_32x16b(
                pbThresholdNm1[i],
                minRemainingThresholdFactor);

            /* 高域は緩和 */
            if (i >= HIGH_FREQ_PB_START) {
                tmpThreshold2 = L_shr(tmpThreshold2, 1);
            }

            /* フォワードマスキング */
            tmpThreshold3 = fixmul_32x16b(
                pbThresholdNm1[i],
                FORWARD_MASKING_DECAY);

            /* スケール補正 */
            tmpThreshold2 = L_shl(tmpThreshold2, scaling);
            tmpThreshold3 = L_shl(tmpThreshold3, scaling);

            /* 内部メモリ更新 */
            pbThresholdNm1[i] = pbThreshold[i];

            /* 上昇制限 */
            if (L_sub(L_shr(pbThreshold[i], scaling), tmpThreshold1) > 0) {
                pbThreshold[i] = L_shl(tmpThreshold1, scaling);
            }

            /* 最小残留閾値適用 */
            if (L_sub(tmpThreshold2, pbThreshold[i]) > 0) {
                pbThreshold[i] = tmpThreshold2;
            }

            /* フォワードマスキング適用 */
            if (L_sub(tmpThreshold3, pbThreshold[i]) > 0) {
                pbThreshold[i] = tmpThreshold3;
            }
        }
    }
}